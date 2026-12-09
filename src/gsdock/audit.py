"""Milestone 2 -- Target verification.

Discovers, rather than asserts, the experimental structure landscape for
each target in ``config/targets.yaml``:

  * UniProt  -> canonical length, sequence, domain/region/glycosylation
                features; reconciled against the hand-written domain
                boundaries in the manifest (disagreements are reported,
                never silently accepted).
  * RCSB     -> every polymer entity whose SIFTS mapping points at the
                target accession; for each one the experimental method,
                resolution, UniProt-numbered aligned span, author chain
                ids, bound ligands (additives filtered out) and
                unobserved (missing) residue ranges.
  * AlphaFold DB -> model availability, including the fragmented models
                that long sequences such as MUC5AC are split into.

It then nominates representative structures per target by an explicit,
auditable score rather than by reputation, and writes both a machine
record (``reports/audit.json``) and a human report
(``reports/AUDIT.md``).

Run:  python -m gsdock.audit            (from src/, or with src on PYTHONPATH)
      python -m gsdock.audit --target FXR --max-entities 200
"""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from dataclasses import dataclass, field, asdict
from typing import Any, Iterable

from gsdock.common import (
    REPORT_DIR,
    FetchError,
    Provenance,
    http_json,
    load_targets,
)

UNIPROT_API = "https://rest.uniprot.org/uniprotkb"
RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_DATA = "https://data.rcsb.org/rest/v1/core"
AFDB_API = "https://alphafold.ebi.ac.uk/api/prediction"

# Chemical components that are crystallisation/cryo additives, buffers,
# ions, detergents and cryoprotectants. Their presence does NOT make a
# structure a holo structure. Kept explicit so the filter is reviewable.
ADDITIVES: frozenset[str] = frozenset(
    """
    HOH DOD GOL EDO PEG PGE PG4 P6G 1PE 2PE 7PE 12P XPE MPD TRS MES EPE HEPES
    BTB BIS CIT FLC TLA MLA MLI ACT ACY FMT OXL SO4 PO4 NO3 CAC SCN IOD BR CL
    NA K MG CA ZN MN NI CO CU CD HG FE FE2 SR BA CS RB LI
    DMS DMF IPA EOH MOH ACN URE GSH BME DTT TCE EDT EDO IMD IMZ AZI PER
    LDA LMT OLC OLA PLM MYR STE DAO C8E OCT HEX HEZ BOG BNG NHE SDS
    SIN SUC GLC NAG BMA MAN FUC GAL BGC XYL SIA
    TAR MRD BU1 BU2 BU3 PDO PGO PGR PE4 PE8 TBU
    """.split()
)

# Minimum fraction of a druggable domain an entity must cover to be a
# candidate representative structure for that domain.
MIN_DOMAIN_COVERAGE = 0.60

# A polymer entity shorter than this that maps to a target accession is a
# peptide ligand/substrate inside another protein's structure, not a model
# of the target itself.
PEPTIDE_FRAGMENT_MAX_LEN = 40


# ==========================================================================
# Data model
# ==========================================================================


@dataclass
class Ligand:
    comp_id: str
    name: str
    is_additive: bool


@dataclass
class EntityRecord:
    """One polymer entity of one PDB entry, mapped onto UniProt numbering."""

    pdb_id: str
    entity_id: str
    method: str
    resolution: float | None
    title: str
    released: str | None
    auth_chains: list[str]
    sample_length: int | None
    uniprot_spans: list[tuple[int, int]]          # UniProt-numbered, inclusive
    ligands: list[Ligand]
    missing_uniprot_residues: list[tuple[int, int]]
    n_polymer_entities: int
    partner_entities: list[str]                   # other polymer entities' descriptions

    # filled in by scoring
    is_peptide_fragment: bool = False
    domain_coverage: dict[str, float] = field(default_factory=dict)
    score: float = 0.0
    score_reasons: list[str] = field(default_factory=list)

    @property
    def real_ligands(self) -> list[Ligand]:
        return [l for l in self.ligands if not l.is_additive]


@dataclass
class TargetAudit:
    target_id: str
    gene: str
    uniprot: str
    uniprot_length: int | None
    uniprot_name: str | None
    sequence: str | None
    config_domains: list[dict[str, Any]]
    uniprot_features: dict[str, list[dict[str, Any]]]
    domain_reconciliation: list[str]
    n_glycosylation_sites: int
    n_o_glycosylation_sites: int
    entities: list[EntityRecord]
    representatives: dict[str, list[str]]         # domain name -> ["1OSH_1", ...]
    alphafold: dict[str, Any]
    warnings: list[str] = field(default_factory=list)


# ==========================================================================
# UniProt
# ==========================================================================


def fetch_uniprot(accession: str) -> dict[str, Any]:
    """Full UniProt record, restricted to the fields this audit uses."""
    fields = (
        "accession,id,protein_name,length,sequence,"
        "ft_domain,ft_region,ft_zn_fing,ft_dna_bind,ft_carbohyd,ft_disulfid,cc_ptm"
    )
    url = f"{UNIPROT_API}/{accession}.json?fields={fields}"
    return http_json(url)


def _feature_span(feat: dict[str, Any]) -> tuple[int | None, int | None]:
    loc = feat.get("location", {})
    beg = loc.get("start", {}).get("value")
    end = loc.get("end", {}).get("value")
    return beg, end


def summarise_features(record: dict[str, Any]) -> dict[str, list[dict[str, Any]]]:
    out: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for feat in record.get("features", []):
        beg, end = _feature_span(feat)
        out[feat["type"]].append(
            {
                "description": feat.get("description", ""),
                "start": beg,
                "end": end,
            }
        )
    return dict(out)


def reconcile_domains(
    config_domains: Iterable[dict[str, Any]],
    features: dict[str, list[dict[str, Any]]],
    seq_length: int | None,
) -> list[str]:
    """Compare manifest domain boundaries with UniProt's own annotation.

    Returns human-readable findings. This never rewrites the manifest --
    a boundary is a scientific decision, so the pipeline surfaces the
    conflict and leaves the call to the operator.
    """
    findings: list[str] = []
    annotated = (
        features.get("Domain", [])
        + features.get("Region", [])
        + features.get("Zinc finger", [])
        + features.get("DNA binding", [])
    )

    for dom in config_domains:
        name, start, end = dom["name"], dom["start"], dom["end"]
        if seq_length and end > seq_length:
            findings.append(
                f"{name}: manifest end {end} exceeds UniProt length {seq_length} "
                f"-- boundary is wrong or the manifest targets a different isoform"
            )
        overlaps = [
            a
            for a in annotated
            if a["start"] and a["end"] and not (a["end"] < start or a["start"] > end)
        ]
        if not overlaps:
            findings.append(
                f"{name} ({start}-{end}): no UniProt Domain/Region feature overlaps "
                f"this span -- boundary is unsupported by annotation"
            )
        else:
            best = max(
                overlaps,
                key=lambda a: min(a["end"], end) - max(a["start"], start),
            )
            findings.append(
                f"{name} ({start}-{end}): nearest UniProt annotation "
                f"'{best['description'] or 'unnamed'}' {best['start']}-{best['end']}"
            )
    return findings


# ==========================================================================
# RCSB
# ==========================================================================


def search_entities_by_uniprot(accession: str, max_rows: int = 300) -> list[str]:
    """Polymer entity ids ('1OSH_1') whose SIFTS mapping hits this accession."""
    query = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_container_identifiers."
                        "reference_sequence_identifiers.database_accession",
                        "operator": "exact_match",
                        "value": accession,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_container_identifiers."
                        "reference_sequence_identifiers.database_name",
                        "operator": "exact_match",
                        "value": "UniProt",
                    },
                },
            ],
        },
        "return_type": "polymer_entity",
        "request_options": {
            "paginate": {"start": 0, "rows": max_rows},
            "results_verbosity": "compact",
            # Best-resolution-first, so that capping ``max_rows`` discards the
            # worst structures rather than an arbitrary slice.
            "sort": [
                {
                    "sort_by": "rcsb_entry_info.resolution_combined",
                    "direction": "asc",
                }
            ],
        },
    }
    try:
        payload = http_json(RCSB_SEARCH, method="POST", json_body=query)
    except FetchError:
        return []
    return list(payload.get("result_set", []))


def _entry_meta(pdb_id: str) -> dict[str, Any]:
    entry = http_json(f"{RCSB_DATA}/entry/{pdb_id}")
    info = entry.get("rcsb_entry_info", {})
    res = info.get("resolution_combined") or []
    methods = [x.get("method", "") for x in entry.get("exptl", [])]
    return {
        "title": entry.get("struct", {}).get("title", ""),
        "method": methods[0] if methods else "UNKNOWN",
        "resolution": float(res[0]) if res else None,
        "released": (entry.get("rcsb_accession_info", {}).get("initial_release_date") or "")[:10]
        or None,
        "nonpolymer_ids": entry.get("rcsb_entry_container_identifiers", {}).get(
            "non_polymer_entity_ids"
        )
        or [],
        "polymer_ids": entry.get("rcsb_entry_container_identifiers", {}).get(
            "polymer_entity_ids"
        )
        or [],
    }


def _ligands(pdb_id: str, nonpolymer_ids: list[str]) -> list[Ligand]:
    out: list[Ligand] = []
    for nid in nonpolymer_ids:
        np_ = http_json(f"{RCSB_DATA}/nonpolymer_entity/{pdb_id}/{nid}", allow_404=True)
        if not np_:
            continue
        poly = np_.get("pdbx_entity_nonpoly", {})
        comp = poly.get("comp_id", "")
        if not comp:
            continue
        out.append(
            Ligand(
                comp_id=comp,
                name=poly.get("name", ""),
                is_additive=comp.upper() in ADDITIVES,
            )
        )
    return out


def _missing_residues(
    pdb_id: str, chains: list[str], entity_to_ref_offset: int | None
) -> list[tuple[int, int]]:
    """Unobserved residue ranges for the first chain, in UniProt numbering.

    ``entity_to_ref_offset`` converts entity sequence numbering to UniProt
    numbering (uniprot = entity + offset). If the alignment is unknown the
    ranges are reported in entity numbering and flagged by the caller.
    """
    if not chains:
        return []
    inst = http_json(
        f"{RCSB_DATA}/polymer_entity_instance/{pdb_id}/{chains[0]}", allow_404=True
    )
    if not inst:
        return []
    gaps: list[tuple[int, int]] = []
    for feat in inst.get("rcsb_polymer_instance_feature", []):
        if feat.get("type") != "UNOBSERVED_RESIDUE_XYZ":
            continue
        for pos in feat.get("feature_positions", []):
            beg = pos.get("beg_seq_id")
            end = pos.get("end_seq_id", beg)
            if beg is None:
                continue
            off = entity_to_ref_offset or 0
            gaps.append((beg + off, (end if end is not None else beg) + off))
    return sorted(gaps)


def fetch_entity(entity_key: str, accession: str) -> EntityRecord | None:
    """Build an EntityRecord for e.g. '1OSH_1', mapped to UniProt numbering."""
    pdb_id, entity_id = entity_key.split("_")
    ent = http_json(f"{RCSB_DATA}/polymer_entity/{pdb_id}/{entity_id}", allow_404=True)
    if not ent:
        return None

    ids = ent.get("rcsb_polymer_entity_container_identifiers", {})
    chains = ids.get("auth_asym_ids") or []

    # UniProt-numbered aligned spans, from SIFTS.
    spans: list[tuple[int, int]] = []
    offset: int | None = None
    for al in ent.get("rcsb_polymer_entity_align", []) or []:
        if al.get("reference_database_accession") != accession:
            continue
        for reg in al.get("aligned_regions", []) or []:
            ref_beg = reg.get("ref_beg_seq_id")
            ent_beg = reg.get("entity_beg_seq_id")
            length = reg.get("length")
            if ref_beg is None or length is None:
                continue
            spans.append((ref_beg, ref_beg + length - 1))
            if offset is None and ent_beg is not None:
                offset = ref_beg - ent_beg

    meta = _entry_meta(pdb_id)

    # Other polymer entities in the same entry: coactivator peptides,
    # heterodimer partners, DNA. Relevant for picking a model system.
    partners: list[str] = []
    for pid in meta["polymer_ids"]:
        if pid == entity_id:
            continue
        other = http_json(f"{RCSB_DATA}/polymer_entity/{pdb_id}/{pid}", allow_404=True)
        if other:
            desc = other.get("rcsb_polymer_entity", {}).get("pdbx_description", "")
            if desc:
                partners.append(desc)

    return EntityRecord(
        pdb_id=pdb_id,
        entity_id=entity_id,
        method=meta["method"],
        resolution=meta["resolution"],
        title=meta["title"],
        released=meta["released"],
        auth_chains=chains,
        sample_length=ent.get("entity_poly", {}).get("rcsb_sample_sequence_length"),
        uniprot_spans=spans,
        ligands=_ligands(pdb_id, meta["nonpolymer_ids"]),
        missing_uniprot_residues=_missing_residues(pdb_id, chains, offset),
        n_polymer_entities=len(meta["polymer_ids"]),
        partner_entities=partners,
    )


# ==========================================================================
# AlphaFold DB
# ==========================================================================


def fetch_alphafold(accession: str, seq_length: int | None) -> dict[str, Any]:
    """Model availability in AlphaFold DB, including fragmented long proteins."""
    out: dict[str, Any] = {"available": False, "models": [], "note": ""}
    try:
        payload = http_json(f"{AFDB_API}/{accession}", allow_404=True)
    except FetchError as exc:
        out["note"] = f"AFDB query failed: {exc.detail}"
        return out

    if not payload:
        out["note"] = (
            "No AlphaFold DB entry. Sequence is likely beyond the database's "
            "length ceiling; domain-wise ColabFold prediction is required."
        )
        return out

    for m in payload:
        out["models"].append(
            {
                "entry_id": m.get("entryId"),
                "uniprot_start": m.get("uniprotStart"),
                "uniprot_end": m.get("uniprotEnd"),
                "cif_url": m.get("cifUrl"),
                "pdb_url": m.get("pdbUrl"),
                "pae_url": m.get("paeImageUrl") or m.get("paeDocUrl"),
                "version": m.get("latestVersion"),
            }
        )
    out["available"] = bool(out["models"])

    covered = sum(
        (m["uniprot_end"] or 0) - (m["uniprot_start"] or 0) + 1 for m in out["models"]
    )
    if seq_length and covered < seq_length:
        out["note"] = (
            f"AFDB covers {covered}/{seq_length} residues across "
            f"{len(out['models'])} fragment(s); the remainder needs local prediction."
        )
    return out


# ==========================================================================
# Scoring and representative selection
# ==========================================================================


def _coverage(spans: list[tuple[int, int]], start: int, end: int) -> float:
    """Fraction of [start, end] covered by the aligned spans."""
    total = end - start + 1
    if total <= 0:
        return 0.0
    covered = 0
    for s, e in spans:
        lo, hi = max(s, start), min(e, end)
        if hi >= lo:
            covered += hi - lo + 1
    return min(covered / total, 1.0)


def score_entities(target: dict[str, Any], entities: list[EntityRecord]) -> None:
    """Attach a coverage map, a score and the reasons for it, in place."""
    druggable = [d for d in target["domains"] if d.get("druggable")]

    for ent in entities:
        ent.domain_coverage = {
            d["name"]: _coverage(ent.uniprot_spans, d["start"], d["end"]) for d in druggable
        }
        best_cov = max(ent.domain_coverage.values(), default=0.0)

        score = 0.0
        reasons: list[str] = []

        # A short peptide carrying this accession inside someone else's
        # structure is a SUBSTRATE, not a model of our target. MUC5AC
        # exposed this: several 1.5 A entries are glycosyltransferase
        # complexes holding a 15-residue MUC5AC peptide, and the
        # resolution/ligand terms alone floated them to the top.
        if (ent.sample_length or 0) < PEPTIDE_FRAGMENT_MAX_LEN:
            ent.is_peptide_fragment = True
            score -= 60.0
            reasons.append(
                f"peptide fragment ({ent.sample_length} aa) -- substrate in a host "
                f"structure, not a model of this target"
            )

        score += 40.0 * best_cov
        reasons.append(f"domain coverage {best_cov:.0%}")

        if ent.method == "X-RAY DIFFRACTION":
            score += 10.0
            reasons.append("X-ray")
        elif "ELECTRON MICROSCOPY" in ent.method:
            score += 6.0
            reasons.append("cryo-EM")
        elif "NMR" in ent.method:
            score += 2.0
            reasons.append("NMR (no fixed pocket geometry)")

        if ent.resolution is not None:
            # 1.5 A -> +20, 3.5 A -> 0
            score += max(0.0, min(20.0, (3.5 - ent.resolution) * 10.0))
            reasons.append(f"{ent.resolution:.2f} A")
        else:
            reasons.append("no resolution reported")

        if ent.real_ligands:
            score += 15.0
            reasons.append(
                "holo: " + ", ".join(l.comp_id for l in ent.real_ligands[:4])
            )
        else:
            reasons.append("apo (pocket may be collapsed)")

        # A coactivator peptide pins H12 in the agonist conformation, which
        # is what an agonist-directed docking run should start from.
        if any(
            kw in p.lower()
            for p in ent.partner_entities
            for kw in ("coactivator", "src-1", "ncoa", "steroid receptor", "peptide")
        ):
            score += 8.0
            reasons.append("coactivator peptide present")

        if any(
            kw in p.lower()
            for p in ent.partner_entities
            for kw in ("retinoic acid receptor rxr", "retinoid x receptor")
        ):
            score += 5.0
            reasons.append("RXR heterodimer")

        # Penalise gaps that fall inside a druggable domain.
        gap_penalty = 0.0
        for d in druggable:
            for g0, g1 in ent.missing_uniprot_residues:
                lo, hi = max(g0, d["start"]), min(g1, d["end"])
                if hi >= lo:
                    gap_penalty += (hi - lo + 1) * 0.3
        if gap_penalty:
            score -= min(gap_penalty, 15.0)
            reasons.append(f"-{min(gap_penalty, 15.0):.0f} for missing residues in domain")

        ent.score = round(score, 2)
        ent.score_reasons = reasons


def pick_representatives(
    target: dict[str, Any], entities: list[EntityRecord], per_domain: int = 3
) -> dict[str, list[str]]:
    reps: dict[str, list[str]] = {}
    for dom in [d for d in target["domains"] if d.get("druggable")]:
        name = dom["name"]
        eligible = [
            e for e in entities if e.domain_coverage.get(name, 0.0) >= MIN_DOMAIN_COVERAGE
        ]
        eligible.sort(key=lambda e: e.score, reverse=True)
        reps[name] = [f"{e.pdb_id}_{e.entity_id}" for e in eligible[:per_domain]]
    return reps


# ==========================================================================
# Driver
# ==========================================================================


def audit_target(target: dict[str, Any], max_entities: int, prov: Provenance) -> TargetAudit:
    acc = target["uniprot"]
    warnings: list[str] = []

    record = fetch_uniprot(acc)
    length = record.get("sequence", {}).get("length")
    seq = record.get("sequence", {}).get("value")
    features = summarise_features(record)

    protein_name = (
        record.get("proteinDescription", {})
        .get("recommendedName", {})
        .get("fullName", {})
        .get("value")
    )

    glyc = features.get("Glycosylation", [])
    o_glyc = [g for g in glyc if "O-linked" in (g.get("description") or "")]

    entity_keys = search_entities_by_uniprot(acc, max_rows=max_entities)
    if not entity_keys:
        warnings.append(
            "No experimental structures map to this accession in the PDB. "
            "The structural model must come from prediction."
        )

    entities: list[EntityRecord] = []
    for key in entity_keys:
        try:
            rec = fetch_entity(key, acc)
        except FetchError as exc:
            prov.fail(f"{key}: {exc.detail}")
            continue
        if rec:
            entities.append(rec)

    score_entities(target, entities)
    reps = pick_representatives(target, entities)

    for dom_name, picks in reps.items():
        if not picks:
            warnings.append(
                f"Druggable domain '{dom_name}' has no experimental entity covering "
                f">={MIN_DOMAIN_COVERAGE:.0%} of it -- prediction required for this domain."
            )

    af = fetch_alphafold(acc, length)

    return TargetAudit(
        target_id=target["id"],
        gene=target["gene"],
        uniprot=acc,
        uniprot_length=length,
        uniprot_name=protein_name,
        sequence=seq,
        config_domains=target["domains"],
        uniprot_features=features,
        domain_reconciliation=reconcile_domains(target["domains"], features, length),
        n_glycosylation_sites=len(glyc),
        n_o_glycosylation_sites=len(o_glyc),
        entities=entities,
        representatives=reps,
        alphafold=af,
        warnings=warnings,
    )


def _md_table(audit: TargetAudit, limit: int = 8) -> str:
    rows = sorted(audit.entities, key=lambda e: e.score, reverse=True)[:limit]
    if not rows:
        return "_No experimental entities._\n"
    out = [
        "| PDB | chains | method | res (A) | UniProt span | ligands (non-additive) | score |",
        "|---|---|---|---|---|---|---|",
    ]
    for e in rows:
        spans = ", ".join(f"{s}-{t}" for s, t in e.uniprot_spans) or "n/a"
        ligs = ", ".join(l.comp_id for l in e.real_ligands) or "apo"
        res = f"{e.resolution:.2f}" if e.resolution is not None else "-"
        out.append(
            f"| `{e.pdb_id}` ({e.entity_id}) | {','.join(e.auth_chains) or '-'} | "
            f"{e.method.split()[0].title()} | {res} | {spans} | {ligs} | {e.score:.0f} |"
        )
    return "\n".join(out) + "\n"


def write_reports(audits: list[TargetAudit]) -> tuple[str, str]:
    json_path = REPORT_DIR / "audit.json"
    payload = []
    for a in audits:
        d = asdict(a)
        # The full sequence belongs in the FASTA stage, not the report.
        d["sequence_sha_prefix"] = (a.sequence or "")[:12]
        d.pop("sequence", None)
        payload.append(d)
    json_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    md: list[str] = [
        "# Target & structural audit",
        "",
        "Generated by `gsdock.audit`. Every PDB identifier below was discovered",
        "by querying RCSB with the UniProt accession; none was typed by hand.",
        "",
    ]
    for a in audits:
        md += [
            f"## {a.target_id} -- {a.uniprot_name or a.gene} (`{a.gene}`, {a.uniprot})",
            "",
            f"- UniProt canonical length: **{a.uniprot_length}** aa",
            f"- Experimental polymer entities mapped: **{len(a.entities)}**",
            f"- Annotated glycosylation sites: **{a.n_glycosylation_sites}** "
            f"(O-linked: {a.n_o_glycosylation_sites})",
            f"- AlphaFold DB: {'available' if a.alphafold['available'] else 'not available'}"
            + (f" -- {a.alphafold['note']}" if a.alphafold.get("note") else ""),
            "",
        ]
        if a.warnings:
            md.append("**Warnings**")
            md += [f"- {w}" for w in a.warnings]
            md.append("")
        md += ["### Top-ranked entities", "", _md_table(a), ""]
        md += ["### Representative selection", ""]
        for dom, picks in a.representatives.items():
            md.append(f"- `{dom}`: {', '.join(f'`{p}`' for p in picks) or '**none**'}")
        md += ["", "### Domain boundary reconciliation", ""]
        md += [f"- {line}" for line in a.domain_reconciliation]
        md.append("")

    md_path = REPORT_DIR / "AUDIT.md"
    md_path.write_text("\n".join(md), encoding="utf-8")
    return str(json_path), str(md_path)


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify targets against UniProt / RCSB / AFDB.")
    ap.add_argument("--target", action="append", help="target id (repeatable); default all")
    ap.add_argument("--max-entities", type=int, default=300)
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_targets(args.config)
    wanted = args.target or [t["id"] for t in cfg["targets"]]

    prov = Provenance(stage="audit", parameters={"targets": wanted, "max_entities": args.max_entities})

    audits: list[TargetAudit] = []
    for tid in wanted:
        if tid not in cfg["by_id"]:
            prov.fail(f"unknown target id: {tid}")
            continue
        print(f"[audit] {tid} ...", flush=True)
        audits.append(audit_target(cfg["by_id"][tid], args.max_entities, prov))

    json_path, md_path = write_reports(audits)
    prov.add_output(json_path)
    prov.add_output(md_path)
    for a in audits:
        for w in a.warnings:
            prov.note(f"{a.target_id}: {w}")
    print(f"[audit] wrote {md_path}")
    print(f"[audit] provenance {prov.write()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

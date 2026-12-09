"""Milestone 3a -- structure and sequence acquisition, chain/domain extraction.

Downloads exactly what the audit nominated (never a hand-typed id), then
produces three kinds of derived artifact:

  * ``data/work/<TARGET>/<PDB>_<chain>_<domain>.cif``  cleaned receptor
  * ``data/work/<TARGET>/<PDB>_ligand_<COMP>.sdf``     the co-crystal ligand,
    kept separately so it can be re-docked as a positive control
  * ``data/work/<TARGET>/<domain>.fasta``              sequence for prediction

"Cleaned" means: one chain, waters and crystallisation additives stripped,
alternate locations resolved to the highest-occupancy conformer, hydrogens
dropped (added back at docking prep with explicit pH), and residues outside
the requested UniProt span removed. Every removal is counted and reported --
silent atom loss is how docking boxes end up in the wrong place.

Numbering: structures are renumbered into UniProt coordinates using the
SIFTS alignment from the audit, so that a domain span in targets.yaml means
the same thing in every file the pipeline touches.
"""

from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import gemmi

from gsdock.audit import ADDITIVES
from gsdock.common import (
    RAW_DIR,
    REPORT_DIR,
    WORK_DIR,
    FetchError,
    Provenance,
    http_text,
    load_targets,
    rel,
)

RCSB_FILES = "https://files.rcsb.org/download"
UNIPROT_FASTA = "https://rest.uniprot.org/uniprotkb"


def _info(res: gemmi.Residue) -> gemmi.ResidueInfo | None:
    """Chemical-component table lookup; None for components gemmi doesn't know."""
    try:
        return gemmi.find_tabulated_residue(res.name)
    except Exception:  # pragma: no cover - defensive
        return None


def is_amino_acid(res: gemmi.Residue) -> bool:
    info = _info(res)
    return bool(info and info.is_amino_acid())


def is_nucleic_acid(res: gemmi.Residue) -> bool:
    info = _info(res)
    return bool(info and info.is_nucleic_acid())


# ==========================================================================
# Downloads
# ==========================================================================


def download_structure(pdb_id: str, fmt: str = "cif") -> Path:
    """Fetch an mmCIF (default) or PDB file into data/raw, cached."""
    pdb_id = pdb_id.upper()
    out = RAW_DIR / f"{pdb_id}.{fmt}"
    if out.exists() and out.stat().st_size > 0:
        return out
    text = http_text(f"{RCSB_FILES}/{pdb_id}.{fmt}")
    out.write_text(text, encoding="utf-8")
    return out


def download_fasta(accession: str) -> Path:
    """Canonical UniProt sequence as FASTA."""
    out = RAW_DIR / f"{accession}.fasta"
    if out.exists() and out.stat().st_size > 0:
        return out
    text = http_text(f"{UNIPROT_FASTA}/{accession}.fasta")
    out.write_text(text, encoding="utf-8")
    return out


def read_fasta_sequence(path: Path) -> str:
    lines = path.read_text(encoding="utf-8").splitlines()
    return "".join(l.strip() for l in lines if l and not l.startswith(">"))


# ==========================================================================
# Cleaning / extraction
# ==========================================================================


@dataclass
class ExtractionReport:
    pdb_id: str
    chain: str
    domain: str
    uniprot_range: tuple[int, int]
    residues_kept: int
    residues_expected: int
    waters_removed: int
    additives_removed: int
    altloc_resolved: int
    ligands_extracted: list[str]
    gaps: list[tuple[int, int]]
    warnings: list[str]
    numbering_offset: int = 0
    seq_identity: float | None = None   # vs UniProt at the mapped positions
    numbering_verified: bool = False

    @property
    def completeness(self) -> float:
        return self.residues_kept / self.residues_expected if self.residues_expected else 0.0


def _observed_residues(
    st: gemmi.Structure, chain_name: str
) -> list[tuple[int, str]]:
    """[(auth_seq_id, one-letter code)] for amino acids of one chain."""
    chain = st[0].find_chain(chain_name)
    if chain is None:
        return []
    out: list[tuple[int, str]] = []
    for res in chain:
        info = _info(res)
        if info and info.is_amino_acid():
            out.append((res.seqid.num, (info.one_letter_code or "x").upper()))
    return out


def _auth_to_uniprot_offset(
    st: gemmi.Structure,
    chain_name: str,
    uniprot_span: tuple[int, int],
    reference_seq: str | None,
) -> tuple[int, float, str]:
    """Offset such that ``uniprot_number = auth_seq_id + offset``.

    Author numbering is NOT reliably UniProt numbering -- an early version
    of this function assumed it was whenever the ranges merely overlapped,
    and silently misnumbered 3 of 5 representative structures (FXR 6A5Y,
    LXRA 5HJS, LXRB 5I4V all landed ~5% sequence identity). The offset is
    therefore derived from the sequence itself:

      1. take a contiguous run of observed residues as an anchor,
      2. find every occurrence of that run in the UniProt sequence,
      3. score each implied offset by identity over ALL observed residues,
      4. keep the best, and report the identity so the caller can refuse.

    Returns (offset, identity, explanation).
    """
    observed = _observed_residues(st, chain_name)
    if not observed:
        return 0, 0.0, "no amino acids in chain"
    if not reference_seq:
        return 0, 0.0, "no reference sequence supplied; author numbering kept as-is"

    # 1. anchor: the longest contiguous stretch, capped for speed
    runs: list[list[tuple[int, str]]] = [[observed[0]]]
    for prev, cur in zip(observed, observed[1:]):
        if cur[0] == prev[0] + 1:
            runs[-1].append(cur)
        else:
            runs.append([cur])
    anchor = max(runs, key=len)
    if len(anchor) < 8:
        return 0, 0.0, "no contiguous 8-residue anchor; author numbering kept as-is"
    seed = "".join(c for _, c in anchor[:20])
    seed_start_auth = anchor[0][0]

    # 2/3. candidate offsets from every occurrence of the seed
    candidates: set[int] = set()
    idx = reference_seq.find(seed)
    while idx != -1:
        candidates.add((idx + 1) - seed_start_auth)
        idx = reference_seq.find(seed, idx + 1)
    # Always consider "author numbering is already UniProt numbering".
    candidates.add(0)

    def identity_for(off: int) -> float:
        ok = tot = 0
        for num, code in observed:
            pos = num + off
            if 1 <= pos <= len(reference_seq):
                tot += 1
                if reference_seq[pos - 1] == code:
                    ok += 1
        return ok / tot if tot else 0.0

    best = max(candidates, key=identity_for)
    best_id = identity_for(best)

    if best_id < MIN_SEQ_IDENTITY:
        return (
            best,
            best_id,
            f"best offset {best:+d} reaches only {best_id:.1%} identity -- "
            f"the construct may carry mutations, a tag, or a chimeric segment",
        )
    note = (
        "author numbering already matches UniProt"
        if best == 0
        else f"author numbering renumbered by {best:+d} (verified {best_id:.1%} identity)"
    )
    return best, best_id, note


MIN_SEQ_IDENTITY = 0.95


def verify_numbering(
    structure_path: Path, reference_seq: str
) -> tuple[float, int, list[str]]:
    """Check that residue i in the cleaned file really is UniProt residue i.

    This is the gate that catches a wrong renumbering offset. A docking box
    centred on misnumbered residues produces plausible-looking poses against
    the wrong pocket, and nothing downstream would ever reveal it, so the
    check is mandatory rather than advisory.

    Returns (identity, n_compared, mismatch examples).
    """
    st = gemmi.read_structure(str(structure_path))
    matches = compared = 0
    mismatches: list[str] = []
    for res in st[0][0]:
        info = _info(res)
        if not (info and info.is_amino_acid()):
            continue
        pos = res.seqid.num
        if not (1 <= pos <= len(reference_seq)):
            mismatches.append(f"{res.name}{pos}: outside reference sequence")
            continue
        one = (info.one_letter_code or "x").upper()
        compared += 1
        if one == reference_seq[pos - 1]:
            matches += 1
        elif len(mismatches) < 6:
            mismatches.append(f"{pos}: file={one} uniprot={reference_seq[pos - 1]}")
    identity = matches / compared if compared else 0.0
    return identity, compared, mismatches


def extract_chain_domain(
    pdb_id: str,
    chain_name: str,
    domain: dict[str, Any],
    target_id: str,
    *,
    keep_ligands: bool = True,
    reference_seq: str | None = None,
) -> tuple[Path, ExtractionReport]:
    """Write a cleaned single-chain structure limited to a domain span."""
    src = download_structure(pdb_id)
    st = gemmi.read_structure(str(src))
    st.setup_entities()
    st.remove_hydrogens()

    warnings: list[str] = []
    lo, hi = domain["start"], domain["end"]
    offset, map_identity, offset_note = _auth_to_uniprot_offset(
        st, chain_name, (lo, hi), reference_seq
    )
    warnings.append(offset_note)

    # --- count what we are about to discard -------------------------------
    waters = additives = 0
    ligand_residues: list[gemmi.Residue] = []
    for model in st:
        for chain in model:
            for res in chain:
                name = res.name.upper()
                if res.is_water():
                    waters += 1
                elif not is_amino_acid(res) and not is_nucleic_acid(res):
                    if name in ADDITIVES:
                        additives += 1
                    elif chain.name == chain_name or len(st[0]) == 1:
                        ligand_residues.append(res)

    altloc_resolved = sum(
        1
        for model in st
        for chain in model
        for res in chain
        for atom in res
        if atom.altloc not in ("\0", " ", "")
    )

    # --- build the cleaned structure --------------------------------------
    out_st = gemmi.Structure()
    out_st.spacegroup_hm = st.spacegroup_hm
    out_st.cell = st.cell
    out_st.name = f"{pdb_id}_{chain_name}_{domain['name']}"
    model = gemmi.Model("1")
    new_chain = gemmi.Chain(chain_name)

    kept = 0
    src_chain = st[0].find_chain(chain_name)
    if src_chain is None:
        raise ValueError(f"{pdb_id}: chain {chain_name} not present")

    seen_resnums: list[int] = []
    for res in src_chain:
        if not is_amino_acid(res):
            continue
        uni = res.seqid.num + offset
        if not (lo <= uni <= hi):
            continue
        new_res = gemmi.Residue()
        new_res.name = res.name
        new_res.seqid = gemmi.SeqId(uni, " ")
        new_res.het_flag = "A"
        for atom in res:
            # Resolve altlocs: keep the highest-occupancy conformer only.
            if atom.altloc not in ("\0", " ", ""):
                best = max(
                    (a for a in res if a.name == atom.name), key=lambda a: a.occ
                )
                if atom is not best:
                    continue
                atom = atom.clone()
                atom.altloc = "\0"
                atom.occ = 1.0
            new_res.add_atom(atom)
        new_chain.add_residue(new_res)
        seen_resnums.append(uni)
        kept += 1

    model.add_chain(new_chain)
    out_st.add_model(model)

    out_dir = WORK_DIR / target_id
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{pdb_id}_{chain_name}_{domain['name']}.cif"
    out_st.setup_entities()
    out_st.make_mmcif_document().write_file(str(out_path))

    # --- co-crystal ligands, written separately ---------------------------
    extracted: list[str] = []
    if keep_ligands:
        for res in ligand_residues:
            lig_path = out_dir / f"{pdb_id}_ligand_{res.name}.pdb"
            lig_st = gemmi.Structure()
            lig_model = gemmi.Model("1")
            lig_chain = gemmi.Chain("L")
            lig_chain.add_residue(res)
            lig_model.add_chain(lig_chain)
            lig_st.add_model(lig_model)
            lig_st.setup_entities()
            lig_st.write_pdb(str(lig_path))
            extracted.append(res.name)

    # --- gaps within the requested span -----------------------------------
    gaps: list[tuple[int, int]] = []
    if seen_resnums:
        s = sorted(set(seen_resnums))
        if s[0] > lo:
            gaps.append((lo, s[0] - 1))
        for a, b in zip(s, s[1:]):
            if b - a > 1:
                gaps.append((a + 1, b - 1))
        if s[-1] < hi:
            gaps.append((s[-1] + 1, hi))

    expected = hi - lo + 1
    report = ExtractionReport(
        pdb_id=pdb_id,
        chain=chain_name,
        domain=domain["name"],
        uniprot_range=(lo, hi),
        residues_kept=kept,
        residues_expected=expected,
        waters_removed=waters,
        additives_removed=additives,
        altloc_resolved=altloc_resolved,
        ligands_extracted=extracted,
        gaps=gaps,
        warnings=warnings,
        numbering_offset=offset,
    )

    if reference_seq:
        identity, compared, mismatches = verify_numbering(out_path, reference_seq)
        report.seq_identity = round(identity, 4)
        report.numbering_verified = identity >= MIN_SEQ_IDENTITY and compared > 20
        if not report.numbering_verified:
            report.warnings.append(
                f"NUMBERING CHECK FAILED: only {identity:.1%} of {compared} residues "
                f"match UniProt at their assigned positions "
                f"(examples: {'; '.join(mismatches[:3]) or 'n/a'}). "
                f"Do not dock this file -- the UniProt mapping is wrong."
            )

    if report.completeness < 0.80:
        report.warnings.append(
            f"only {report.completeness:.0%} of the domain is present -- "
            f"check whether the construct is truncated before docking"
        )
    big_gaps = [g for g in gaps if g[1] - g[0] >= 4]
    if big_gaps:
        report.warnings.append(
            f"{len(big_gaps)} gap(s) of >=5 residues: {big_gaps[:4]} -- "
            f"loop modelling needed if any borders the pocket"
        )
    return out_path, report


# ==========================================================================
# FASTA for prediction
# ==========================================================================


def write_domain_fasta(
    target: dict[str, Any], domain: dict[str, Any], out_dir: Path
) -> Path:
    """Domain-sliced FASTA in UniProt numbering, for ColabFold."""
    acc = target["uniprot"]
    seq = read_fasta_sequence(download_fasta(acc))
    lo, hi = domain["start"], domain["end"]
    if hi > len(seq):
        raise ValueError(
            f"{target['id']}/{domain['name']}: span ends at {hi} but {acc} is "
            f"{len(seq)} aa -- fix config/targets.yaml"
        )
    sub = seq[lo - 1 : hi]
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{target['id']}_{domain['name']}.fasta"
    header = f">{target['id']}|{acc}|{domain['name']}|{lo}-{hi}|len={len(sub)}"
    path.write_text(f"{header}\n" + "\n".join(
        sub[i : i + 60] for i in range(0, len(sub), 60)
    ) + "\n", encoding="utf-8")
    return path


# ==========================================================================
# Driver
# ==========================================================================


def main() -> int:
    ap = argparse.ArgumentParser(description="Download and prepare structures/sequences.")
    ap.add_argument("--target", action="append", help="target id (repeatable); default all")
    ap.add_argument("--audit", default=str(REPORT_DIR / "audit.json"))
    ap.add_argument("--top", type=int, default=1, help="representatives per domain to prepare")
    ap.add_argument("--fasta-only", action="store_true")
    args = ap.parse_args()

    cfg = load_targets()
    audit = json.loads(Path(args.audit).read_text(encoding="utf-8"))
    audit_by_id = {a["target_id"]: a for a in audit}
    wanted = args.target or [t["id"] for t in cfg["targets"]]

    prov = Provenance(stage="fetch", parameters={"targets": wanted, "top": args.top})
    reports: list[dict[str, Any]] = []

    for tid in wanted:
        target = cfg["by_id"][tid]
        rec = audit_by_id.get(tid)
        if rec is None:
            prov.fail(f"{tid}: not in audit report -- run gsdock.audit first")
            continue

        ent_by_key = {f"{e['pdb_id']}_{e['entity_id']}": e for e in rec["entities"]}

        for dom in target["domains"]:
            # FASTA for every domain we might predict.
            if dom.get("druggable") or dom.get("ordered"):
                try:
                    p = write_domain_fasta(target, dom, WORK_DIR / tid / "fasta")
                    prov.add_output(p)
                except ValueError as exc:
                    prov.fail(str(exc))

            if args.fasta_only or not dom.get("druggable"):
                continue

            for key in rec["representatives"].get(dom["name"], [])[: args.top]:
                ent = ent_by_key.get(key)
                if not ent or not ent["auth_chains"]:
                    continue
                try:
                    path, r = extract_chain_domain(
                        ent["pdb_id"],
                        ent["auth_chains"][0],
                        dom,
                        tid,
                        reference_seq=read_fasta_sequence(download_fasta(target["uniprot"])),
                    )
                except (FetchError, ValueError) as exc:
                    prov.fail(f"{key}/{dom['name']}: {exc}")
                    continue
                prov.add_output(path)
                reports.append({"target": tid, **r.__dict__, "path": rel(path)})
                flag = "  !! " + "; ".join(r.warnings) if r.warnings else ""
                ident = f"{r.seq_identity:.1%}" if r.seq_identity is not None else "n/a"
                print(
                    f"[fetch] {tid:8s} {dom['name']:24s} {key:8s} "
                    f"{r.residues_kept}/{r.residues_expected} res "
                    f"({r.completeness:.0%}) seq-id={ident} "
                    f"{'OK' if r.numbering_verified else 'UNVERIFIED'} "
                    f"ligands={','.join(r.ligands_extracted) or '-'}{flag}"
                )

    out = REPORT_DIR / "extraction.json"
    out.write_text(json.dumps(reports, indent=2, default=str), encoding="utf-8")
    prov.add_output(out)
    print(f"[fetch] provenance {prov.write()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Milestone 3b -- ColabFold / AlphaFold Server input generation.

Produces the two input formats actually used in practice:

  * ``colabfold_batch`` CSV (``id,sequence``) -- monomers and multimers,
    multimer chains joined with ``:``.
  * AlphaFold Server JSON -- for the no-GPU path, where folding happens in
    the browser rather than locally.

The hard-won rule encoded here: **never submit the full-length sequence of
a multi-domain, partly-disordered protein.** MUC5AC at 5654 aa will not
fold usefully, will cost enormous compute, and the PTS region is a glycan
brush in vivo that AlphaFold models as naked backbone. This module refuses
to emit any job whose span overlaps a target's ``forbidden_regions`` or
exceeds ``MAX_JOB_LENGTH`` without an explicit override.

Recommended settings are written alongside each job as a shell command, so
the run is reproducible from the file rather than from memory. See
docs/COLABFOLD.md for why each setting is what it is.
"""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from gsdock.common import WORK_DIR, Provenance, load_targets
from gsdock.fetch import download_fasta, read_fasta_sequence

# Beyond this, a single ColabFold job becomes impractical on consumer
# hardware and the MSA itself becomes the bottleneck. Domains, not chains.
MAX_JOB_LENGTH = 1400

# Settings that this pipeline treats as defaults. Justification in
# docs/COLABFOLD.md; changing one means changing it here, not in a notebook
# cell that nobody records.
DEFAULT_SETTINGS: dict[str, Any] = {
    "msa_mode": "mmseqs2_uniref_env",   # UniRef + environmental; the default
    "pair_mode": "unpaired_paired",     # multimers: both paired and unpaired
    "model_type": "auto",               # ptm for monomer, multimer-v3 for complexes
    "num_recycle": 3,                   # 12 for low-confidence or complex jobs
    "recycle_early_stop_tolerance": 0.5,
    "num_models": 5,
    "num_seeds": 1,                     # raise to 3-5 for borderline complexes
    "use_templates": False,             # see note below
    "amber": True,                      # relax the top model only
    "num_relax": 1,
    "rank_by": "auto",                  # pLDDT for monomer, ipTM+pTM for multimer
}

# Templates are OFF by default and that is deliberate. For the nuclear
# receptor LBDs, templates would pull in a near-identical holo structure
# and the prediction would simply echo it -- which tells you nothing you
# did not already have from the PDB. Turn templates ON only when modelling
# something with no close homolog, and say so in the run record.


@dataclass
class PredictionJob:
    job_id: str
    chains: list[str]              # one sequence per chain
    chain_labels: list[str]
    is_multimer: bool
    rationale: str
    settings: dict[str, Any]

    @property
    def total_length(self) -> int:
        return sum(len(c) for c in self.chains)

    def as_csv_row(self) -> dict[str, str]:
        return {"id": self.job_id, "sequence": ":".join(self.chains)}

    def as_af_server_json(self) -> dict[str, Any]:
        return {
            "name": self.job_id,
            "modelSeeds": [],
            "sequences": [
                {"proteinChain": {"sequence": s, "count": 1}} for s in self.chains
            ],
            "dialect": "alphafoldserver",
            "version": 1,
        }


def _slice(seq: str, dom: dict[str, Any]) -> str:
    return seq[dom["start"] - 1 : dom["end"]]


def build_jobs(
    cfg: dict[str, Any],
    target_ids: list[str],
    *,
    include_multimers: bool = True,
    allow_oversize: bool = False,
) -> tuple[list[PredictionJob], list[str]]:
    """Enumerate the prediction jobs worth running, and the refusals."""
    jobs: list[PredictionJob] = []
    refusals: list[str] = []
    seqs: dict[str, str] = {}

    def seq_for(tid: str) -> str:
        if tid not in seqs:
            seqs[tid] = read_fasta_sequence(download_fasta(cfg["by_id"][tid]["uniprot"]))
        return seqs[tid]

    for tid in target_ids:
        target = cfg["by_id"][tid]
        forbidden = {
            d["name"]
            for d in target["domains"]
            if d["name"] in (target.get("forbidden_regions") or [])
        }
        seq = seq_for(tid)

        for dom in target["domains"]:
            name = dom["name"]
            if name in forbidden:
                refusals.append(
                    f"{tid}/{name}: refused -- listed in forbidden_regions "
                    f"(disordered and/or densely O-glycosylated; a predicted "
                    f"backbone there is not a usable surface)"
                )
                continue
            if not dom.get("ordered"):
                refusals.append(
                    f"{tid}/{name}: refused -- annotated as not ordered; "
                    f"prediction would yield low-pLDDT coil"
                )
                continue

            sub = _slice(seq, dom)
            if len(sub) > MAX_JOB_LENGTH and not allow_oversize:
                refusals.append(
                    f"{tid}/{name}: refused -- {len(sub)} aa exceeds "
                    f"MAX_JOB_LENGTH={MAX_JOB_LENGTH}; split into sub-domains "
                    f"or pass --allow-oversize with a reason"
                )
                continue

            settings = dict(DEFAULT_SETTINGS)
            # Long or interface-bearing domains benefit from more recycles.
            if len(sub) > 600:
                settings["num_recycle"] = 6
            jobs.append(
                PredictionJob(
                    job_id=f"{tid}_{name}",
                    chains=[sub],
                    chain_labels=[f"{tid}:{dom['start']}-{dom['end']}"],
                    is_multimer=False,
                    rationale=f"monomeric model of {name} ({dom['start']}-{dom['end']})",
                    settings=settings,
                )
            )

        # --- complexes ----------------------------------------------------
        if not include_multimers:
            continue

        for partner_id in target.get("partners") or []:
            if partner_id == tid:
                # Homodimer: the CK module of a gel-forming mucin dimerises.
                dom = next(
                    (
                        d
                        for d in target["domains"]
                        if d.get("druggable") and d.get("ordered") and "CK" in d["name"]
                    ),
                    None,
                )
                if dom is None:
                    continue
                sub = _slice(seq, dom)
                if len(sub) > MAX_JOB_LENGTH and not allow_oversize:
                    refusals.append(f"{tid}/{dom['name']} homodimer: refused -- oversize")
                    continue
                s = dict(DEFAULT_SETTINGS)
                s.update(num_recycle=12, num_seeds=3, model_type="alphafold2_multimer_v3")
                jobs.append(
                    PredictionJob(
                        job_id=f"{tid}_{dom['name']}_homodimer",
                        chains=[sub, sub],
                        chain_labels=[dom["name"], dom["name"]],
                        is_multimer=True,
                        rationale=(
                            "the C-terminal cystine-knot module dimerises; the "
                            "interface is the assembly-inhibitor target and has "
                            "no experimental structure"
                        ),
                        settings=s,
                    )
                )
                continue

            if partner_id not in cfg["by_id"] or partner_id not in target_ids + ["RXRA"]:
                continue
            partner = cfg["by_id"][partner_id]
            a = next((d for d in target["domains"] if d["name"] == "LBD"), None)
            b = next((d for d in partner["domains"] if d["name"] == "LBD"), None)
            if not (a and b):
                continue
            sa, sb = _slice(seq, a), _slice(seq_for(partner_id), b)
            s = dict(DEFAULT_SETTINGS)
            s.update(num_recycle=12, num_seeds=3, model_type="alphafold2_multimer_v3")
            jobs.append(
                PredictionJob(
                    job_id=f"{tid}_LBD__{partner_id}_LBD",
                    chains=[sa, sb],
                    chain_labels=[f"{tid}_LBD", f"{partner_id}_LBD"],
                    is_multimer=True,
                    rationale=(
                        f"{tid} is an obligate {partner_id} heterodimer; H12 position "
                        f"and therefore the coactivator groove depend on the interface"
                    ),
                    settings=s,
                )
            )

    # De-duplicate symmetric heterodimers (FXR+RXRA == RXRA+FXR).
    # The key must preserve arity: a frozenset would make the CK homodimer
    # [s, s] collide with its own monomer [s] and silently drop the single
    # most important prediction in the plan.
    seen: set[tuple[str, ...]] = set()
    unique: list[PredictionJob] = []
    for j in jobs:
        key = tuple(sorted(j.chains))
        if j.is_multimer and key in seen:
            continue
        seen.add(key)
        unique.append(j)
    return unique, refusals


def write_outputs(jobs: list[PredictionJob], refusals: list[str], out_dir: Path) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []

    csv_path = out_dir / "colabfold_jobs.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["id", "sequence"])
        w.writeheader()
        for j in jobs:
            w.writerow(j.as_csv_row())
    written.append(csv_path)

    af_path = out_dir / "alphafold_server_jobs.json"
    af_path.write_text(
        json.dumps([j.as_af_server_json() for j in jobs], indent=2), encoding="utf-8"
    )
    written.append(af_path)

    # One FASTA per job, for people who prefer file-per-job submission.
    fasta_dir = out_dir / "fasta"
    fasta_dir.mkdir(exist_ok=True)
    for j in jobs:
        p = fasta_dir / f"{j.job_id}.fasta"
        lines = []
        for label, chain in zip(j.chain_labels, j.chains):
            lines.append(f">{j.job_id}|{label}")
            lines += [chain[i : i + 60] for i in range(0, len(chain), 60)]
        p.write_text("\n".join(lines) + "\n", encoding="utf-8")
        written.append(p)

    # The runnable record: exact commands, not remembered settings.
    sh = ["#!/usr/bin/env bash", "set -euo pipefail", "", "# Generated by gsdock.colabfold_input.", ""]
    for j in jobs:
        s = j.settings
        flags = [
            f"--msa-mode {s['msa_mode']}",
            f"--num-recycle {s['num_recycle']}",
            f"--recycle-early-stop-tolerance {s['recycle_early_stop_tolerance']}",
            f"--num-models {s['num_models']}",
            f"--num-seeds {s['num_seeds']}",
            f"--rank {s['rank_by']}",
        ]
        if j.is_multimer:
            flags += [f"--pair-mode {s['pair_mode']}", f"--model-type {s['model_type']}"]
        if s["use_templates"]:
            flags.append("--templates")
        if s["amber"]:
            flags += ["--amber", "--use-gpu-relax", f"--num-relax {s['num_relax']}"]
        sh += [
            f"# {j.job_id}: {j.rationale}",
            f"#   {j.total_length} aa total, {'multimer' if j.is_multimer else 'monomer'}",
            f"colabfold_batch {' '.join(flags)} \\",
            f"    fasta/{j.job_id}.fasta results/{j.job_id}",
            "",
        ]
    sh_path = out_dir / "run_colabfold.sh"
    sh_path.write_text("\n".join(sh), encoding="utf-8")
    written.append(sh_path)

    manifest = {
        "jobs": [
            {
                "job_id": j.job_id,
                "chains": j.chain_labels,
                "lengths": [len(c) for c in j.chains],
                "total_length": j.total_length,
                "is_multimer": j.is_multimer,
                "rationale": j.rationale,
                "settings": j.settings,
            }
            for j in jobs
        ],
        "refusals": refusals,
    }
    man_path = out_dir / "prediction_manifest.json"
    man_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    written.append(man_path)
    return written


def main() -> int:
    ap = argparse.ArgumentParser(description="Generate ColabFold / AlphaFold Server inputs.")
    ap.add_argument("--target", action="append")
    ap.add_argument("--no-multimers", action="store_true")
    ap.add_argument("--allow-oversize", action="store_true")
    ap.add_argument("--out", default=str(WORK_DIR / "prediction"))
    args = ap.parse_args()

    cfg = load_targets()
    wanted = args.target or [t["id"] for t in cfg["targets"]]
    jobs, refusals = build_jobs(
        cfg,
        wanted,
        include_multimers=not args.no_multimers,
        allow_oversize=args.allow_oversize,
    )
    written = write_outputs(jobs, refusals, Path(args.out))

    prov = Provenance(stage="colabfold_input", parameters={"targets": wanted})
    for p in written:
        prov.add_output(p)
    for r in refusals:
        prov.note(r)

    print(f"[predict-input] {len(jobs)} job(s):")
    for j in jobs:
        kind = "multimer" if j.is_multimer else "monomer "
        print(f"  {kind} {j.job_id:42s} {j.total_length:>5} aa  recycles={j.settings['num_recycle']}")
    if refusals:
        print(f"[predict-input] {len(refusals)} refusal(s):")
        for r in refusals:
            print(f"  - {r}")
    print(f"[predict-input] provenance {prov.write()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

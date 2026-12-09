"""Milestone 3c -- confidence assessment and region filtering.

Turns ColabFold / AlphaFold output into a decision: which residues of a
predicted model may be used downstream, and whether a complex prediction
should be believed at all.

Interpretation rules this module encodes
----------------------------------------

**pLDDT** (per residue, 0-100) -- confidence in the *local* structure.
    > 90   backbone and side-chain rotamers usable; pocket-grade
    70-90  backbone usable, side chains questionable
    50-70  low; treat as a guess at secondary structure only
    < 50   in a well-built model this is a positive prediction of
           *disorder*, not a failure. Do not "fix" it by relaxing harder.
    A high-pLDDT region is NOT necessarily correctly placed relative to
    another high-pLDDT region -- that is what PAE is for.

**PAE** (pairwise, Angstrom) -- expected error in the position of residue
    x if the model is aligned on residue y. The off-diagonal blocks are
    what matter: two confidently folded domains joined by a flexible
    linker show high pLDDT throughout and a bright (high-error) off-
    diagonal block. Their *relative* orientation is then meaningless, and
    a docking box spanning both is meaningless with it. This module
    detects rigid blocks from the PAE matrix rather than asking the user
    to eyeball the plot.

**pTM / ipTM** -- global fold confidence and interface confidence.
    ipTM > 0.8   interface likely correct
    0.6-0.8      plausible; needs independent support
    < 0.6        do not interpret the interface
    ColabFold ranks multimers by 0.8*ipTM + 0.2*pTM; that composite is
    reported but the raw ipTM is what gates interface work here.
"""

from __future__ import annotations

import argparse
import json
import re
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Any

import numpy as np

from gsdock.common import REPORT_DIR, Provenance

# Thresholds. Named, in one place, so a reviewer can argue with them.
PLDDT_POCKET_GRADE = 90.0    # side chains trustworthy
PLDDT_BACKBONE_GRADE = 70.0  # backbone trustworthy
PLDDT_DISORDER = 50.0
IPTM_INTERFACE_OK = 0.80
IPTM_INTERFACE_MAYBE = 0.60
PAE_RIGID = 5.0              # A; below this two residues are rigidly related


@dataclass
class ModelConfidence:
    job_id: str
    model_file: str
    is_multimer: bool
    mean_plddt: float
    ptm: float | None
    iptm: float | None
    ranking_score: float | None
    n_residues: int
    frac_pocket_grade: float
    frac_backbone_grade: float
    frac_disordered: float
    usable_segments: list[tuple[int, int]]      # 1-based, pLDDT >= backbone grade
    rigid_blocks: list[list[int]] = field(default_factory=list)
    interface_pae: float | None = None
    verdict: str = ""
    cautions: list[str] = field(default_factory=list)


# --------------------------------------------------------------------------
# Readers
# --------------------------------------------------------------------------


def plddt_from_structure(path: Path) -> tuple[np.ndarray, list[str]]:
    """Per-residue pLDDT from the B-factor column of a predicted model."""
    import gemmi

    st = gemmi.read_structure(str(path))
    st.setup_entities()
    vals: list[float] = []
    chains: list[str] = []
    for chain in st[0]:
        for res in chain:
            ca = res.find_atom("CA", "*")
            if ca is not None:
                vals.append(ca.b_iso)
                chains.append(chain.name)
    return np.asarray(vals, dtype=float), chains


def load_pae(path: Path) -> np.ndarray | None:
    """PAE matrix from a ColabFold/AFDB JSON, whichever schema it uses."""
    data = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(data, list) and data:
        data = data[0]
    for key in ("pae", "predicted_aligned_error", "distance"):
        if key in data:
            return np.asarray(data[key], dtype=float)
    return None


def load_scores(path: Path) -> dict[str, Any]:
    """ptm/iptm/plddt from a ColabFold ``*_scores_*.json``."""
    data = json.loads(path.read_text(encoding="utf-8"))
    out: dict[str, Any] = {}
    for k in ("ptm", "iptm", "ranking_confidence", "max_pae"):
        if k in data:
            out[k] = data[k]
    if "plddt" in data:
        out["plddt"] = np.asarray(data["plddt"], dtype=float)
    if "pae" in data:
        out["pae"] = np.asarray(data["pae"], dtype=float)
    return out


# --------------------------------------------------------------------------
# Analysis
# --------------------------------------------------------------------------


def segments_above(values: np.ndarray, threshold: float, min_len: int = 5) -> list[tuple[int, int]]:
    """Contiguous 1-based residue ranges with value >= threshold."""
    mask = values >= threshold
    segs: list[tuple[int, int]] = []
    start: int | None = None
    for i, ok in enumerate(mask):
        if ok and start is None:
            start = i
        elif not ok and start is not None:
            if i - start >= min_len:
                segs.append((start + 1, i))
            start = None
    if start is not None and len(mask) - start >= min_len:
        segs.append((start + 1, len(mask)))
    return segs


def rigid_blocks_from_pae(pae: np.ndarray, threshold: float = PAE_RIGID) -> list[list[int]]:
    """Group residues whose mutual PAE is low: domains that move as one unit.

    Greedy single-pass clustering on the symmetrised matrix. The point is
    not a perfect decomposition but to answer: can I treat these two
    regions as rigidly related? If they land in different blocks, no.
    """
    n = pae.shape[0]
    sym = (pae + pae.T) / 2.0
    unassigned = set(range(n))
    blocks: list[list[int]] = []
    while unassigned:
        seed = min(unassigned)
        block = [i for i in sorted(unassigned) if sym[seed, i] <= threshold]
        if not block:
            block = [seed]
        # keep only residues rigid with respect to the whole block
        block = [
            i for i in block if float(np.mean(sym[i, block])) <= threshold * 1.5
        ]
        if not block:
            block = [seed]
        blocks.append(block)
        unassigned -= set(block)
    return [b for b in blocks if len(b) >= 10]


def interface_pae(pae: np.ndarray, chain_of_residue: list[str]) -> float | None:
    """Mean PAE across the chain boundary -- the interface's own error."""
    chains = sorted(set(chain_of_residue))
    if len(chains) < 2 or pae.shape[0] != len(chain_of_residue):
        return None
    a = [i for i, c in enumerate(chain_of_residue) if c == chains[0]]
    b = [i for i, c in enumerate(chain_of_residue) if c != chains[0]]
    if not a or not b:
        return None
    block = np.concatenate([pae[np.ix_(a, b)].ravel(), pae[np.ix_(b, a)].ravel()])
    return float(np.mean(block))


def assess(
    job_id: str,
    model_path: Path,
    *,
    pae_path: Path | None = None,
    scores_path: Path | None = None,
) -> ModelConfidence:
    plddt, chain_of_residue = plddt_from_structure(model_path)
    is_multimer = len(set(chain_of_residue)) > 1

    scores: dict[str, Any] = {}
    if scores_path and scores_path.exists():
        scores = load_scores(scores_path)
    if "plddt" in scores and len(scores["plddt"]) == len(plddt):
        plddt = scores["plddt"]

    pae = scores.get("pae")
    if pae is None and pae_path and pae_path.exists():
        pae = load_pae(pae_path)

    n = len(plddt)
    conf = ModelConfidence(
        job_id=job_id,
        model_file=str(model_path),
        is_multimer=is_multimer,
        mean_plddt=round(float(np.mean(plddt)), 2) if n else 0.0,
        ptm=scores.get("ptm"),
        iptm=scores.get("iptm"),
        ranking_score=scores.get("ranking_confidence"),
        n_residues=n,
        frac_pocket_grade=round(float(np.mean(plddt >= PLDDT_POCKET_GRADE)), 4) if n else 0.0,
        frac_backbone_grade=round(float(np.mean(plddt >= PLDDT_BACKBONE_GRADE)), 4) if n else 0.0,
        frac_disordered=round(float(np.mean(plddt < PLDDT_DISORDER)), 4) if n else 0.0,
        usable_segments=segments_above(plddt, PLDDT_BACKBONE_GRADE),
    )

    if pae is not None and pae.shape[0] == n:
        conf.rigid_blocks = rigid_blocks_from_pae(pae)
        conf.interface_pae = (
            round(v, 2) if (v := interface_pae(pae, chain_of_residue)) is not None else None
        )
        if len(conf.rigid_blocks) > 1 and not is_multimer:
            conf.cautions.append(
                f"{len(conf.rigid_blocks)} rigid blocks detected: the model contains "
                f"domains whose RELATIVE orientation is not determined, despite "
                f"high local pLDDT. Dock within a block, never across blocks."
            )
    elif pae is not None:
        conf.cautions.append(
            f"PAE matrix is {pae.shape[0]}x{pae.shape[1]} but the model has {n} "
            f"residues -- mismatched files; PAE ignored"
        )
    else:
        conf.cautions.append("no PAE available: inter-domain geometry unverified")

    # --- verdict ----------------------------------------------------------
    if is_multimer:
        if conf.iptm is None:
            conf.verdict = "INCONCLUSIVE -- multimer without ipTM"
        elif conf.iptm >= IPTM_INTERFACE_OK:
            conf.verdict = "INTERFACE USABLE"
        elif conf.iptm >= IPTM_INTERFACE_MAYBE:
            conf.verdict = "INTERFACE PLAUSIBLE -- needs independent support"
            conf.cautions.append(
                "ipTM in the ambiguous band; re-run with more seeds and check "
                "whether the same interface recurs across seeds before using it"
            )
        else:
            conf.verdict = "INTERFACE REJECTED"
            conf.cautions.append("ipTM below 0.6: do not interpret this interface")
        if conf.interface_pae is not None and conf.interface_pae > 10.0:
            conf.cautions.append(
                f"mean interface PAE {conf.interface_pae} A is high even if ipTM passes"
            )
    else:
        if conf.frac_pocket_grade >= 0.70:
            conf.verdict = "POCKET-GRADE"
        elif conf.frac_backbone_grade >= 0.70:
            conf.verdict = "BACKBONE-GRADE -- side chains need repacking before docking"
        else:
            conf.verdict = "LOW CONFIDENCE -- not a docking substrate"

    if conf.frac_disordered > 0.30:
        conf.cautions.append(
            f"{conf.frac_disordered:.0%} of residues below pLDDT 50: this is a "
            f"prediction OF DISORDER. Trim before any pocket detection; do not "
            f"attempt to rescue it with more recycles."
        )
    return conf


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------


def discover_colabfold_outputs(result_dir: Path) -> list[dict[str, Path]]:
    """Find (model, scores, pae) triples in a colabfold_batch output folder."""
    found: list[dict[str, Path]] = []
    for pdb in sorted(list(result_dir.glob("*_relaxed_rank_*.pdb"))
                      or list(result_dir.glob("*_unrelaxed_rank_*.pdb"))):
        stem = pdb.stem
        base = re.sub(r"_(un)?relaxed_rank_\d+.*$", "", stem)
        rank = re.search(r"rank_(\d+)", stem)
        rank_s = rank.group(1) if rank else "001"
        entry: dict[str, Path] = {"model": pdb, "job": base}
        for cand in result_dir.glob(f"{base}_scores_rank_{rank_s}*.json"):
            entry["scores"] = cand
            break
        for cand in result_dir.glob(f"{base}_predicted_aligned_error*.json"):
            entry["pae"] = cand
            break
        found.append(entry)
    return found


def main() -> int:
    ap = argparse.ArgumentParser(description="Assess AlphaFold/ColabFold confidence.")
    ap.add_argument("result_dir", help="colabfold_batch output directory")
    ap.add_argument("--out", default=str(REPORT_DIR / "confidence.json"))
    args = ap.parse_args()

    rd = Path(args.result_dir)
    if not rd.is_dir():
        print(f"[confidence] not a directory: {rd}")
        return 2

    entries = discover_colabfold_outputs(rd)
    if not entries:
        print(f"[confidence] no ColabFold models found in {rd}")
        return 1

    prov = Provenance(stage="confidence", parameters={"result_dir": str(rd)})
    results: list[ModelConfidence] = []
    for e in entries:
        conf = assess(
            str(e["job"]),
            e["model"],
            pae_path=e.get("pae"),
            scores_path=e.get("scores"),
        )
        results.append(conf)
        print(
            f"[confidence] {conf.job_id:40s} pLDDT={conf.mean_plddt:5.1f} "
            f"ipTM={conf.iptm if conf.iptm is not None else '-':>5} "
            f"usable={conf.frac_backbone_grade:.0%}  {conf.verdict}"
        )
        for c in conf.cautions:
            print(f"    ! {c}")

    out = Path(args.out)
    out.write_text(json.dumps([asdict(r) for r in results], indent=2), encoding="utf-8")
    prov.add_output(out)
    print(f"[confidence] provenance {prov.write()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

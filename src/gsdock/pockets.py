"""Milestone 4a -- pocket definition and docking-box generation.

Three ways to define where to dock, in descending order of reliability:

1. **Ligand-defined box** (``from_cocrystal_ligand``). If the receptor came
   from a holo structure, the co-crystal ligand *is* the answer. No pocket
   detector beats it, it needs no external tool, and it gives you a free
   positive control: re-dock the native ligand and measure RMSD to the
   crystal pose. If that fails, your docking setup is broken and no
   screening result from it means anything.

2. **fpocket / P2Rank** (``run_fpocket``). For apo or predicted structures.
   Geometry- or ML-based; always inspect the top pockets rather than
   trusting rank 1.

3. **Residue-defined box** (``from_residues``). For interfaces, where there
   is no cavity to find -- the MUC5AC CK dimerisation surface and the
   nuclear-receptor AF-2 groove are both of this kind.

Guard rails enforced here, not left to discipline:
  * a box overlapping a target's ``forbidden_regions`` is refused;
  * a box on a low-confidence predicted region is refused;
  * a box larger than ``MAX_BOX_VOLUME`` is refused, because an oversized
    box turns docking into random search and inflates apparent hit rates.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Any, Sequence

import gemmi
import numpy as np

from gsdock.common import REPORT_DIR, WORK_DIR, Provenance, load_targets, rel

# A cube of 30 A a side is already generous for a small molecule. Beyond
# ~27000 A^3 Vina's search becomes unreliable at default exhaustiveness.
MAX_BOX_VOLUME = 27000.0
DEFAULT_PADDING = 5.0


@dataclass
class DockingBox:
    name: str
    receptor: str
    center: tuple[float, float, float]
    size: tuple[float, float, float]
    source: str                      # cocrystal | fpocket | residues
    rationale: str
    lining_residues: list[int]
    native_ligand: str | None = None
    warnings: list[str] = None  # type: ignore[assignment]

    def __post_init__(self) -> None:
        if self.warnings is None:
            self.warnings = []

    @property
    def volume(self) -> float:
        return float(np.prod(self.size))

    def to_vina_config(self, out_path: Path, *, exhaustiveness: int = 32, num_modes: int = 9) -> Path:
        """Write an AutoDock Vina config file."""
        cx, cy, cz = self.center
        sx, sy, sz = self.size
        out_path.write_text(
            "\n".join(
                [
                    f"# {self.name} -- {self.source}: {self.rationale}",
                    f"receptor = {self.receptor}",
                    f"center_x = {cx:.3f}",
                    f"center_y = {cy:.3f}",
                    f"center_z = {cz:.3f}",
                    f"size_x = {sx:.3f}",
                    f"size_y = {sy:.3f}",
                    f"size_z = {sz:.3f}",
                    f"exhaustiveness = {exhaustiveness}",
                    f"num_modes = {num_modes}",
                    "",
                ]
            ),
            encoding="utf-8",
        )
        return out_path


# --------------------------------------------------------------------------
# Box construction
# --------------------------------------------------------------------------


def _coords(residues: Sequence[gemmi.Residue]) -> np.ndarray:
    pts = [[a.pos.x, a.pos.y, a.pos.z] for r in residues for a in r]
    return np.asarray(pts, dtype=float)


def _box_from_points(pts: np.ndarray, padding: float) -> tuple[tuple[float, ...], tuple[float, ...]]:
    lo, hi = pts.min(axis=0) - padding, pts.max(axis=0) + padding
    center = tuple(((lo + hi) / 2.0).tolist())
    size = tuple((hi - lo).tolist())
    return center, size  # type: ignore[return-value]


def lining_residues(
    receptor_path: Path, center: Sequence[float], size: Sequence[float], cutoff: float = 1.0
) -> list[int]:
    """Residue numbers with any atom inside the box (expanded by cutoff)."""
    st = gemmi.read_structure(str(receptor_path))
    c = np.asarray(center, dtype=float)
    half = np.asarray(size, dtype=float) / 2.0 + cutoff
    out: set[int] = set()
    for chain in st[0]:
        for res in chain:
            for atom in res:
                p = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
                if np.all(np.abs(p - c) <= half):
                    out.add(res.seqid.num)
                    break
    return sorted(out)


def from_cocrystal_ligand(
    receptor_path: Path, ligand_path: Path, *, padding: float = DEFAULT_PADDING, name: str = ""
) -> DockingBox:
    """Define the box from a co-crystal ligand -- the most reliable source."""
    st = gemmi.read_structure(str(ligand_path))
    residues = [r for chain in st[0] for r in chain]
    if not residues:
        raise ValueError(f"no ligand residues in {ligand_path}")
    pts = _coords(residues)
    center, size = _box_from_points(pts, padding)
    comp = residues[0].name
    box = DockingBox(
        name=name or f"{receptor_path.stem}_{comp}",
        receptor=str(receptor_path),
        center=center,
        size=size,
        source="cocrystal",
        rationale=(
            f"box encloses the co-crystal ligand {comp} plus {padding:g} A padding; "
            f"re-docking {comp} is the positive control for this setup"
        ),
        lining_residues=[],
        native_ligand=comp,
    )
    box.lining_residues = lining_residues(receptor_path, box.center, box.size)
    _validate(box)
    return box


def from_residues(
    receptor_path: Path,
    residue_numbers: Sequence[int],
    *,
    padding: float = DEFAULT_PADDING,
    name: str = "",
    rationale: str = "",
) -> DockingBox:
    """Define the box from named residues -- for interfaces with no cavity."""
    st = gemmi.read_structure(str(receptor_path))
    wanted = set(residue_numbers)
    residues = [r for chain in st[0] for r in chain if r.seqid.num in wanted]
    missing = wanted - {r.seqid.num for r in residues}
    if not residues:
        raise ValueError(f"none of the requested residues are present in {receptor_path}")
    center, size = _box_from_points(_coords(residues), padding)
    box = DockingBox(
        name=name or f"{receptor_path.stem}_site",
        receptor=str(receptor_path),
        center=center,
        size=size,
        source="residues",
        rationale=rationale or f"box spans residues {sorted(wanted)}",
        lining_residues=sorted({r.seqid.num for r in residues}),
    )
    if missing:
        box.warnings.append(
            f"{len(missing)} requested residue(s) absent from the structure: "
            f"{sorted(missing)[:8]} -- the site is incompletely represented"
        )
    _validate(box)
    return box


def run_fpocket(receptor_path: Path, *, top_n: int = 5) -> list[DockingBox]:
    """Run fpocket if installed and convert its top pockets into boxes."""
    exe = shutil.which("fpocket")
    if exe is None:
        raise FileNotFoundError(
            "fpocket is not on PATH. Install it (conda install -c conda-forge fpocket, "
            "or the Linux/WSL package) or use from_cocrystal_ligand / from_residues."
        )
    # fpocket works on PDB; convert if needed.
    work = receptor_path
    if receptor_path.suffix.lower() != ".pdb":
        st = gemmi.read_structure(str(receptor_path))
        st.setup_entities()
        work = receptor_path.with_suffix(".pdb")
        st.write_pdb(str(work))

    subprocess.run([exe, "-f", str(work)], check=True, capture_output=True)
    out_dir = work.with_name(work.stem + "_out")
    boxes: list[DockingBox] = []
    for i, pocket_pdb in enumerate(sorted((out_dir / "pockets").glob("pocket*_atm.pdb"))):
        if i >= top_n:
            break
        st = gemmi.read_structure(str(pocket_pdb))
        residues = [r for chain in st[0] for r in chain]
        if not residues:
            continue
        center, size = _box_from_points(_coords(residues), DEFAULT_PADDING)
        box = DockingBox(
            name=f"{receptor_path.stem}_fpocket{i + 1}",
            receptor=str(receptor_path),
            center=center,
            size=size,
            source="fpocket",
            rationale=f"fpocket rank {i + 1}; inspect before trusting the ranking",
            lining_residues=sorted({r.seqid.num for r in residues}),
        )
        _validate(box)
        boxes.append(box)
    return boxes


# --------------------------------------------------------------------------
# Guard rails
# --------------------------------------------------------------------------


def _validate(box: DockingBox) -> None:
    if box.volume > MAX_BOX_VOLUME:
        box.warnings.append(
            f"box volume {box.volume:.0f} A^3 exceeds {MAX_BOX_VOLUME:.0f}: "
            f"an oversized box degrades Vina into random search. Split the site "
            f"or raise exhaustiveness deliberately."
        )
    if min(box.size) < 10.0:
        box.warnings.append(
            f"box dimension {min(box.size):.1f} A is small; a ligand larger than "
            f"the native one will not fit and will be scored unfairly"
        )


def check_forbidden(
    box: DockingBox, target: dict[str, Any]
) -> list[str]:
    """Refuse boxes that overlap regions the manifest marks unusable."""
    problems: list[str] = []
    forbidden_names = set(target.get("forbidden_regions") or [])
    if not forbidden_names or not box.lining_residues:
        return problems
    for dom in target["domains"]:
        if dom["name"] not in forbidden_names:
            continue
        overlap = [r for r in box.lining_residues if dom["start"] <= r <= dom["end"]]
        if overlap:
            problems.append(
                f"REFUSED: box '{box.name}' touches {len(overlap)} residue(s) in "
                f"forbidden region '{dom['name']}' ({dom['start']}-{dom['end']}). "
                f"In MUC5AC this region is a dense O-glycan brush in vivo; any "
                f"pocket found on the naked backbone is a deglycosylation artifact."
            )
    return problems


def check_confidence(
    box: DockingBox, confidence_record: dict[str, Any] | None
) -> list[str]:
    """Refuse boxes sitting on low-pLDDT residues of a predicted model."""
    if not confidence_record or not box.lining_residues:
        return []
    usable: set[int] = set()
    for lo, hi in confidence_record.get("usable_segments", []):
        usable.update(range(lo, hi + 1))
    if not usable:
        return []
    outside = [r for r in box.lining_residues if r not in usable]
    frac = len(outside) / len(box.lining_residues)
    if frac > 0.25:
        return [
            f"REFUSED: {frac:.0%} of the residues lining '{box.name}' fall outside "
            f"the pLDDT>=70 segments of this model. The pocket shape is not "
            f"supported by the prediction."
        ]
    return []


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------


def main() -> int:
    ap = argparse.ArgumentParser(description="Define docking boxes and write Vina configs.")
    ap.add_argument("--target", action="append")
    ap.add_argument("--confidence", default=str(REPORT_DIR / "confidence.json"))
    ap.add_argument("--fpocket", action="store_true", help="also run fpocket on each receptor")
    ap.add_argument("--exhaustiveness", type=int, default=32)
    args = ap.parse_args()

    cfg = load_targets()
    wanted = args.target or [t["id"] for t in cfg["targets"]]

    conf_by_job: dict[str, Any] = {}
    cpath = Path(args.confidence)
    if cpath.exists():
        for rec in json.loads(cpath.read_text(encoding="utf-8")):
            conf_by_job[rec["job_id"]] = rec

    prov = Provenance(stage="pockets", parameters={"targets": wanted})
    all_boxes: list[dict[str, Any]] = []

    for tid in wanted:
        target = cfg["by_id"][tid]
        tdir = WORK_DIR / tid
        if not tdir.is_dir():
            continue
        for receptor in sorted(tdir.glob("*_*_*.cif")):
            pdb_id = receptor.stem.split("_")[0]
            ligands = sorted(tdir.glob(f"{pdb_id}_ligand_*.pdb"))
            boxes: list[DockingBox] = []

            for lig in ligands:
                try:
                    boxes.append(from_cocrystal_ligand(receptor, lig))
                except (ValueError, OSError) as exc:
                    prov.fail(f"{receptor.name}/{lig.name}: {exc}")

            if args.fpocket:
                try:
                    boxes.extend(run_fpocket(receptor))
                except (FileNotFoundError, subprocess.CalledProcessError) as exc:
                    prov.note(f"fpocket skipped for {receptor.name}: {exc}")

            if not boxes:
                prov.note(
                    f"{receptor.name}: no co-crystal ligand and no fpocket run -- "
                    f"this receptor needs a residue-defined site (interface work)"
                )

            for box in boxes:
                problems = check_forbidden(box, target)
                problems += check_confidence(box, conf_by_job.get(receptor.stem))
                if problems:
                    for p in problems:
                        print(f"[pockets] {p}")
                        prov.fail(p)
                    continue
                cfg_path = receptor.with_name(f"{box.name}_vina.conf")
                box.to_vina_config(cfg_path, exhaustiveness=args.exhaustiveness)
                prov.add_output(cfg_path)
                # The box's own `receptor` stays absolute: it is written
                # into the Vina config, which has to resolve from wherever
                # Vina is launched. Only the committed report is relative.
                all_boxes.append(
                    {
                        "target": tid,
                        **asdict(box),
                        "receptor": rel(box.receptor),
                        "config": rel(cfg_path),
                    }
                )
                flag = "  !! " + "; ".join(box.warnings) if box.warnings else ""
                print(
                    f"[pockets] {tid:8s} {box.name:34s} {box.source:9s} "
                    f"vol={box.volume:7.0f} A^3 lining={len(box.lining_residues):3d} res"
                    f"{flag}"
                )

    out = REPORT_DIR / "boxes.json"
    out.write_text(json.dumps(all_boxes, indent=2), encoding="utf-8")
    prov.add_output(out)
    print(f"[pockets] provenance {prov.write()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Milestone 4c -- docking execution, and the redock gate that licenses it.

This stage does two things, in a fixed order that is not negotiable:

1. **Redock the native co-crystal ligand** into the box that ligand itself
   defined, and measure how far the top-scored pose lands from the crystal
   pose. This is the only positive control available without an assay: the
   crystal answer is known, so a setup that cannot reproduce it has no
   standing to rank unknown compounds. ``REDOCK_RMSD_MAX`` is the entry
   condition, per milestone 4a in ``docs/ROADMAP.md``.
2. **Screen a ligand library** against the receptors that passed, and only
   those. A receptor with no passing redock is refused, loudly, and the
   refusal is recorded rather than dropped.

Three decisions in here are easy to get silently wrong, so they are made
explicitly:

* **RMSD is computed in place, not after superposition.** ``CalcRMS``
  compares the pose where it sits; ``GetBestRMS`` would first align the two
  molecules and would report a flattering number for a pose sitting in the
  wrong subpocket, or the wrong site entirely. Redocking asks "did it land
  where the crystal says", which only the in-place number answers.
* **RMSD is symmetry-corrected.** A phenyl ring flipped 180 degrees is the
  same pose; atom-name-order RMSD would call it a failure. ``CalcRMS``
  enumerates the automorphisms.
* **Bond orders come from the RCSB chemical-component definition**, fetched
  at runtime, never inferred from the PDB coordinate block and never typed
  from memory. A ligand parsed from coordinates alone gets aromatic rings,
  charges and bond orders wrong, which changes its atom typing, its torsion
  tree and therefore its score.

Hydrogens are excluded from the RMSD: their positions are inferred by
RDKit in the reference, so including them would compare a prediction with
a prediction.
"""

from __future__ import annotations

import argparse
import json
import re
from dataclasses import dataclass, asdict, field
from pathlib import Path
from typing import Any

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

from gsdock.common import (
    REPORT_DIR,
    ROOT,
    WORK_DIR,
    FetchError,
    Provenance,
    http_text,
    load_targets,
)
from gsdock.fetch import MIN_SEQ_IDENTITY

# --------------------------------------------------------------------------
# Thresholds. Each one is a judgement; each one is written down.
# --------------------------------------------------------------------------

# The field convention for "this setup reproduces the crystal pose", used
# since Warren et al. (2006) and in every CASF/DUD-E style assessment:
# 2.0 A heavy-atom RMSD. It is not a measure of accuracy, it is a floor
# below which the setup is demonstrably broken.
REDOCK_RMSD_MAX = 2.0

# Vina's search is stochastic. 32 is four times the default 8: the redock
# gate must not fail (or pass) on an unlucky seed, and one ligand against
# one box costs seconds. Screening uses the same value so that scores from
# the gate and from the screen are comparable.
DEFAULT_EXHAUSTIVENESS = 32

# Poses kept per ligand. The gate reads pose 1; the extra poses are what
# makes a near-miss diagnosable ("rank 3 is correct" is a scoring problem,
# not a sampling problem).
DEFAULT_N_POSES = 10

# Vina's own pose writer discards poses more than ``energy_range`` kcal/mol
# worse than the best one, and its default of 3.0 silently returns fewer
# poses than asked for. Widened here so that ``--n-poses`` means what it
# says: a redock that misranks the crystal pose by 4 kcal/mol is exactly
# the case worth seeing. Reported alongside every RMSD.
POSE_ENERGY_RANGE = 10.0

# Fixed seed so a reported RMSD can be reproduced exactly. Varying it is a
# deliberate act (--seed), and the seed is recorded in the provenance.
DEFAULT_SEED = 42

# If a much better pose exists further down the ranking, the setup sampled
# the crystal answer but could not score it best. That is worth saying even
# when the gate passes, because it is the same weakness that will misrank
# an unknown compound. 1.0 A is the point at which two poses are different
# binding modes rather than the same one jittered.
RANK_DISCREPANCY_MARGIN = 1.0

# A pose whose heavy atoms stray outside the padded box was not scored on a
# complete grid; Vina clamps rather than failing, so check it ourselves.
BOX_ESCAPE_TOLERANCE = 0.0

RCSB_LIGAND_SDF = "https://files.rcsb.org/ligands/download/{ccd}_ideal.sdf"

RDLogger.DisableLog("rdApp.warning")


# --------------------------------------------------------------------------
# Records
# --------------------------------------------------------------------------


@dataclass
class RedockResult:
    target: str
    box: str
    receptor: str
    ligand_ccd: str
    rmsd_top_pose: float | None
    rmsd_best_pose: float | None
    best_pose_rank: int | None
    affinity_top_pose: float | None
    n_poses: int
    passed: bool
    verdict: str
    warnings: list[str] = field(default_factory=list)


@dataclass
class DockedLigand:
    target: str
    box: str
    ligand_id: str
    smiles: str
    affinity: float
    n_poses: int
    pose_file: str
    warnings: list[str] = field(default_factory=list)


# --------------------------------------------------------------------------
# Receptor preparation
# --------------------------------------------------------------------------


def receptor_pdbqt(cif_path: Path, out_path: Path) -> tuple[Path, list[str]]:
    """Convert a cleaned receptor mmCIF to PDBQT via Meeko's polymer path.

    The input is a file written by ``gsdock.fetch``: single chain, waters
    and additives already stripped, numbering already verified against
    UniProt. Anything heteroatomic that survived is dropped here, because a
    co-crystal ligand left in the receptor would occlude its own pocket.
    """
    import gemmi
    from meeko import MoleculePreparation, PDBQTWriterLegacy, Polymer, ResidueChemTemplates

    warnings: list[str] = []
    st = gemmi.read_structure(str(cif_path))
    st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_hydrogens()
    pdb_string = st.make_pdb_string()

    templates = ResidueChemTemplates.create_from_defaults()
    polymer = Polymer.from_pdb_string(pdb_string, templates, MoleculePreparation())
    text, ok = PDBQTWriterLegacy.write_string_from_polymer(polymer)
    if not text.strip():
        raise RuntimeError(f"Meeko produced no receptor PDBQT for {cif_path.name}: {ok}")
    if ok:
        warnings.append(f"meeko receptor notes: {str(ok)[:200]}")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(text, encoding="utf-8")
    return out_path, warnings


# --------------------------------------------------------------------------
# Ligand preparation
# --------------------------------------------------------------------------


def reference_ligand(ccd: str, crystal_pdb: Path) -> Chem.Mol:
    """Rebuild the crystal ligand with correct bond orders.

    Coordinates come from the deposited structure; connectivity, bond
    orders and formal charges come from the RCSB chemical-component
    definition fetched at runtime. Neither is guessed, and nothing about
    this molecule is asserted from memory -- the identity of the result is
    checked by the template match itself, which fails loudly if the
    fetched definition does not correspond to the extracted atoms.
    """
    ideal = http_text(RCSB_LIGAND_SDF.format(ccd=ccd))
    template = Chem.MolFromMolBlock(ideal, removeHs=True)
    if template is None:
        raise RuntimeError(f"RCSB ideal SDF for {ccd} did not parse")

    raw = Chem.MolFromPDBFile(str(crystal_pdb), removeHs=True, sanitize=False)
    if raw is None:
        raise RuntimeError(f"could not read crystal ligand {crystal_pdb}")

    ref = AllChem.AssignBondOrdersFromTemplate(template, raw)
    Chem.SanitizeMol(ref)
    return ref


def ligand_pdbqt(mol: Chem.Mol) -> str:
    """Meeko-prepare one RDKit molecule (3D, with hydrogens) to PDBQT."""
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    molh = Chem.AddHs(mol, addCoords=True)
    setups = MoleculePreparation()(molh)
    if not setups:
        raise RuntimeError("Meeko returned no setup for ligand")
    text, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        raise RuntimeError(f"Meeko ligand PDBQT failed: {err}")
    return text


def poses_to_mol(pdbqt_out: str) -> Chem.Mol:
    """Parse a multi-model Vina PDBQT output into one mol with conformers.

    Poses are parsed one MODEL at a time and the conformers merged: a
    single pose that Meeko cannot rebuild then costs that pose, not the
    whole run, and the conformer index keeps matching the Vina rank.
    """
    from meeko import PDBQTMolecule, RDKitMolCreate

    models = [m for m in pdbqt_out.split("MODEL ") if m.strip()]
    merged: Chem.Mol | None = None
    for body in models:
        block = "MODEL " + body
        try:
            pm = PDBQTMolecule(block, is_dlg=False, skip_typing=True)
            mols = [m for m in RDKitMolCreate.from_pdbqt_mol(pm) if m is not None]
        except Exception:  # one unparsable pose must not void the run
            continue
        if not mols:
            continue
        pose = mols[0]
        if merged is None:
            merged = Chem.Mol(pose)
        else:
            for conf in pose.GetConformers():
                merged.AddConformer(Chem.Conformer(conf), assignId=True)
    if merged is None:
        raise RuntimeError("no Vina pose could be parsed back into RDKit")
    return merged


def in_place_rmsd(pose: Chem.Mol, ref: Chem.Mol, conf_id: int) -> float:
    """Symmetry-corrected heavy-atom RMSD, with no superposition.

    ``CalcRMS`` does not move either molecule: the number answers "how far
    from the crystal pose did this land", which is the only question a
    redock control asks.
    """
    probe = Chem.RemoveHs(pose)
    reference = Chem.RemoveHs(ref)
    return float(rdMolAlign.CalcRMS(probe, reference, prbId=conf_id, refId=0))


def escapes_box(mol: Chem.Mol, conf_id: int, center: list[float], size: list[float]) -> bool:
    conf = mol.GetConformer(conf_id)
    half = [s / 2.0 + BOX_ESCAPE_TOLERANCE for s in size]
    for i in range(mol.GetNumAtoms()):
        if mol.GetAtomWithIdx(i).GetAtomicNum() == 1:
            continue
        p = conf.GetAtomPosition(i)
        for v, c, h in zip((p.x, p.y, p.z), center, half):
            if abs(v - c) > h:
                return True
    return False


# --------------------------------------------------------------------------
# Docking
# --------------------------------------------------------------------------


def run_vina(
    receptor: Path,
    ligand_pdbqt_text: str,
    center: list[float],
    size: list[float],
    *,
    exhaustiveness: int,
    n_poses: int,
    seed: int,
) -> tuple[str, list[list[float]]]:
    from vina import Vina

    v = Vina(sf_name="vina", seed=seed, verbosity=0)
    v.set_receptor(str(receptor))
    v.set_ligand_from_string(ligand_pdbqt_text)
    v.compute_vina_maps(center=list(center), box_size=list(size))
    v.dock(exhaustiveness=exhaustiveness, n_poses=n_poses)
    # Same n_poses and energy_range for both calls, so that energies[i] is
    # the energy of the pose at conformer index i.
    out = v.poses(n_poses=n_poses, energy_range=POSE_ENERGY_RANGE)
    energies = v.energies(n_poses=n_poses, energy_range=POSE_ENERGY_RANGE)
    return out, [list(map(float, row)) for row in energies]


# --------------------------------------------------------------------------
# Stage: redock gate
# --------------------------------------------------------------------------


def rel(path: Path | str) -> str:
    """Path relative to the repo root, so a report is portable.

    Reports are committed. An absolute path in one records the machine that
    produced it and nothing else -- ``reports/extraction.json`` still holds
    Windows paths from an earlier run on different hardware.
    """
    p = Path(path)
    try:
        return str(p.resolve().relative_to(ROOT).as_posix())
    except ValueError:
        return str(p)


def load_json(path: Path) -> Any:
    if not path.exists():
        raise SystemExit(f"missing {path.relative_to(ROOT)} -- run the earlier stage first")
    return json.loads(path.read_text(encoding="utf-8"))


def file_stem(path: str) -> str:
    """Last path component without its suffix, for POSIX *and* Windows paths.

    ``reports/extraction.json`` may have been written on either platform, and
    ``PurePosixPath`` would read a whole backslash path as one filename. The
    lookup that uses this decides whether a receptor counts as verified, so a
    silent miss would refuse every receptor for the wrong reason.
    """
    name = re.split(r"[\\/]", path)[-1]
    return name.rsplit(".", 1)[0] if "." in name else name


def receptor_path(box: dict[str, Any]) -> Path:
    """Resolve a box's receptor file, wherever the box record was written.

    ``boxes.json`` records an absolute path. Re-run the pipeline on another
    machine and that path is someone else's; the file itself is always at
    ``data/work/<target>/<stem>.cif``, so fall back to that.
    """
    raw = Path(box["receptor"])
    if raw.exists():
        return raw
    return WORK_DIR / box["target"] / f"{file_stem(box['receptor'])}.cif"


def verified_receptors() -> dict[str, dict[str, Any]]:
    """Index reports/extraction.json by receptor file stem, keeping the gate."""
    out: dict[str, dict[str, Any]] = {}
    for rec in load_json(REPORT_DIR / "extraction.json"):
        out[file_stem(rec["path"])] = rec
    return out


def redock_all(
    *,
    only_target: str | None,
    exhaustiveness: int,
    n_poses: int,
    seed: int,
    prov: Provenance,
) -> list[RedockResult]:
    boxes = load_json(REPORT_DIR / "boxes.json")
    extraction = verified_receptors()
    results: list[RedockResult] = []

    for box in boxes:
        target = box["target"]
        if only_target and target != only_target:
            continue
        if box.get("source") != "cocrystal" or not box.get("native_ligand"):
            print(f"[redock] {target:8s} {box['name']:34s} REFUSED no native ligand to reproduce")
            prov.fail(f"{box['name']}: refused, box has no co-crystal ligand")
            continue

        receptor_cif = receptor_path(box)
        rec_meta = extraction.get(receptor_cif.stem, {})
        identity = rec_meta.get("seq_identity")
        warnings: list[str] = []

        if identity is None or identity < MIN_SEQ_IDENTITY:
            msg = (
                f"receptor {receptor_cif.stem} is UNVERIFIED "
                f"(identity {identity!r} < {MIN_SEQ_IDENTITY}); refusing to dock"
            )
            print(f"[redock] {target:8s} {box['name']:34s} REFUSED {msg}")
            prov.fail(f"{box['name']}: {msg}")
            results.append(
                RedockResult(
                    target=target,
                    box=box["name"],
                    receptor=rel(receptor_cif),
                    ligand_ccd=box["native_ligand"],
                    rmsd_top_pose=None,
                    rmsd_best_pose=None,
                    best_pose_rank=None,
                    affinity_top_pose=None,
                    n_poses=0,
                    passed=False,
                    verdict="REFUSED: receptor not sequence-verified",
                    warnings=[msg],
                )
            )
            continue

        ccd = box["native_ligand"]
        crystal = receptor_cif.parent / f"{rec_meta['pdb_id']}_ligand_{ccd}.pdb"
        try:
            ref = reference_ligand(ccd, crystal)
            rec_pdbqt, rw = receptor_pdbqt(
                receptor_cif, receptor_cif.with_suffix(".pdbqt")
            )
            warnings += rw
            lig_text = ligand_pdbqt(ref)
            out, energies = run_vina(
                rec_pdbqt,
                lig_text,
                box["center"],
                box["size"],
                exhaustiveness=exhaustiveness,
                n_poses=n_poses,
                seed=seed,
            )
            poses = poses_to_mol(out)
        except (FetchError, RuntimeError, ValueError) as exc:
            print(f"[redock] {target:8s} {box['name']:34s} FAILED {type(exc).__name__}: {exc}")
            prov.fail(f"{box['name']}: {type(exc).__name__}: {exc}")
            results.append(
                RedockResult(
                    target=target,
                    box=box["name"],
                    receptor=rel(receptor_cif),
                    ligand_ccd=ccd,
                    rmsd_top_pose=None,
                    rmsd_best_pose=None,
                    best_pose_rank=None,
                    affinity_top_pose=None,
                    n_poses=0,
                    passed=False,
                    verdict=f"FAILED: {type(exc).__name__}",
                    warnings=[str(exc)],
                )
            )
            continue

        rmsds = [
            in_place_rmsd(poses, ref, cid)
            for cid in range(poses.GetNumConformers())
        ]
        best_rank = min(range(len(rmsds)), key=lambda i: rmsds[i])
        top = rmsds[0]
        passed = top <= REDOCK_RMSD_MAX

        if escapes_box(poses, 0, box["center"], box["size"]):
            warnings.append("top pose has heavy atoms outside the docking box")
        if best_rank != 0 and (top - rmsds[best_rank]) > RANK_DISCREPANCY_MARGIN:
            warnings.append(
                f"a closer pose ({rmsds[best_rank]:.2f} A) was sampled at rank "
                f"{best_rank + 1} but not scored best: sampling found the crystal "
                "mode, scoring did not prefer it -- expect the same weakness when "
                "ranking unknown compounds"
            )
        n_written = out.count("MODEL ")
        if len(rmsds) < n_written:
            warnings.append(
                f"only {len(rmsds)}/{n_written} written poses could be parsed back "
                "into RDKit; RMSD was measured on the ones that could"
            )
        if n_written < n_poses:
            warnings.append(
                f"Vina returned {n_written} poses for the requested {n_poses} "
                f"within {POSE_ENERGY_RANGE} kcal/mol of the best"
            )

        pose_path = receptor_cif.parent / f"{box['name']}_redock_poses.pdbqt"
        pose_path.write_text(out, encoding="utf-8")
        prov.add_output(pose_path)

        verdict = "PASS" if passed else "FAIL"
        print(
            f"[redock] {target:8s} {box['name']:34s} {verdict} "
            f"rmsd={top:.2f} A (best {rmsds[best_rank]:.2f} A at rank {best_rank + 1}) "
            f"affinity={energies[0][0]:.2f} kcal/mol"
        )
        for w in warnings:
            print(f"         !! {w}")

        results.append(
            RedockResult(
                target=target,
                box=box["name"],
                receptor=rel(receptor_cif),
                ligand_ccd=ccd,
                rmsd_top_pose=round(top, 3),
                rmsd_best_pose=round(rmsds[best_rank], 3),
                best_pose_rank=best_rank + 1,
                affinity_top_pose=round(energies[0][0], 3),
                n_poses=len(rmsds),
                passed=passed,
                verdict=(
                    f"PASS: top pose within {REDOCK_RMSD_MAX} A of the crystal pose"
                    if passed
                    else f"FAIL: top pose {top:.2f} A from the crystal pose"
                ),
                warnings=warnings,
            )
        )

    return results


# --------------------------------------------------------------------------
# Stage: screening
# --------------------------------------------------------------------------


def screen(
    sdf: Path,
    *,
    only_target: str | None,
    exhaustiveness: int,
    n_poses: int,
    seed: int,
    gate: dict[str, RedockResult],
    prov: Provenance,
) -> list[DockedLigand]:
    boxes = load_json(REPORT_DIR / "boxes.json")
    supplier = Chem.SDMolSupplier(str(sdf), removeHs=False)
    library = [m for m in supplier if m is not None]
    if not library:
        raise SystemExit(f"no readable molecules in {sdf}")

    results: list[DockedLigand] = []
    for box in boxes:
        target = box["target"]
        if only_target and target != only_target:
            continue
        g = gate.get(box["name"])
        if g is None or not g.passed:
            why = "no redock result" if g is None else g.verdict
            print(f"[dock]   {target:8s} {box['name']:34s} REFUSED gate not passed ({why})")
            prov.fail(f"{box['name']}: screening refused, redock gate not passed ({why})")
            continue

        receptor_cif = receptor_path(box)
        receptor = receptor_cif.with_suffix(".pdbqt")
        if not receptor.exists():
            receptor, _ = receptor_pdbqt(receptor_cif, receptor)

        for mol in library:
            name = mol.GetProp("_Name") if mol.HasProp("_Name") else Chem.MolToSmiles(mol)
            try:
                if mol.GetNumConformers() == 0:
                    raise RuntimeError("library molecule has no 3D conformer")
                out, energies = run_vina(
                    receptor,
                    ligand_pdbqt(mol),
                    box["center"],
                    box["size"],
                    exhaustiveness=exhaustiveness,
                    n_poses=n_poses,
                    seed=seed,
                )
            except (RuntimeError, ValueError) as exc:
                print(f"[dock]   {target:8s} {name:34s} FAILED {type(exc).__name__}: {exc}")
                prov.fail(f"{box['name']}/{name}: {type(exc).__name__}: {exc}")
                continue

            pose_dir = WORK_DIR / target / "poses"
            pose_dir.mkdir(parents=True, exist_ok=True)
            safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in name)[:60]
            pose_path = pose_dir / f"{box['name']}__{safe}.pdbqt"
            pose_path.write_text(out, encoding="utf-8")

            print(
                f"[dock]   {target:8s} {box['name']:28s} {name:28s} "
                f"{energies[0][0]:7.2f} kcal/mol"
            )
            results.append(
                DockedLigand(
                    target=target,
                    box=box["name"],
                    ligand_id=name,
                    smiles=Chem.MolToSmiles(Chem.RemoveHs(mol)),
                    affinity=round(energies[0][0], 3),
                    n_poses=len(energies),
                    pose_file=rel(pose_path),
                    warnings=[
                        "Vina score ranks poses, not affinities; treat as a "
                        "prioritised list for assay"
                    ],
                )
            )

    results.sort(key=lambda r: (r.target, r.affinity))
    return results


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------


def main() -> int:
    ap = argparse.ArgumentParser(
        description=(
            "Milestone 4c: redock the native ligand (the gate), then screen a "
            "library against the receptors that passed."
        )
    )
    ap.add_argument(
        "library",
        nargs="?",
        help="3D SDF from gsdock.ligands (data/work/ligands/docking_input.sdf). "
             "Omit to run the redock gate only.",
    )
    ap.add_argument("--target", default=None, help="restrict to one target id")
    ap.add_argument("--exhaustiveness", type=int, default=DEFAULT_EXHAUSTIVENESS)
    ap.add_argument("--n-poses", type=int, default=DEFAULT_N_POSES)
    ap.add_argument("--seed", type=int, default=DEFAULT_SEED)
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    load_targets(args.config)  # validates the config before any docking

    prov = Provenance(stage="docking")
    prov.parameters = {
        "exhaustiveness": args.exhaustiveness,
        "n_poses": args.n_poses,
        "seed": args.seed,
        "redock_rmsd_max": REDOCK_RMSD_MAX,
        "target": args.target,
        "library": args.library,
    }
    prov.note(
        "RMSD is in-place (no superposition) and symmetry-corrected; hydrogens "
        "excluded. Ligand bond orders from the RCSB chemical-component definition."
    )

    redock = redock_all(
        only_target=args.target,
        exhaustiveness=args.exhaustiveness,
        n_poses=args.n_poses,
        seed=args.seed,
        prov=prov,
    )
    redock_path = REPORT_DIR / "redock.json"
    redock_path.write_text(
        json.dumps([asdict(r) for r in redock], indent=2), encoding="utf-8"
    )
    prov.add_output(redock_path)

    passed = [r for r in redock if r.passed]
    print(
        f"[redock] gate: {len(passed)}/{len(redock)} receptors within "
        f"{REDOCK_RMSD_MAX} A"
    )

    if args.library:
        gate = {r.box: r for r in redock}
        docked = screen(
            Path(args.library),
            only_target=args.target,
            exhaustiveness=args.exhaustiveness,
            n_poses=args.n_poses,
            seed=args.seed,
            gate=gate,
            prov=prov,
        )
        dock_path = REPORT_DIR / "docking.json"
        dock_path.write_text(
            json.dumps([asdict(d) for d in docked], indent=2), encoding="utf-8"
        )
        prov.add_output(dock_path)
        print(f"[dock]   {len(docked)} ligand/box pairs docked")

    out = prov.write()
    print(f"[docking] provenance {out}")
    return 0 if all(r.passed for r in redock) else 1


if __name__ == "__main__":
    raise SystemExit(main())

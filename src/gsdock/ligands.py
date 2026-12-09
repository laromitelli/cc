"""Milestone 4b -- ligand preparation and physicochemical / ADMET filtering.

Filters a candidate library BEFORE docking, because docking a molecule you
would never develop is wasted compute, and because scoring functions are
biased towards large greasy molecules -- so an unfiltered library produces
a hit list dominated by compounds that will never be oral drugs.

Filters implemented (all RDKit, all open-source):
  * Lipinski Ro5 and Veber     -- oral bioavailability heuristics
  * QED                        -- composite drug-likeness, 0-1
  * PAINS (RDKit FilterCatalog)-- frequent-hitter substructures
  * Brenk / NIH                -- unstable, reactive, toxicophoric groups
  * ligand efficiency guards   -- heavy-atom count bounds

A deliberate target-specific note: FXR and LXR agonists are a notoriously
lipophilic chemotype (the bile-acid and T0901317 scaffolds both sit at or
past the Ro5 edge). A strict Ro5 gate would discard the known actives --
which is exactly why the known actives are run through the filters as a
calibration set rather than assumed to pass. See ``calibration`` below.
"""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Any, Iterable

from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, QED, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

RDLogger.DisableLog("rdApp.*")

from gsdock.common import REPORT_DIR, WORK_DIR, Provenance

# Bounds. Deliberately permissive on logP/MW because the validated
# chemotypes for these receptors are lipophilic; the report records which
# rule each compound broke, so a strict gate can be applied later with
# full visibility rather than silently up front.
RULES: dict[str, Any] = {
    "mw_min": 180.0,
    "mw_max": 600.0,
    "clogp_max": 6.0,
    "hbd_max": 5,
    "hba_max": 10,
    "tpsa_max": 140.0,
    "rotb_max": 10,
    "heavy_min": 12,
    "heavy_max": 45,
    "qed_min": 0.25,
}

# Known actives, used to calibrate the filters rather than to screen.
# If a filter rejects these, the filter is wrong for this target class.
#
# Structures are RETRIEVED from PubChem, not written from memory. An early
# version of this file hard-coded a hand-written obeticholic acid SMILES
# that was missing the C24 carboxylic acid: it parsed cleanly, passed every
# filter, and was wrong (MW 334 against the true 420.6). The expected
# molecular weights below are the tripwire for exactly that failure, and
# stereochemistry matters here -- bile acids are stereochemically dense and
# a flat SMILES would dock as the wrong molecule.
PUBCHEM_PROPERTY = (
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
    "{name}/property/IsomericSMILES,MolecularWeight/JSON"
)

CALIBRATION_COMPOUNDS: list[dict[str, Any]] = [
    {"key": "obeticholic_acid", "pubchem": "obeticholic acid",
     "expected_mw": 420.6, "role": "FXR agonist (approved)"},
    {"key": "chenodeoxycholic_acid", "pubchem": "chenodeoxycholic acid",
     "expected_mw": 392.6, "role": "endogenous FXR agonist"},
    {"key": "tropifexor", "pubchem": "tropifexor",
     "expected_mw": 604.5, "role": "non-steroidal FXR agonist (clinical)"},
    {"key": "T0901317", "pubchem": "T0901317",
     "expected_mw": 481.3, "role": "LXR agonist tool compound"},
    {"key": "GW3965", "pubchem": "GW3965",
     "expected_mw": 582.0, "role": "LXR agonist tool compound"},
]

MW_TOLERANCE = 1.5  # g/mol; wider than rounding, far narrower than an error


def fetch_pubchem_smiles(name: str) -> tuple[str, float] | None:
    """Isomeric SMILES and molecular weight for a named compound."""
    from urllib.parse import quote

    from gsdock.common import http_json

    try:
        payload = http_json(PUBCHEM_PROPERTY.format(name=quote(name)), allow_404=True)
    except Exception:
        return None
    if not payload:
        return None
    props = payload.get("PropertyTable", {}).get("Properties", [])
    if not props:
        return None
    p = props[0]
    smiles = p.get("SMILES") or p.get("IsomericSMILES") or p.get("ConnectivitySMILES")
    if not smiles:
        return None
    try:
        mw = float(p.get("MolecularWeight"))
    except (TypeError, ValueError):
        mw = 0.0
    return smiles, mw


@dataclass
class LigandRecord:
    name: str
    smiles: str
    mw: float
    clogp: float
    hbd: int
    hba: int
    tpsa: float
    rotb: int
    heavy_atoms: int
    rings: int
    qed: float
    formal_charge: int
    violations: list[str]
    alerts: list[str]
    passed: bool


_CATALOG: FilterCatalog | None = None


def _catalog() -> FilterCatalog:
    """PAINS + Brenk + NIH substructure alerts."""
    global _CATALOG
    if _CATALOG is None:
        params = FilterCatalogParams()
        for cat in (
            FilterCatalogParams.FilterCatalogs.PAINS,
            FilterCatalogParams.FilterCatalogs.BRENK,
            FilterCatalogParams.FilterCatalogs.NIH,
        ):
            params.AddCatalog(cat)
        _CATALOG = FilterCatalog(params)
    return _CATALOG


def prepare_mol(smiles: str) -> Chem.Mol | None:
    """Parse, sanitise, strip salts, neutralise-ish, and keep the parent."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    # Largest fragment = the parent compound; discards counter-ions.
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if frags:
        mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    try:
        Chem.SanitizeMol(mol)
    except ValueError:
        return None
    return mol


def evaluate(name: str, smiles: str, rules: dict[str, Any] | None = None) -> LigandRecord | None:
    r = {**RULES, **(rules or {})}
    mol = prepare_mol(smiles)
    if mol is None:
        return None

    mw = Descriptors.MolWt(mol)
    clogp = Crippen.MolLogP(mol)
    hbd = rdMolDescriptors.CalcNumHBD(mol)
    hba = rdMolDescriptors.CalcNumHBA(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    rotb = rdMolDescriptors.CalcNumRotatableBonds(mol)
    heavy = mol.GetNumHeavyAtoms()
    rings = rdMolDescriptors.CalcNumRings(mol)
    qed = QED.qed(mol)
    charge = Chem.GetFormalCharge(mol)

    v: list[str] = []
    if not (r["mw_min"] <= mw <= r["mw_max"]):
        v.append(f"MW {mw:.1f} outside [{r['mw_min']}, {r['mw_max']}]")
    if clogp > r["clogp_max"]:
        v.append(f"cLogP {clogp:.2f} > {r['clogp_max']}")
    if hbd > r["hbd_max"]:
        v.append(f"HBD {hbd} > {r['hbd_max']}")
    if hba > r["hba_max"]:
        v.append(f"HBA {hba} > {r['hba_max']}")
    if tpsa > r["tpsa_max"]:
        v.append(f"TPSA {tpsa:.1f} > {r['tpsa_max']}")
    if rotb > r["rotb_max"]:
        v.append(f"RotB {rotb} > {r['rotb_max']}")
    if not (r["heavy_min"] <= heavy <= r["heavy_max"]):
        v.append(f"heavy atoms {heavy} outside [{r['heavy_min']}, {r['heavy_max']}]")
    if qed < r["qed_min"]:
        v.append(f"QED {qed:.3f} < {r['qed_min']}")

    alerts = [m.GetDescription() for m in _catalog().GetMatches(mol)]

    return LigandRecord(
        name=name,
        smiles=Chem.MolToSmiles(mol),
        mw=round(mw, 2),
        clogp=round(clogp, 3),
        hbd=hbd,
        hba=hba,
        tpsa=round(tpsa, 2),
        rotb=rotb,
        heavy_atoms=heavy,
        rings=rings,
        qed=round(qed, 4),
        formal_charge=charge,
        violations=v,
        alerts=alerts,
        passed=not v and not alerts,
    )


def read_library(path: Path) -> list[tuple[str, str]]:
    """Read SMILES from .smi (smiles<ws>name) or .csv (smiles,name columns)."""
    out: list[tuple[str, str]] = []
    if path.suffix.lower() == ".csv":
        with path.open(newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh)
            smi_col = next(
                (c for c in reader.fieldnames or [] if c.lower() in ("smiles", "smi")), None
            )
            name_col = next(
                (c for c in reader.fieldnames or [] if c.lower() in ("name", "id", "title")), None
            )
            if smi_col is None:
                raise ValueError(f"{path}: no SMILES column found")
            for i, row in enumerate(reader):
                out.append((row.get(name_col) or f"cmpd_{i + 1}", row[smi_col]))
    else:
        for i, line in enumerate(path.read_text(encoding="utf-8").splitlines()):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            out.append((parts[1] if len(parts) > 1 else f"cmpd_{i + 1}", parts[0]))
    return out


def calibration(
    rules: dict[str, Any] | None = None,
) -> tuple[list[LigandRecord], list[str]]:
    """Run known actives through the filters; verify they are the right molecules.

    Returns (records, problems). A problem means the calibration itself is
    untrustworthy -- a wrong or unfetchable structure -- which must be
    resolved before any conclusion is drawn from a hit list.
    """
    recs: list[LigandRecord] = []
    problems: list[str] = []

    for spec in CALIBRATION_COMPOUNDS:
        fetched = fetch_pubchem_smiles(spec["pubchem"])
        if fetched is None:
            problems.append(
                f"{spec['key']}: could not retrieve structure from PubChem "
                f"(offline, or the name does not resolve) -- calibration incomplete"
            )
            continue
        smiles, pubchem_mw = fetched
        rec = evaluate(spec["key"], smiles, rules)
        if rec is None:
            problems.append(f"{spec['key']}: RDKit could not parse the PubChem SMILES")
            continue

        expected = spec["expected_mw"]
        if abs(rec.mw - expected) > MW_TOLERANCE:
            problems.append(
                f"{spec['key']}: MW {rec.mw} differs from the expected {expected} "
                f"(PubChem reports {pubchem_mw}) -- wrong compound resolved; "
                f"pin the CID instead of the name"
            )
        if "@" not in smiles and spec["key"].endswith("_acid"):
            problems.append(
                f"{spec['key']}: retrieved SMILES carries no stereochemistry; "
                f"a flat bile acid would dock as the wrong molecule"
            )
        recs.append(rec)

    return recs, problems


def write_sdf(records: Iterable[LigandRecord], out_path: Path) -> Path:
    """3D-embedded SDF ready for receptor/ligand prep (Meeko -> PDBQT)."""
    from rdkit.Chem import AllChem

    writer = Chem.SDWriter(str(out_path))
    for rec in records:
        mol = prepare_mol(rec.smiles)
        if mol is None:
            continue
        mol = Chem.AddHs(mol)
        # ETKDGv3 + MMFF: adequate starting geometry; Vina re-optimises
        # torsions anyway, so effort here buys little.
        params = AllChem.ETKDGv3()
        params.randomSeed = 0xF00D
        if AllChem.EmbedMolecule(mol, params) != 0:
            continue
        try:
            AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
        except Exception:
            pass
        mol.SetProp("_Name", rec.name)
        mol.SetProp("QED", f"{rec.qed}")
        mol.SetProp("cLogP", f"{rec.clogp}")
        writer.write(mol)
    writer.close()
    return out_path


def main() -> int:
    ap = argparse.ArgumentParser(description="Filter and prepare a ligand library.")
    ap.add_argument("library", nargs="?", help=".smi or .csv of candidate compounds")
    ap.add_argument("--out", default=str(WORK_DIR / "ligands"))
    ap.add_argument("--keep-alerts", action="store_true", help="keep PAINS/Brenk hits")
    ap.add_argument("--calibrate-only", action="store_true")
    ap.add_argument(
        "--emit-smi",
        default=None,
        help="write the calibration actives (structures fetched from PubChem, "
             "never written from memory) as a .smi library. Docking those "
             "compounds is the positive control for a screen, so the set has "
             "to be reproducible as a library file and not retyped.",
    )
    args = ap.parse_args()

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    prov = Provenance(stage="ligands", parameters={"rules": RULES, "library": args.library})

    print("[ligands] calibration against known actives (structures from PubChem):")
    cal, cal_problems = calibration()
    for p in cal_problems:
        print(f"  !! {p}")
        prov.fail(p)
    for rec in cal:
        status = "PASS" if rec.passed else "FLAGGED"
        detail = "; ".join(rec.violations + [f"alert:{a}" for a in rec.alerts])
        print(f"  {rec.name:26s} MW={rec.mw:6.1f} cLogP={rec.clogp:6.2f} "
              f"QED={rec.qed:.3f}  {status}{'  (' + detail + ')' if detail else ''}")
    n_flagged = sum(1 for r in cal if not r.passed)
    if n_flagged:
        prov.note(
            f"{n_flagged}/{len(cal)} known actives were flagged by the current "
            f"rules -- loosen the rules or accept that this chemotype breaks them"
        )
        print(f"  -> {n_flagged} known active(s) flagged: the rules are stricter than "
              f"this target class. Record this before trusting any hit list.")

    (out_dir / "calibration.json").write_text(
        json.dumps([asdict(r) for r in cal], indent=2), encoding="utf-8"
    )
    prov.add_output(out_dir / "calibration.json")

    if args.emit_smi:
        smi_path = Path(args.emit_smi)
        smi_path.parent.mkdir(parents=True, exist_ok=True)
        with smi_path.open("w", encoding="utf-8") as fh:
            for rec in cal:
                fh.write(f"{rec.smiles}\t{rec.name.replace(' ', '_')}\n")
        prov.add_output(smi_path)
        prov.note(f"emitted {len(cal)} calibration actives as a library: {smi_path}")
        print(f"[ligands] calibration library -> {smi_path} ({len(cal)} compounds)")

    if args.calibrate_only or not args.library:
        print(f"[ligands] provenance {prov.write()}")
        return 0

    pairs = read_library(Path(args.library))
    records: list[LigandRecord] = []
    unparsed = 0
    for name, smi in pairs:
        rec = evaluate(name, smi)
        if rec is None:
            unparsed += 1
            continue
        records.append(rec)

    kept = [r for r in records if not r.violations and (args.keep_alerts or not r.alerts)]

    csv_path = out_dir / "filtered.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(asdict(records[0]).keys()) if records else ["name"])
        w.writeheader()
        for r in records:
            row = asdict(r)
            row["violations"] = "; ".join(r.violations)
            row["alerts"] = "; ".join(r.alerts)
            w.writerow(row)
    prov.add_output(csv_path)

    sdf_path = write_sdf(kept, out_dir / "docking_input.sdf")
    prov.add_output(sdf_path)

    print(
        f"[ligands] {len(records)} parsed ({unparsed} unparsable), "
        f"{len(kept)} passed -> {sdf_path}"
    )
    print(f"[ligands] provenance {prov.write()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

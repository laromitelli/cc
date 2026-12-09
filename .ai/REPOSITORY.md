# Repository map

The only per-file inventory. [ARCHITECTURE.md](ARCHITECTURE.md) holds the
rules; this file holds the layout.

```
AGENTS.md              thin bootstrap -> .ai/AGENTS.md
CLAUDE.md              pointer to AGENTS.md (Claude Code entry file)
.aiignore              what must stay out of assistant context
.gitignore             data/ is derived and ignored; reports/ is kept
README.md              human entry point for the project
requirements.txt       pip path (no docking tools; Windows-friendly)
environment.yml        full conda environment, incl. vina/meeko/fpocket
config/targets.yaml    THE hand-written source of truth
src/gsdock/            the pipeline
docs/                  roadmap and prediction guidance
reports/               what was verified, and the audit trail
data/                  derived; gitignored; reproducible by re-running
```

## `config/targets.yaml`

The single hand-written declarative file, and the only place a target is
defined. Per target: UniProt accession, gene, intended direction of
modulation, structure strategy, domain boundaries with `ordered` and
`druggable` flags, candidate sites, `forbidden_regions`, and partners.

Corrections carry an inline dated comment explaining what was wrong and
why — keep that practice; it is how the next reader learns the trap.

## `src/gsdock/`

| File | Responsibility |
|---|---|
| `common.py` | Paths, cached HTTP (`http_json`, `http_text`), `FetchError`, `Provenance`, config loading, and the report-path pair `rel` / `resolve_report_path`. **Imports no other gsdock module.** |
| `audit.py` | Milestone 2. Discovers structures by UniProt accession via the RCSB search API, pulls entry/entity/instance metadata, filters crystallisation additives (`ADDITIVES`), scores and ranks entities, reconciles declared domain boundaries against the UniProt feature table, checks AlphaFold DB. Writes `reports/AUDIT.md` and `reports/audit.json`. |
| `fetch.py` | Milestone 3a. Downloads structures and FASTA, extracts a chain limited to a domain span, strips waters/additives, resolves altlocs, renumbers into UniProt coordinates, and **verifies the mapping by sequence identity**. Writes cleaned `.cif`, separate ligand `.pdb`, and `reports/extraction.json`. |
| `colabfold_input.py` | Milestone 3b. Builds prediction jobs (monomer, heterodimer, homodimer) and **refuses** forbidden, disordered or oversize ones, recording each refusal. Emits ColabFold CSV, AlphaFold Server JSON, per-job FASTA and `run_colabfold.sh`. |
| `confidence.py` | Milestone 3c. Parses pLDDT (B-factor column), PAE and ipTM/pTM; finds usable segments; clusters the PAE matrix into rigid blocks; issues a verdict. Writes `reports/confidence.json`. |
| `pockets.py` | Milestone 4a. Defines docking boxes from a co-crystal ligand (preferred), fpocket, or named residues; enforces forbidden-region and confidence guards; writes Vina configs and `reports/boxes.json`. |
| `ligands.py` | Milestone 4b. RDKit filtering with named rules, PAINS/Brenk/NIH alerts, and a **calibration set fetched from PubChem** with molecular-weight verification. Writes `filtered.csv` and a 3D `docking_input.sdf`; `--emit-smi` writes the fetched calibration actives back out as a `.smi` library, so docking the known actives is reproducible without retyping a SMILES. |
| `docking.py` | Milestone 4c. Meeko receptor/ligand prep to PDBQT, Vina through its Python bindings, the **native-ligand redock gate** (in-place, symmetry-corrected RMSD ≤ 2.0 Å) and library screening that is **refused** for any receptor whose gate did not pass. Ligand bond orders are taken from the RCSB chemical-component definition fetched at runtime. Writes `reports/redock.json` and `reports/docking.json`. |

**Resolved (was TO CONFIRM):** redocking lives in `docking.py`, not in
`pockets.py`. `pockets.py` defines boxes and must stay runnable without
Vina or Meeko installed; the gate needs both. `docking.py` reads
`boxes.json` and refuses any box it cannot license.

**Not yet written:** ProLIF interaction-fingerprint rescoring, and the
decoy-discrimination arm of the 4c gate. Both are listed under milestone
4c in [../docs/ROADMAP.md](../docs/ROADMAP.md).

## `reports/`

Committed, because it is the record of what was verified.

| Path | Holds |
|---|---|
| `AUDIT.md` | human-readable structural audit |
| `audit.json` | machine record: entities, ligands, spans, AFDB status |
| `extraction.json` | per-receptor residue counts, identity, gaps, warnings |
| `boxes.json` | docking boxes with centre, size, lining residues, rationale |
| `confidence.json` | per-model confidence verdicts |
| `redock.json` | per-receptor redock gate: top-pose RMSD, closest pose and its rank, score, pass/fail, warnings |
| `docking.json` | per ligand/box: score, pose file, warnings. Only for receptors that passed the gate |
| `provenance/` | one JSON per stage run. **Never edit. Append-only.** |

## `data/` — derived, gitignored

`cache/` hashed HTTP responses · `raw/` untouched downloads · `work/`
cleaned structures, FASTA, prediction inputs, Vina configs.

All reproducible by re-running the pipeline. Deleting `data/` is safe;
deleting `reports/` destroys the audit trail.

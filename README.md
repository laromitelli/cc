# gsdock — druggable targets in gallstone formation

An open-source, reproducible workflow for structural assessment and
small-molecule screening against three targets implicated in cholesterol
gallstone disease: **FXR** (NR1H4), **LXRα/β** (NR1H3 / NR1H2) and
**MUC5AC**, with **RXRα** as the obligate heterodimer partner.

Built for a CPU-only Windows workstation: structure prediction runs in the
cloud (ColabFold / AlphaFold Server), everything else runs locally.

## The governing principle

**Nothing identifying is asserted from memory.** UniProt accessions are
declared once in `config/targets.yaml`; every PDB identifier, every domain
boundary and every reference compound structure is *discovered at runtime*
from UniProt, RCSB and PubChem, then verified. Each stage writes a
provenance record, and each stage has a gate that can fail.

This is not pedantry. During construction the gates caught, in order:

1. three of five receptors **silently misnumbered** (author numbering is
   not UniProt numbering) — would have put every docking box on the wrong
   residues while producing perfectly plausible poses;
2. a hand-written obeticholic acid SMILES **missing its carboxylic acid**
   (MW 334 vs 420.6) that parsed cleanly and passed every filter;
3. a de-duplication bug that **silently dropped the MUC5AC CK homodimer**
   job — the single most important prediction in the plan;
4. the assumption that **MUC5AC is structurally uncharacterised**, which
   is no longer true (see below);
5. a scoring bug that floated 15-residue **peptide substrates** in
   glycosyltransferase structures to the top of the MUC5AC ranking.

Any of those would have produced confident, wrong results.

## Quick start

```powershell
conda env create -f environment.yml
conda activate gsdock

python -m gsdock.audit                 # discover + verify targets
python -m gsdock.fetch                 # download, clean, renumber, verify
python -m gsdock.colabfold_input       # build prediction jobs
python -m gsdock.pockets               # docking boxes from co-crystal ligands
python -m gsdock.ligands --calibrate-only
python -m gsdock.docking               # redock the native ligands: the gate
python -m gsdock.docking data/work/ligands/docking_input.sdf   # then screen
```

Reports land in `reports/`, derived structures in `data/work/`.

`gsdock.docking` exits non-zero if any receptor fails to reproduce its own
co-crystal pose within 2.0 A, and refuses to screen against a receptor
that did. On macOS, see the Milestone 1 notes in `docs/ROADMAP.md`: Vina's
Python bindings need a patched build.

## Layout

```
config/targets.yaml        the one hand-written file: accessions, domains, sites
src/gsdock/
  common.py                cached HTTP, provenance, paths
  audit.py                 UniProt + RCSB + AlphaFold DB discovery and ranking
  fetch.py                 download, clean, renumber, sequence-identity gate
  colabfold_input.py       prediction jobs; refuses what should not be folded
  confidence.py            pLDDT / PAE / ipTM parsing, rigid-block detection
  pockets.py               docking boxes + forbidden-region and confidence guards
  ligands.py               RDKit filtering, PubChem-sourced calibration set
  docking.py               redock gate (in-place symmetry-corrected RMSD), Vina screening
docs/ROADMAP.md            milestones and validation gates  <- start here
docs/COLABFOLD.md          prediction settings and confidence interpretation
reports/                   AUDIT.md, audit.json, extraction.json, boxes.json,
                           redock.json, docking.json, provenance/
```

## What the audit established

| Target | UniProt | Length | Best representative |
|---|---|---|---|
| FXR (NR1H4) | Q96RI1 | 486 | `6A5Y` LBD, holo |
| LXRα (NR1H3) | Q13133 | 447 | `5HJS` LBD 1.72 Å, holo |
| LXRβ (NR1H2) | P55055 | 460 | `5I4V` LBD, holo; `4NQA` = RXRα–LXRβ on DNA |
| RXRα | P19793 | 462 | `6LB4` LBD 1.50 Å, holo |
| MUC5AC | P98088 | 5654 | `9GVJ` cryo-EM 2.91 Å, residues 28–1483 |

**MUC5AC is better characterised than commonly assumed.** A 2024–2025
cryo-EM series covers the N-terminal assembly region — `9GVJ`/`9GVQ`
(28–1483), `8QTB`/`8QTV` (D′D3CysD1), `8R1U`/`8R1Z`/`8QSP` (D3 assembly,
some with disease-associated SNPs) — plus `8OV0`, an isolated CysD domain
at 1.70 Å. Only the **C-terminal cystine-knot dimerisation module** is
unsolved, and that is the one thing this pipeline predicts.

## Two scientific positions worth arguing with

**1. MUC5AC has no orthosteric pocket.** The PTS region is intrinsically
disordered and densely O-glycosylated — in vivo a glycan brush, in a model
a naked backbone. Any pocket found there is a deglycosylation artifact, so
`config/targets.yaml` marks residues 1487–4849 `forbidden_regions` and
`pockets.py` *refuses* to place a box touching them. The real handles are
the D3 multimerisation and CK dimerisation interfaces: this is
protein–protein interface work, not orthosteric inhibition.

**2. For gallstones, an LXR agonist is probably the wrong direction.**
LXR agonism upregulates hepatic ABCG5/ABCG8 and increases biliary
cholesterol secretion — classically **pro-lithogenic**. The manifest
therefore records `direction: antagonist` for both LXRs, and the
interpretation gate requires every hit to declare its intended direction.
If the hypothesis is intestine-restricted agonism instead, that is a
different criterion and needs a selectivity readout, not just affinity.

## Limitations

Docking ranks poses, not affinities. Agonist and antagonist bind the same
pocket, so docking alone cannot distinguish them. Predicted interfaces are
hypotheses about a protein core that is glycosylated in reality. Nothing
here substitutes for an assay; the output is a prioritised list to test.

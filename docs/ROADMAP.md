# Execution roadmap

Five milestones. Each has a **validation gate** that must pass before the
next begins. A gate is a command with a checkable output, not a judgement
call. Results carrying a failed gate are not results.

---

## Milestone 1 — Environment

```powershell
conda env create -f environment.yml
conda activate gsdock
conda env export > environment.lock.yml
```

**Gate**
```powershell
python -c "import gemmi, rdkit, numpy, yaml, requests; print('ok')"
```
- `environment.lock.yml` exists and is committed alongside any results.
- Docking tools are optional at this stage; the audit and prep stages do
  not need them.

**On macOS (Apple Silicon), without conda.** Milestones 2–4c all run from
a plain venv:

```bash
brew install python@3.11 boost swig
python3.11 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/pip install meeko scipy
```

`pip install vina` **fails** on this platform: its `setup.py` looks for
Boost only in a conda prefix, `/usr/local` and `/usr`, and then forces
`-std=c++11`, which modern Boost headers do not compile under. Both are
worked around from outside the package — point its conda check at the
Homebrew prefix, and build the sdist with C++17:

```bash
pip download vina --no-binary :all: --no-deps -d /tmp/vina && tar xzf /tmp/vina/vina-*.tar.gz -C /tmp/vina
sed -i '' 's/-std=c++11/-std=c++17/g' /tmp/vina/vina-*/setup.py
CONDA_DEFAULT_ENV=brew CONDA_PREFIX=/opt/homebrew .venv/bin/pip install --no-build-isolation /tmp/vina/vina-*
```

Nothing in `src/` depends on the patch: it changes only how the
dependency is compiled. `fpocket` is still absent, and still optional —
every box in use comes from a co-crystal ligand.

---

## Milestone 2 — Target verification  ✅ *run, passing*

```powershell
python -m gsdock.audit --max-entities 45
```

Discovers structures by UniProt accession; no PDB code is ever typed by
hand. Writes `reports/AUDIT.md`, `reports/audit.json`, and a provenance
record.

**Gate**
- Every target resolves to a UniProt record with the expected length.
- Every druggable domain either has a representative structure or an
  explicit warning saying prediction is required.
- `domain_reconciliation` shows no "manifest end exceeds UniProt length".

**Outcome of the run on 2026-12-09** — and the corrections it forced:

| Target | UniProt | Length | Entities | Top representatives |
|---|---|---|---|---|
| FXR | Q96RI1 | 486 | 45 | `6A5Y`, `3OKI`, `3BEJ` |
| LXRα | Q13133 | 447 | 7 | `5HJS` (1.72 Å), `3IPU`, `3IPQ` |
| LXRβ | P55055 | **460** | 25 | `5I4V`, `3L0E`, `4NQA` (RXRα–LXRβ on DNA) |
| RXRα | P19793 | 462 | 45 | `6LB4` (1.50 Å), `9QX6` |
| MUC5AC | P98088 | 5654 | 14 | `9GVJ` (2.91 Å, res 28–1483) |

Three assumptions were wrong and were corrected by this run:

1. **MUC5AC is not structurally uncharacterised.** There is a recent
   cryo-EM series covering the N-terminal assembly region: `9GVJ`/`9GVQ`
   (28–1483), `8QTB`/`8QTV` (D′D3CysD1, 799–1486), `8R1U`/`8R1Z`/`8QSP`
   (D3 assembly, 901–1367), several carrying disease-associated SNP
   variants (Arg996Gln, Arg1201Trp). There is also `8OV0` at 1.70 Å — an
   isolated CysD domain (3518–3626). Only the **C-terminal CK module is
   unsolved**, so that is the only part needing prediction.
2. **LXRβ is 460 aa, not 461.** The manifest was off by one.
3. **The MUC5AC CysD domains are interleaved with the PTS repeats**
   (UniProt annotates 1383–4731 as "9 × Cys-rich subdomain repeats"), not
   a separate downstream cluster. The manifest now reflects this.

---

## Milestone 3 — Structure preparation and generation

### 3a. Fetch and clean  ✅ *run, passing*

```powershell
python -m gsdock.fetch
```

**Gate — the sequence-identity check.** Each extracted receptor is
re-read and every residue compared against UniProt at its assigned
position. Below 95% identity the file is marked `UNVERIFIED` and must not
be docked.

This gate is not ceremonial. On the first run it caught **three of five**
receptors silently misnumbered — FXR `6A5Y`, LXRα `5HJS`, LXRβ `5I4V` all
landed at ~5% identity because author numbering is not UniProt numbering.
Renumbering is now derived by anchoring the observed sequence onto UniProt
rather than assumed. Current state:

| Target | Receptor | Residues | Identity | Offset | Native ligand |
|---|---|---|---|---|---|
| FXR | `6A5Y` chain A | 228/241 (95%) | 99.1% | +14 | `9R0` |
| LXRα | `5HJS` chain A | 225/242 (93%) | 100.0% | +164 | `668` |
| LXRβ | `5I4V` chain A | 244/245 (100%) | 98.4% | −1 | `67S` |
| RXRα | `6LB4` chain A | 216/234 (92%) | 100.0% | 0 | `E8L` |
| MUC5AC | `9GVJ` chain A | 690/1460 (47%) | 100.0% | 0 | — |

Sub-100% identity at FXR and LXRβ is genuine construct point mutation, not
a mapping error — worth knowing before interpreting a pose near one.

**Known issue to resolve:** `9GVJ` chain A covers only 47% of the
N-terminal domain because the deposit is a multi-chain assembly; the
remainder lives in chains B–D. For interface work on MUC5AC, use the
biological assembly rather than a single chain.

### 3b. Prediction inputs  ✅ *run, passing*

```powershell
python -m gsdock.colabfold_input
```

13 jobs generated, 8 refused with reasons. See `docs/COLABFOLD.md`.

The job that matters most: **`MUC5AC_D4_B_C_CK_dimer_homodimer`** (2 × 769
aa) — the cystine-knot dimerisation interface, the assembly-inhibitor
target, with no experimental structure.

**Gate**
- `prediction_manifest.json` lists every refusal with a reason.
- No job spans a `forbidden_regions` entry.
- No job exceeds `MAX_JOB_LENGTH` without an explicit override.

### 3c. Confidence assessment  ✅ *validated against AFDB data*

```powershell
python -m gsdock.confidence path\to\colabfold_results
```

**Gate**
- Monomers: `POCKET-GRADE` or `BACKBONE-GRADE` to proceed. `LOW
  CONFIDENCE` stops there.
- Multimers: ipTM ≥ 0.8 to use an interface; 0.6–0.8 needs seed-agreement
  evidence; < 0.6 is rejected.
- Any model with > 1 rigid PAE block may only be docked *within* a block.

---

## Milestone 4 — Pocket definition and screening

### 4a. Docking boxes  ✅ *run, passing*

```powershell
python -m gsdock.pockets                 # co-crystal boxes
python -m gsdock.pockets --fpocket       # add fpocket (needs WSL on Windows)
```

| Target | Box | Source | Volume |
|---|---|---|---|
| FXR | `6A5Y_A_LBD_9R0` | co-crystal | 7 977 Å³ |
| LXRα | `5HJS_A_LBD_668` | co-crystal | 6 421 Å³ |
| LXRβ | `5I4V_A_LBD_67S` | co-crystal | 8 121 Å³ |
| RXRα | `6LB4_A_LBD_E8L` | co-crystal | 6 109 Å³ |

**Gate — redocking the native ligand.** For each holo receptor, re-dock
the co-crystal ligand and measure RMSD to the crystal pose. **RMSD ≤ 2.0 Å
is the entry condition for screening against that receptor.** If the setup
cannot reproduce a known answer, nothing it produces about unknown
compounds means anything. Implemented in `gsdock.docking`; run and passing
for all four boxes — see 4c below for the numbers and their caveats.

MUC5AC has no co-crystal ligand and therefore no box yet; its sites are
interfaces and need `from_residues` once the CK dimer model passes 3c.

### 4b. Ligand filtering  ✅ *run, passing*

```powershell
python -m gsdock.ligands --calibrate-only        # check the filters first
python -m gsdock.ligands library.smi            # then filter
```

**Gate — calibrate before screening.** Known actives are pulled from
PubChem (never written from memory) and pushed through the filters. The
result on this target class:

| Compound | MW | cLogP | QED | Verdict |
|---|---|---|---|---|
| obeticholic acid | 420.6 | 5.11 | 0.577 | PASS |
| chenodeoxycholic acid | 392.6 | 4.48 | 0.659 | PASS |
| **tropifexor** | 603.6 | 7.28 | 0.210 | **FLAGGED** |
| T0901317 | 481.3 | 4.76 | 0.627 | PASS |
| **GW3965** | 582.1 | 8.09 | 0.162 | **FLAGGED** |

Two validated compounds — one clinical-stage FXR agonist, one standard LXR
tool compound — **fail conventional drug-likeness filters**. Applying a
default Ro5/QED gate to this project would discard the very chemotypes
known to work. Record which rule each hit breaks; do not gate silently.

(This gate also caught a real error during development: a hand-written
obeticholic acid SMILES missing its C24 carboxylic acid, MW 334 vs the
true 420.6. It parsed cleanly and passed every filter. Structures are now
fetched and MW-verified.)

### 4c. Docking  ✅ *redock gate run, passing · screening path run*

```powershell
python -m gsdock.docking                                   # redock gate only
python -m gsdock.docking data\work\ligands\docking_input.sdf   # gate, then screen
```

Receptor/ligand prep via Meeko to PDBQT, then Vina through its Python
bindings. Ligand bond orders come from the RCSB chemical-component
definition fetched at runtime, never from the coordinate block and never
from memory: a ligand parsed from coordinates alone gets aromaticity,
charges and therefore atom typing and the torsion tree wrong.

**Gate — native-ligand redock, RMSD ≤ 2.0 Å.** Measured **in place**
(`CalcRMS`, no superposition) and **symmetry-corrected**, hydrogens
excluded. Superposing first — which `GetBestRMS` would do — flatters a
pose sitting in the wrong subpocket, and the question a redock asks is
"did it land where the crystal says".

**Outcome of the run on 2026-12-09** (`reports/redock.json`;
exhaustiveness 32, seed 42, 10 poses):

| Target | Box | Native | Top-pose RMSD | Closest pose | Vina score |
|---|---|---|---|---|---|
| FXR | `6A5Y_A_LBD_9R0` | `9R0` | **0.29 Å** | 0.29 Å (rank 1) | −13.05 |
| LXRα | `5HJS_A_LBD_668` | `668` | **1.71 Å** | 0.55 Å (rank 2) | −11.96 |
| LXRβ | `5I4V_A_LBD_67S` | `67S` | **1.95 Å** | 0.35 Å (rank 2) | −11.18 |
| RXRα | `6LB4_A_LBD_E8L` | `E8L` | **1.13 Å** | 1.13 Å (rank 1) | −9.01 |

4/4 pass, and the result is stable: seeds 7 and 1234 reproduce it (FXR
0.29, LXRα 0.53–1.71, LXRβ 1.95, RXRα 1.13–1.16 Å).

**But read the fourth column before trusting a ranking.** On both LXR
isoforms a near-native pose (0.55 Å, 0.35 Å) *was* sampled and was *not*
scored best; LXRβ passes at 1.95 Å, 0.05 Å inside the threshold. Sampling
finds the crystal mode, the scoring function does not prefer it. Expect
the same weakness when ranking unknown compounds against the LXRs, which
are the isoforms where direction of modulation matters most. Each such
case is recorded as a warning on the result rather than smoothed away.

**Screening path, same run.** The three calibration actives that survive
the 4b filters, docked against all four boxes
(`reports/docking.json`): T0901317 scores best on LXRα (−10.45) and FXR
(−9.94); chenodeoxycholic acid −9.54 on FXR; all three score worst on
RXRα (−5.8 to −8.7), which is the expected negative control, since none
of them is a rexinoid. **Tropifexor and GW3965 never reach the docking
stage at all** — the 4b filters flag them, exactly as that milestone
records. A screen run this way cannot find the chemotypes that work.

**Still outstanding for this milestone**
- **ProLIF interaction-fingerprint rescoring is not implemented.** For
  nuclear receptors the diagnostic question is whether a pose makes the
  H12-stabilising contacts that separate an agonist from an antagonist,
  and the Vina score does not answer it.
- **Decoy discrimination has not been run.** Actives should rank above
  property-matched decoys (DUD-E style); until that is measured, every
  ranking here is qualitative. The redock gate says the setup can
  reproduce a known pose, which is weaker than saying it can rank.

---

## Milestone 5 — Interpretation

The scorecard, carrying the pharmacology rather than ignoring it:

| Target | Desired direction | Evidence | Why |
|---|---|---|---|
| FXR | **agonist** | **strong** | `Fxr−/−` mice are gallstone-susceptible; GW4064 reduced stones in C57L mice by restoring cholesterol solubility (Moschetta *et al.*, *Nat Med* 2004). The primary axis. |
| LXRα/β | **antagonist — but treat as an ANTI-TARGET** | agonist harm strong; antagonist benefit weak | LXR agonism raises ABCG5/G8 and biliary cholesterol and is pro-lithogenic, so an LXR agonist hit is a *negative* result. But no selective LXR antagonist has been tested in a gallstone model, so "antagonism helps" is a hypothesis, not a result. Full evidence and sources: [`.ai/DOMAIN.md`](../.ai/DOMAIN.md). |
| MUC5AC | **assembly inhibition** | mechanistic | no orthosteric pocket exists; the target is the D3 multimerisation and CK dimerisation interfaces, i.e. gel nucleation |

**Intestine-restricted LXR agonism was considered and dropped** — no study
tests it for gallstone susceptibility, so there is no basis for a
selectivity criterion. Do not reintroduce it without evidence.

**Gate**
- Every reported hit carries: receptor file + its identity check, box
  provenance, redock RMSD for that receptor, the filter rules it broke,
  and the intended direction of modulation.
- Any MUC5AC hit additionally states which interface and the ipTM of the
  model it was docked against.

---

## Honest limitations

- **Docking ranks poses, not affinities.** Vina scores correlate weakly
  with potency. Treat output as a prioritised list for assay, nothing more.
- **Agonist vs antagonist is not decided by docking.** Both bind the same
  pocket. Distinguishing them needs the H12/coactivator readout, and
  ultimately a cell assay.
- **MUC5AC in vivo is a glycan brush.** Every model here is of naked
  polypeptide. Interface predictions are hypotheses about the protein
  core, and the glycans may occlude them entirely.
- **An LXR binder may be the wrong answer even when it is a good binder**
  — see the direction column above.

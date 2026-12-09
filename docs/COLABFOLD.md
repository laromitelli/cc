# Structure prediction: settings and how to read the confidence output

Hardware context for this project: **no local CUDA GPU**. Folding runs in
the cloud; everything else runs locally. Two viable routes:

| Route | Best for | Cost | Reproducibility |
|---|---|---|---|
| **ColabFold notebook** (`colabfold_batch` on a Colab GPU) | everything here; full control of settings | free tier works for <500 aa, Pro helps for multimers | good — settings are explicit and recorded by `run_colabfold.sh` |
| **AlphaFold Server** (alphafoldserver.com) | quick AF3-class multimer checks | free, quota-limited | weaker — settings are not user-controllable |

Generate inputs for both with:

```powershell
python -m gsdock.colabfold_input
```

This writes `data/work/prediction/`: a `colabfold_jobs.csv`, an
`alphafold_server_jobs.json`, per-job FASTA files, a `run_colabfold.sh`
carrying the exact flags, and a `prediction_manifest.json` that records
**what was refused and why**.

## Recommended settings, and the reasoning

| Setting | Value | Why |
|---|---|---|
| `--msa-mode` | `mmseqs2_uniref_env` | UniRef + environmental sequences. The MSA is the single biggest determinant of quality; a shallow MSA is the usual cause of a bad model. |
| `--num-recycle` | 3 monomer / 12 multimer | Recycling lets the model refine its own output. Monomeric LBDs converge by ~3; interfaces genuinely improve up to ~12. |
| `--recycle-early-stop-tolerance` | 0.5 | Stops early when converged, so 12 costs little when 4 suffices. |
| `--num-models` | 5 | All five parameter sets. Agreement between models is independent evidence; a single model tells you nothing about variance. |
| `--num-seeds` | 1 monomer / 3 multimer | For interfaces, different seeds can give different docking topologies. If the interface changes with the seed, it is not determined. |
| `--templates` | **off** | Deliberate. For FXR/LXR LBDs, a template would pull in a near-identical holo crystal structure and the model would echo it — telling you nothing the PDB did not already. Turn on only for genuinely novel folds, and record that you did. |
| `--amber --num-relax 1` | on, top model only | Fixes clashes and bond geometry for docking prep. Relaxation does **not** improve a wrong fold; it only makes it look tidier. |
| `--rank` | `auto` | pLDDT for monomers, `0.8*ipTM + 0.2*pTM` for multimers. |

## Reading the confidence output

Run the parser on the results directory:

```powershell
python -m gsdock.confidence path\to\colabfold_results
```

### pLDDT — per-residue, local confidence (0–100)

| Range | Meaning | Use |
|---|---|---|
| > 90 | very high | side chains usable — pocket-grade |
| 70–90 | confident | backbone usable, repack side chains before docking |
| 50–70 | low | secondary-structure guess only |
| < 50 | very low | **a prediction of disorder**, not a failure |

The last row is the one people get wrong. A low-pLDDT tail is the model
correctly telling you the region is intrinsically disordered. Do not try to
rescue it with more recycles; trim it.

**pLDDT does not say two confident regions are correctly positioned
relative to each other.** That is PAE's job.

### PAE — pairwise, Å

Expected positional error of residue *x* when the model is superposed on
residue *y*. What to look for:

- **Low-PAE blocks on the diagonal** = rigid units (domains).
- **A bright off-diagonal block between two low-PAE domains** = those
  domains are confidently folded but their *relative orientation is
  undetermined*. A docking box spanning both is meaningless.

`gsdock.confidence` clusters the matrix into rigid blocks and warns when a
model contains more than one, so this is caught mechanically rather than by
eyeballing the plot.

Worked example from this project — the full-length AlphaFold DB model of
FXR (Q96RI1) scores mean pLDDT 68.8 with 33% of residues below 50 and
**six** rigid blocks. The usable segments come out as 135–204 (the DBD) and
257–485 (the LBD), with the hinge between them correctly excluded. The
verdict is `LOW CONFIDENCE — not a docking substrate`, and that is right:
you dock the LBD, never the full-length model.

### pTM and ipTM — global and interface

| ipTM | Reading |
|---|---|
| > 0.8 | interface likely correct |
| 0.6–0.8 | plausible; needs independent support (seed agreement, conservation, mutagenesis) |
| < 0.6 | do not interpret |

For the MUC5AC CK homodimer — the one prediction in this project with no
experimental counterpart — ipTM is the gate that decides whether the
interface may be used as a target at all.

## What this project refuses to predict, and why

`gsdock.colabfold_input` refuses jobs rather than letting them through:

- **MUC5AC PTS/CysD region (1487–4849)** — intrinsically disordered and
  densely O-glycosylated. AlphaFold models naked backbone; every surface
  there is a deglycosylation artifact. Marked `forbidden_regions`, and
  `gsdock.pockets` refuses any box touching it.
- **Full-length MUC5AC (5654 aa)** — will not fold usefully at any cost.
- **NTD/AF-1 and hinge of all three receptors** — annotated disordered;
  prediction yields low-pLDDT coil.
- **Anything over 1400 aa** in one job, without an explicit override.

Each refusal is written to `prediction_manifest.json` with its reason, so
the decision is reviewable rather than invisible.

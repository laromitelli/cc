# AGENTS.md

`gsdock` is an open-source, reproducible computational-structural-biology
pipeline that assesses druggable targets in cholesterol gallstone disease
(FXR, LXRα/β, MUC5AC) and prepares them for small-molecule screening.

## Start here

**[`.ai/AGENTS.md`](.ai/AGENTS.md) is the authoritative guide.** It indexes
every knowledge document and says *when* to read each one. Read it before
changing anything in this repository.

Do not rely on this file for detail: it is a bootstrap, not the index.

## Perimeter

- **Apply [`.aiignore`](.aiignore) before reading anything.** It excludes
  secrets and the `data/` tree, which holds thousands of fetched files.
- **Operate only inside this repository.** Do not write outside the root.
- **Ask before destructive actions** — deleting data, rewriting history,
  force-pushing, or removing anything under `reports/provenance/`.

## The one rule that governs this project

**Nothing identifying is asserted from memory.** UniProt accessions are
declared once in `config/targets.yaml`; every PDB identifier, domain
boundary and reference compound structure is *discovered at runtime* from
UniProt, RCSB, AlphaFold DB or PubChem, and then verified by a gate that
can fail.

This is not style. During construction those gates caught three receptors
silently misnumbered, a reference SMILES missing a functional group, and a
de-duplication bug that dropped the project's most important prediction —
each of which produced confident, plausible, wrong output. If you are
about to type a PDB code, a residue range or a SMILES string from memory,
stop and fetch it instead.

See [`.ai/ARCHITECTURE.md`](.ai/ARCHITECTURE.md) for the constraints this
imposes on code, and [`.ai/DOMAIN.md`](.ai/DOMAIN.md) for why the science
demands it.

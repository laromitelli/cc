# Knowledge index

Authoritative guide for an assistant working in this repository. Each row
says *when* to read the document, not just what it holds.

| Document | Read it before |
|---|---|
| [DOMAIN.md](DOMAIN.md) | touching `config/targets.yaml`, interpreting any result, or deciding whether a hit is good news. The science that makes a change right or wrong lives here. |
| [ARCHITECTURE.md](ARCHITECTURE.md) | writing or changing any code under `src/gsdock/`. Holds the non-negotiable constraints, the commands, and the definition of done. |
| [REPOSITORY.md](REPOSITORY.md) | looking for where something lives, or adding a file. The only per-file inventory. |
| [../docs/ROADMAP.md](../docs/ROADMAP.md) | planning work. Milestones, each with a runnable validation gate and the recorded result of the last run. |
| [../docs/COLABFOLD.md](../docs/COLABFOLD.md) | anything involving structure prediction or confidence scores. |

## Read this first, always

The project's governing rule is in the root [AGENTS.md](../AGENTS.md):
**nothing identifying is asserted from memory.** Accessions are declared
once in `config/targets.yaml`; PDB identifiers, domain boundaries and
reference structures are discovered at runtime and verified.

## Before you change anything

1. **A validation gate is not optional and not advisory.** Every stage has
   one (listed in [../docs/ROADMAP.md](../docs/ROADMAP.md)). Weakening,
   skipping or stubbing a gate to make a run succeed is the single most
   damaging change possible here, because the failures are silent — wrong
   numbers that look right.
2. **Re-run the affected stage and read its output.** Every stage prints a
   summary and writes a provenance record under `reports/provenance/`. A
   result without a provenance record is not a result.
3. **Never edit anything under `reports/provenance/`.** It is the audit
   trail.

## Current state

Stages `audit`, `fetch`, `colabfold_input`, `confidence`, `pockets`,
`ligands` and `docking` have been run against live APIs and pass their
gates.

**The native-ligand redock gate passes on all four nuclear-receptor boxes**
(FXR 0.29 Å, LXRα 1.71 Å, LXRβ 1.95 Å, RXRα 1.13 Å; stable across three
seeds), so screening against them is licensed. Two caveats travel with
that permission, both recorded in `reports/redock.json`: on **both LXR
isoforms a closer pose was sampled and not scored best**, and LXRβ clears
2.0 Å by 0.05 Å. Treat LXR rankings as qualitative.

Still open in milestone 4c: **ProLIF rescoring** (the only thing that
addresses agonist vs antagonist) and **decoy discrimination**. MUC5AC has
no box, and will not have one until the CK dimer model passes 3c.

## Skills

[skills/](skills/) is empty. Operational procedures get distilled into it
one folder each, as `skills/<name>/SKILL.md`, with a matching symlink under
`.claude/skills/` so they actually fire.

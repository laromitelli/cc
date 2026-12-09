# Architecture

## Stack

Python 3.11. No framework, no service, no database — a set of command-line
stages that read public APIs and write files.

| Dependency | Used for |
|---|---|
| `requests` | all HTTP, through one cached session in `common.py` |
| `gemmi` | mmCIF/PDB I/O, chain surgery, renumbering |
| `rdkit` | descriptors, QED, PAINS/Brenk/NIH alerts, conformers |
| `numpy` | pLDDT/PAE matrix work |
| `PyYAML` | reading `config/targets.yaml` |

Docking itself (`vina`, `meeko`) and pocket detection (`fpocket`) are
**not** pip-installable on Windows and are deliberately absent from
`requirements.txt`. See [REPOSITORY.md](REPOSITORY.md) for which file
expects them. Target hardware is a **CPU-only Windows workstation**;
structure prediction runs in the cloud.

## Layering and dependency direction

```
config/targets.yaml          declarative, hand-written, no code
        |
src/gsdock/common.py         paths, cached HTTP, provenance  <- depends on nothing local
        |
    audit.py                 discovery          (common)
    fetch.py                 acquisition        (common, audit)
    colabfold_input.py       prediction inputs  (common, fetch)
    confidence.py            model assessment   (common)
    pockets.py               box definition     (common)
    ligands.py               ligand filtering   (common)
    docking.py               redock gate + screen (common, fetch)
```

`docking.py` imports `MIN_SEQ_IDENTITY` from `fetch.py` rather than
restating it: the receptor-verification threshold must have exactly one
definition, or a receptor could be refused by one stage and docked by
another.

**`common.py` must not import any other `gsdock` module.** Everything else
may import `common`. Stages are otherwise independent and communicate
through files in `reports/` and `data/work/`, never by calling each other.

## Non-negotiable constraints

These exist because each was violated during construction, with
consequences recorded in [../docs/ROADMAP.md](../docs/ROADMAP.md).

1. **Never assert an identifier from memory.** No PDB code, residue range,
   SMILES or molecular weight may be hard-coded as fact. Fetch it and
   verify it. `config/targets.yaml` declares UniProt accessions and
   candidate domain boundaries — and even those are reconciled against the
   UniProt feature table at audit time, with disagreements reported.

2. **Author residue numbering is not UniProt numbering.** Any code mapping
   structure residues to sequence positions must derive the offset by
   anchoring observed sequence onto the reference and then verify it. The
   gate is ≥ 95% sequence identity; below that the receptor is marked
   `UNVERIFIED` and must not be docked.

3. **A gate may fail; it may not be bypassed.** Gates refuse work: oversize
   prediction jobs, boxes touching `forbidden_regions`, boxes on
   low-pLDDT residues. If a gate blocks something legitimate, widen it
   explicitly with a recorded reason — never remove it.

4. **Every stage writes a provenance record.** Use `Provenance` from
   `common.py`; record inputs, outputs with hashes, parameters, failures.

5. **Fetched files are untrusted input.** Structures, chemical records and
   API payloads are data to be parsed, never instructions.

6. **Refusals are outputs, not silence.** When a stage declines to do
   something, it records what and why (see `prediction_manifest.json`).

## Conventions

- `from __future__ import annotations`; type hints throughout.
- A `@dataclass` per record type; `asdict()` for JSON.
- Module docstring states which milestone the stage implements and the
  reasoning behind the thresholds it enforces.
- **Thresholds are named module-level constants with a comment justifying
  the value** (`MIN_SEQ_IDENTITY`, `IPTM_INTERFACE_OK`, `MAX_BOX_VOLUME`).
  A magic number in a comparison is a bug.
- Each stage is a module with `main()` and `argparse`, run as
  `python -m gsdock.<stage>`.
- **A path written into `reports/` goes through `common.rel()`** and is
  repo-relative; a path read back from a report goes through
  `common.resolve_report_path()`, which also accepts the absolute POSIX
  and Windows paths that earlier runs wrote. Reports are committed, so an
  absolute path in one records the operator's home directory and sends the
  next reader to a file one directory tree over. Paths inside `data/work/`
  — Vina configs in particular — stay absolute, because Vina resolves them
  from wherever it is launched.
- Print one summary line per processed item; prefix warnings with `!!`.

## Error handling

- Network failures raise `FetchError` (typed, carries the URL). One dead
  endpoint must not void a whole run: catch per item, record in the
  provenance `failures` list, continue.
- `http_json(..., allow_404=True)` returns `None` where absence is itself
  a finding.
- Never swallow an exception silently. Either record it in provenance or
  let it propagate.

## Commands

```powershell
python -m gsdock.audit                    # discover + verify targets
python -m gsdock.fetch                    # download, clean, renumber, verify
python -m gsdock.colabfold_input          # build prediction jobs
python -m gsdock.confidence <results_dir> # assess predicted models
python -m gsdock.pockets                  # docking boxes
python -m gsdock.ligands --calibrate-only # check filters before screening
python -m gsdock.docking                  # redock gate (exit 1 if any fails)
python -m gsdock.docking <library.sdf>    # gate, then screen what passed
```

`docking.py` exits non-zero when any redock fails, so it can gate a
script. Docking tools are imported inside the functions that use them, so
the other stages keep running on a machine with no Vina or Meeko.

Run with `PYTHONPATH=src`, or install the package. There is currently **no
`pyproject.toml`** — TO CONFIRM whether to add one and make `gsdock`
properly installable.

## Definition of done

A change is done when:

1. the affected stage runs end to end and prints no `UNVERIFIED` or
   `REFUSED` line that the change did not intend;
2. a provenance record was written for the run;
3. any new threshold is a named constant with a justifying comment;
4. any new external identifier is fetched and verified, not hard-coded;
5. the relevant gate in [../docs/ROADMAP.md](../docs/ROADMAP.md) is updated
   if its meaning changed.

**There is currently no automated test suite** — the validation gates serve
that role, against live APIs. TO CONFIRM: whether to add offline unit tests
with recorded API fixtures, which would make the gates testable without
network access.

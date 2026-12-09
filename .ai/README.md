# `.ai/` — what this is, for humans

This folder is the knowledge an AI coding assistant reads before working in
this repository. It is version-controlled with the code so it can be
reviewed, corrected and kept honest in the same pull request as the change
it describes.

## How it is organised

| File | Holds |
|---|---|
| `AGENTS.md` | the index the assistant reads: which document, and when |
| `ARCHITECTURE.md` | stack, layering, conventions, constraints, commands, definition of done |
| `REPOSITORY.md` | the map: what each folder and file is responsible for |
| `DOMAIN.md` | the science — targets, nomenclature, and the rules that make a result meaningful |
| `skills/` | distilled operational procedures (empty for now) |

The root [`../AGENTS.md`](../AGENTS.md) is a thin bootstrap pointing here.
[`../README.md`](../README.md) is the human entry point for the *project*;
this file is the entry point for the *knowledge*.

## Keeping it true

Every fact has a single home. Where another document needs it, it links
rather than repeats — so there is one place to correct when it changes.

Anything not established with certainty is written **TO CONFIRM** rather
than invented. Search for that string to find what still needs a human
decision.

## Caveat worth knowing

This tree was drafted by an assistant from the code it had just written. It
is a draft: open it, read it, correct it. In particular the domain claims
in `DOMAIN.md` carry real scientific weight and deserve a specialist's eye
before anyone builds on them.

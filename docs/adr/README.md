# Architecture decision records

One file per decision that shapes the StatFaRmer interfaces: the phenotype
contract, the byte-stability rule, the run registry and the repeatability
estimator. The board in `ROADMAP.md` records what changed and how it was
checked; an ADR records why the design is what it is, so a later worker does
not reopen a closed question.

## Chosen template

**Nygard ADR** — title plus `Status`, `Context`, `Decision`, `Consequences`
(Michael Nygard, "Documenting Architecture Decisions", 2011-11-15,
<https://cognitect.com/blog/2011/11/15/documenting-architecture-decisions>).
File naming and the index below follow **adr-tools** (`npryce/adr-tools`)
conventions: one numbered file per decision, a README that links every record,
records are append-only. StatFaRmer prefixes the number with `ADR-`
(`ADR-0001-…`), which keeps the file glob `docs/adr/ADR-*.md` unambiguous.

Why not MADR 4.0.0 (2024-09-17, <https://adr.github.io/madr/>)? MADR is the
richest current template and adds `Decision Drivers`, `Considered Options`,
`Pros and Cons` and `Confirmation`. This repository already carries the
trade-offs and the proof in each ROADMAP row (`Правка`, `Проверка`, `Блокер`,
`Следствие`), so a second pros/cons section would duplicate the board and give
two places to contradict each other. Nygard's four headings are the intersection
that every 2026 ADR tool accepts, and they map one-to-one onto the question the
board does not answer: why.

`adr-tools` itself is tooling, not a template: it writes Nygard-format records
with numbered filenames and a linked README, which is the convention adopted
here without installing the CLI. The schema-first Decision Reasoning Format
(DRF, <https://github.com/reasoning-formats/reasoning-formats>), listed on
adr.github.io as of 2026-12-03, was rejected because this repo has no schema
validator for decisions and the records are read by humans and agents, not by
a query engine.

## Register

| ADR | Decision | Code | Test |
| --- | --- | --- | --- |
| [ADR-0001](ADR-0001-s1-six-column-phenotype-contract.md) | S1 six-column phenotype contract | `R/sf_export_gwas.R` | `tests/testthat/test-sf-export-gwas.R` |
| [ADR-0002](ADR-0002-c-locale-radix-sort.md) | C-locale radix sort for byte-stable output | `R/sf_export_gwas.R`, `R/sf_project_manifest.R` | `tests/testthat/test-sf-export-gwas.R`, `tests/testthat/test-sf-project-manifest.R` |
| [ADR-0003](ADR-0003-i2-four-stage-run-registry.md) | I2 four-stage run registry | `R/sf_run.R` | `tests/testthat/test-sf-run.R` |
| [ADR-0004](ADR-0004-reml-icc-unbalanced-scans.md) | REML ICC for unbalanced scans | `R/sf_repeatability_reml.R` | `tests/testthat/test-sf-repeatability-reml.R` |

## Rules

- One decision per record. Number sequentially, never reuse a number.
- `Status` is one of `Proposed`, `Accepted`, `Deprecated`, `Superseded by ADR-NNNN`.
- A record names the code and the test that carry the decision, and quotes the
  matching `ROADMAP.md` heading so the two cannot drift silently.
- Accepted records are append-only. Change a decision by writing a new record
  that supersedes it, not by editing the old one; correct typos in place.
- Backfilled records state the date the decision was made, not only the date the
  record was written.

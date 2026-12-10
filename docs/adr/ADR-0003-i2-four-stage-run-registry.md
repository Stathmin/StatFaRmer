# ADR-0003 — one run_id through a four-stage registry

## Status

Accepted. Decided 2026-12-08; recorded 2026-12-10.

## Context

`SF-I2-RUN-ID` propagated one `run_id` from the phenotype export through the
GWAS locus row to the primer record, three stages on file names. The Merovingen
dossier and the tidymarkers marker record were outside that chain, so the
plant-to-primer story could not be followed with one identifier and a broken
link was invisible. The roadmap row states the extension and its acceptance:

> ROADMAP.md: `## SF-I2-FULL — four-stage provenance crate (2026-12-08)`

The registry also has to stay a plain manifest: no Shiny, no package
conversion, and the old three-stage order must keep verifying so existing runs
are not invalidated.

## Decision

`R/sf_run.R` makes the default stage order four:

    sf_run_stage_order <- c("phenotype", "gwas", "dossier", "marker")

A run is a JSON registry at `results/runs/<run_id>/run.json`. Each stage writes
`stages/<stage>.json` with `schema = "StatFaRmer/run-stage@1"`, the shared
`run_id`, the tool and its version, the date, and every input and output file
with its `sha256`; the registry keeps the ordered stage list. `sf_run_verify()`
checks the shared `run_id`, the expected stage order, every recorded hash and
that each stage consumes at least one output of the previous one, and names the
broken link. Its `expected` argument defaults to the four-stage order; a legacy
three-stage run still verifies when the caller passes
`expected = c("phenotype", "gwas", "marker")`. `R/sf_rocrate.R` publishes the
same facts as an RO-Crate 1.1 / PROV-O envelope, and its hashes must equal the
plain registry's. The marker stage builds the bundle from the real T4
validation-panel row and does not invent a PDF or ST.26 file while T5 is absent.

The decision is executed by `R/sf_run.R` (`sf_run_stage_order`,
`sf_run_add_stage()`, `sf_run_verify()`) and guarded by
`tests/testthat/test-sf-run.R`: "a run joins four stages under one run_id",
"a legacy three-stage run still verifies when asked", "a changed file is a
visible broken link", "a mutated dossier hash is named with the dossier file",
"a missing marker input is named", "the RO-Crate repeats the plain manifest
hashes", plus the cross-stage identity tests for the GWAS, dossier and marker
rows.

## Consequences

- One `run_id` reaches the phenotype export, the GWAS locus row, the dossier
  sidecar and the marker bundle; a join no longer needs file names.
- A broken link is reported with stage and file instead of silently passing,
  which is why the four-stage order is enforced rather than advisory.
- The three-stage order survives only as an explicit `expected` argument, so an
  old run cannot silently claim a dossier stage it never had.
- Stage order is fixed, not inferred: reordering stages is a change to this ADR,
  not a data change.
- Hashing every input and output makes the registry the authority for the crate;
  a hash in either place that disagrees fails the run.

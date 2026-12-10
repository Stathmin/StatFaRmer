# ADR-0001 — S1 exports exactly six phenotype columns

## Status

Accepted. Decided 2026-12-08; recorded 2026-12-10.

## Context

S1 hands the processed phenotype table to GWASILIY. Before this decision the
consumer rebuilt the table from the Shiny project and renamed or selected
columns on its own, so the same project could reach GWAS in two shapes and a
join on plant unit, trait and time was not guaranteed. The roadmap row states
the goal and its acceptance:

> ROADMAP.md: `## SF-S1-GWAS-EXPORT — tidy GWAS phenotype contract (2026-12-08)`

The contract has to carry the run identity (`run_id`), the contract version, the
plant unit, the trait, the measurement time and the value — and nothing else, so
the consumer can validate the file by column name instead of guessing. The
digital phenotype lane is a separate producer (`sf_export_digital()`) and stays
outside this record.

## Decision

`sf_export_gwas(project_dir, out_dir, run_id = NULL, version = "1.0.0",
traits = NULL)` in `R/sf_export_gwas.R` writes `<out_dir>/phenotypes.csv` with
exactly

    run_id, schema_version, unit, trait, time, value

one row per plant unit × trait × measurement time, sorted by `unit`, `trait`,
`time`; `time` is ISO-8601 UTC parsed from `timestamp_group` (fallback
`timestamp`, then `dbscan_cluster`); `value` stays `NA` when missing. The
companion `<out_dir>/manifest.json` carries `run_id`, `version`, `contract`,
`producer`, `source_project`, `filters`, `units` (trait → measurement unit),
`counts` and `files` with `path`, `rows`, `bytes` and `sha256` of the CSV. There
is no timestamp field, so the same inputs and `run_id` produce the same CSV
bytes, manifest bytes and hash. Adding or renaming a column is a
`schema_version` change, not an edit to this contract.

The decision is executed by `R/sf_export_gwas.R` (column assembly at
`long <- data.frame(...)`, manifest at `manifest <- list(...)`) and guarded by
`tests/testthat/test-sf-export-gwas.R`: "writes the tidy contract and a
checksummed manifest" asserts the exact six names, "is byte-stable for unchanged
inputs and run id" asserts equal `sha256`, and the manifest test asserts
`manifest$files[[1L]]$sha256` equals `digest::digest(file = csv, algo =
"sha256")`. GWASILIY's `R/sf_phenotype_export.R` (`sf_read_phenotype_export()`)
reads the CSV as written and validates only these six columns.

## Consequences

- The consumer validates six names and needs no renaming, so a column drift is a
  test failure instead of a silent wrong join.
- Every hash in the manifest and in the I2 run registry is bound to the CSV
  bytes, which is why the sort rule in ADR-0002 is part of the same promise.
- A new fact needs a `schema_version` bump and both readers updated; the
  alternative — extra columns under the same version — is ruled out.
- Rows exist for the unit × trait × time keys present in the merged table, so
  an unmeasured key is an absent row while a measured-but-missing value is an
  explicit `NA`; consumers must handle both.
- The digital lane is unchanged and still exports through `sf_export_digital()`.

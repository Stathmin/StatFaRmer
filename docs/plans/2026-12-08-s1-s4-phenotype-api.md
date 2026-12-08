# S1-S4 phenotype API — implementation plan

Date: 2026-12-08. Lane S of `CandidateProgramme/plan/p0-queue.json`.

## Goal

Ship four CLI-callable functions in a new repo-root `R/` directory, one file per
task, no package conversion and no Shiny rewiring:

| Task | Function | Input | Output |
|------|----------|-------|--------|
| S1 | `sf_export_gwas()` | `data/project_*/` | tidy CSV + `manifest.json` |
| S2 | `sf_repeatability()` | `data/project_*/` | `results/tables/repeatability.tsv` |
| S3 | `sf_qc_report()` | `data/project_*/` | rendered HTML QC report |
| S4 | `sf_project_manifest()` | `data/project_*/` | reproducible manifest JSON |

Tests source the file under test explicitly; `tests/testthat.R` stays the gate.
No app module consumes the functions yet.

## Shared rules

- Project directory contains `<project>_merged_table.rds` and `config.json`.
- Metadata columns never become traits:
  `unit, dbscan_cluster, timestamp, timestamp_group, treatment, cultivar, v_t_r,
  plant, repeat, outlier, genotype, g_alias, var`.
- Trait list: the config's `outlier_detection$outlier_detection_variables` when
  present, otherwise all numeric non-metadata columns.
- Trait units are derived from the trait name (`_mm3`, `_mm2`, `_mm`,
  `_mm2_mm2`, `_percent`, `angle`, else unitless) and recorded in the manifest.
- `run_id` defaults to `sf-<project>-<UTC timestamp>`; tests pass a fixed id so
  outputs stay deterministic.

## S1 `sf_export_gwas()`

File: `R/sf_export_gwas.R`.

```r
sf_export_gwas(project_dir, out_dir, run_id = NULL, version = "1.0.0",
               traits = NULL)
```

Writes `<out_dir>/phenotypes.csv` with exactly
`run_id, schema_version, unit, trait, time, value` (one row per plant unit ×
trait × measurement time, sorted by unit/trait/time) and
`<out_dir>/manifest.json` carrying `run_id`, `version`, `units` (trait → unit),
`files` (path, rows, bytes, sha256), `filters` and counts. `time` is an ISO-8601
UTC string parsed from `timestamp_group` (fallback `timestamp`, then
`dbscan_cluster`).

Test asserts: the CSV schema is exact, row count = units × traits × times,
`manifest$sha256` equals `digest::digest(file=...)`, and `units` covers every
trait. GWASILIY gets a reader plus one test that consumes a fixture produced by
this function (see GWAS section).

## S2 `sf_repeatability()`

File: `R/sf_repeatability.R`.

```r
sf_repeatability(project_dir, traits = NULL, out = NULL, scans = 2L)
```

Estimator: ICC(2,1) — two-way random effects, absolute agreement, single
rater — via `psych::ICC()`; CI is psych's F-based lower/upper bound. Rater =
technical scan. For each trait × calendar date, take the first `scans` repeated
scans (by `timestamp`) of every plant unit from
`<project>_raw_merged_table.rds`, keeping only unit × date keys present in the
processed table and only the configured trait list. Units missing either scan
are dropped. A trait × date is reported only when ≥3 complete units and both
between-unit and residual variance are positive.

Result: `data.frame` with exactly `trait, date, ICC, lower, upper, n`; `n` is
the number of complete plant units. `out` writes the TSV
(`results/tables/repeatability.tsv` for `data/project_NO3`).

Test asserts: exact column names, unique trait × date keys, every CI finite and
`lower <= ICC <= upper`, and the real NO3 table is written with >0 rows.

## S3 `sf_qc_report()`

File: `R/sf_qc_report.R`.

```r
sf_qc_report(project_dir, out_file = NULL, title = NULL)
```

Sections, each a table in the rendered HTML:

1. Missingness — rows, missing values and percent per trait; per date.
2. Outliers — robust z score `|z| > 3` (median/MAD) per trait, with counts.
3. Method drift — per trait × date median shift from the trait median in units
   of the trait MAD; flagged when `|shift| > 3`. Config method switches
   (`use_iqr`, `use_logit`, `tech_agg`, `outlier_method`) are listed.
4. Filters — every filter used, by name and value: project, trait source,
   config switches, outlier threshold, drift threshold, minimum units.

`rmarkdown::render()` on a generated Rmd; default output
`results/reports/qc-<project>.html`.

Test renders both `data/project_NO3` and `data/project_soy_2024-05` and asserts
each HTML exists and names missingness, outliers, method drift and the filters.

## S4 `sf_project_manifest()`

File: `R/sf_project_manifest.R`.

```r
sf_project_manifest(project_dir, out = NULL, run_id = NULL)
```

JSON records `run_id`, `schema_version`, `project`, `filters` (config
processing/outlier switches, trait source, trait count), `packages` (versions of
the packages the layer may use plus R), and `files` (relative path, bytes,
sha256) for every file in the project directory. No timestamp or other
non-deterministic field: a second run on unchanged inputs must produce the same
JSON and the same hashes.

Test builds a tiny project, writes the manifest twice into separate directories,
and asserts byte-identical JSON and equal hashes; also asserts `filters` and
`packages` are present.

## GWASILIY consumer (S1 only)

Read `/root/development/GWASILIY/AGENTS.md` first. Add:

- `R/sf_phenotype_export.R` — `sf_read_phenotype_export(path)`, reads the CSV
  as written, validates the four contract columns, returns a tibble.
- `tests/testthat/test-sf-phenotype-export.R` — reads
  `tests/testthat/fixtures/sf-phenotype-export/phenotypes.csv`, a copy of an
  actual `sf_export_gwas()` output produced by this implementation.
- Fixture provenance comment names the producing command.

No GWAS pipeline, target or existing phenotype reader is changed.

## Test matrix and commands

| Task | Test | Command |
|------|------|---------|
| S1 | `test-sf-export-gwas.R` | `Rscript tests/testthat.R` |
| S2 | `test-sf-repeatability.R` | `Rscript tests/testthat.R` |
| S3 | `test-sf-qc-report.R` | `Rscript tests/testthat.R` |
| S4 | `test-sf-project-manifest.R` | `Rscript tests/testthat.R` |

Reproduction commands:

```sh
Rscript -e 'source("R/sf_export_gwas.R"); sf_export_gwas("data/project_NO3", "results/exports/project_NO3", run_id = "sf-project_NO3")'
Rscript -e 'source("R/sf_repeatability.R"); sf_repeatability("data/project_NO3", out = "results/tables/repeatability.tsv")'
Rscript -e 'source("R/sf_qc_report.R"); sf_qc_report("data/project_NO3"); sf_qc_report("data/project_soy_2024-05")'
Rscript -e 'source("R/sf_project_manifest.R"); sf_project_manifest("data/project_NO3")'
```

## Non-goals

No package conversion, no Shiny module, no new dependency, no new parser, no
change to the GWAS pipeline. The S9 digital move in `R/digital_phenotype.R` is untouched by this work and
uses `sf_export_digital()`; S1 keeps the `sf_export_gwas()` name.

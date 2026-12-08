# Phenotype export and project API (S1-S4)

The phenotype layer is four CLI-callable functions in repo-root `R/`. The
project is not an R package; source the file you need, then call the function.
Nothing here is wired into the Shiny app.

## S1 `sf_export_gwas()` — CSV and manifest schema

```r
source("R/sf_export_gwas.R")
sf_export_gwas("data/project_NO3", "results/exports/project_NO3",
               run_id = "sf-project_NO3")
```

Produces two files.

### `phenotypes.csv`

Tidy long table, one row per plant unit × trait × measurement time, sorted by
`unit`, `trait`, `time`:

| Column | Type | Meaning |
|--------|------|---------|
| `run_id` | string | Run identifier, repeated on every row |
| `schema_version` | string | Export version (`1.0.0`) |
| `unit` | string | Plant unit, `table:row:col` |
| `trait` | string | Trait name as in the merged table |
| `time` | string | ISO-8601 UTC `timestamp_group` (fallback `timestamp`, then `dbscan_cluster`) |
| `value` | number | Trait value, `NA` when missing |

Trait columns default to the config's
`outlier_detection.outlier_detection_variables`; otherwise every numeric column
that is not design metadata (`unit`, `dbscan_cluster`, `timestamp`,
`timestamp_group`, `treatment`, `cultivar`, `v_t_r`, `plant`, `repeat`,
`outlier`, `genotype`, `g_alias`, `var`). Measurement units come from the trait
name (`_mm3` → `mm^3`, `_mm2` → `mm^2`, `_mm2_mm2` → `ratio`, `_mm` → `mm`,
`_percent` → `percent`, `angle` → `degree`, else `unitless`).

### `manifest.json`

| Field | Content |
|-------|---------|
| `run_id`, `version` | Same values as the CSV |
| `contract`, `producer`, `source_project` | Contract label and origin |
| `filters` | Trait source (`argument`, `config`, `numeric`), trait count, time column, config processing parameters and outlier settings |
| `units` | Object mapping every trait to its measurement unit |
| `counts` | Observations, units, traits, times |
| `files` | Array with `path`, `rows`, `bytes`, `sha256` of `phenotypes.csv` |

The manifest has no timestamp field, so the same inputs and `run_id` produce the
same CSV bytes and the same `sha256`. Rows are sorted with `method = "radix"`
(C collation), so the bytes do not depend on the machine's `LC_COLLATE`.

GWASILIY reads this CSV through `R/sf_phenotype_export.R`
(`sf_read_phenotype_export(path)`); a fixture copy of an actual export is tested
there.

## S2 `sf_repeatability()`

```r
source("R/sf_repeatability.R")
sf_repeatability("data/project_NO3",
                 out = "results/tables/repeatability.tsv")
```

Output columns exactly `trait`, `date`, `ICC`, `lower`, `upper`, `n`; one row
per trait × date.

- Estimator: **ICC(2,1)**, two-way random effects, absolute agreement, single
  rater, from `psych::ICC()`.
- CI: psych's F-based interval for ICC2; a row is kept only when ICC and both
  bounds are finite.
- Raters: the first two technical scans (`scans = 2`) of each plant on that
  date, read from `<project>_raw_merged_table.rds`.
- Filters: only unit × date keys present in the processed merged table (pilot
  dates dropped by the wizard stay dropped), only the configured trait list,
  units missing either scan are dropped, and a trait × date needs at least three
  complete units with positive variance. `n` is the number of complete units.

## S3 `sf_qc_report()`

```r
source("R/sf_qc_report.R")
sf_qc_report("data/project_NO3")
sf_qc_report("data/project_soy_2024-05")
```

Renders `results/reports/qc-<project>.html` (HTML; `out_file` overrides the
path). Sections:

1. **Missingness** — per trait and per date: rows, missing values, percent.
2. **Outliers** — robust z score `|z| > 3` from the trait median and MAD.
3. **Method drift** — per trait × date missing-value share and outlier share; a
   date is flagged when either share moves more than 25 percentage points from
   the trait's usual rate. This catches a changed scan/segmentation method
   without flagging plant growth.
4. **Filters used** — project, trait source, `outlier_method`, `use_iqr`,
   `use_logit`, `tech_agg`, `iqr_factors`, outlier threshold, drift threshold.

## S4 `sf_project_manifest()`

```r
source("R/sf_project_manifest.R")
sf_project_manifest("data/project_NO3")
```

Writes `results/manifests/<project>-phenotype-manifest.json` (one documented
rerun command). It records:

- `filters`: config processing parameters, outlier settings, trait source and
  count, unit/date keys.
- `packages`: versions of `digest`, `jsonlite`, `psych`, `lme4`, `emmeans`,
  `ggplot2`, `rmarkdown`, `knitr`, `openxlsx`, `readxl` and R.
- `files`: every file in the project directory with `bytes` and `sha256`.

No timestamp is stored, so a second run on unchanged inputs reproduces the same
file hashes; with the same `run_id` the JSON is byte-identical. The file list is
sorted with `method = "radix"` (C collation), so the JSON bytes do not depend on
the machine's `LC_COLLATE`.

## I2 `sf_run_*()` — one run_id from phenotype to primer

```sh
./scripts/reproduce.sh --date 2026-12-08
```

`R/sf_run.R` writes `results/runs/<run_id>/run.json` and one JSON per stage
under `stages/`. `sf_run_start()` opens a run, `sf_run_add_stage()` records a
stage with its tool, version, date, input/output files and `sha256`, and
`sf_run_verify()` checks the shared `run_id`, the `phenotype -> gwas -> marker`
order, every hash and that each stage consumes an upstream output. A broken
link is reported with the stage, check and file. The chain joins the S1 export
manifest, the GWAS locus table and the tidymarkers marker bundle; see
`docs/metrics/i2-run-id-2026-12-08.md`.

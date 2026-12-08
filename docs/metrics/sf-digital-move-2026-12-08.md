# SF-DIGITAL-MOVE — digital phenotype move

Date: 2026-12-08. Status: done. Owner: worker SF-DIGITAL-MOVE.

## Decision

StatFaRmer owns the soybean digital-phenotype branch. GWASILIY no longer
ingests the PlantEye table or fits cultivar reaction norms; it reads the S1
export through `read_sf_digital_export()`. The moved GWASILIY ingest, value-rule
and curve functions were deleted, not deprecated: `read_digital_phenotype()`,
`digital_trait_table()`, `digital_value_rules()`, `digital_curves_lmer()`,
`digital_curves_lm()`, `digital_growth_ilr()`, `bind_digital_curves()`,
`read_digital_config()` and their private helpers. `extract_digital_phenotype()`
and `read_digital_cultivar_map()` stay because the flowering and stack branches
read the same register workbook and raw archive; that is the documented
boundary, not a second phenotype path.

## Source and output

- Input: `data/digital-gwas-2025-07-14/project_2025-07-14_b51-91_soy`
  (gitignored copy of GWASILIY `data/interim/digital/project_2025-07-14_b51-91_soy`).
- Producer: `R/digital_phenotype.R`, CLI `scripts/sf_export_digital.R`.
- Export: `/tmp/opencode/sf-digital-export`, run id `sf-digital-2026-12-08`,
  schema `1.0.0`.
- Files: `digital-observations.tsv.gz`, `digital-curves.tsv.gz`,
  `digital-units.tsv`, `digital-qc.tsv`, `manifest.json` (sha256 + bytes).
- Consumer: GWASILIY `R/sf_digital_export.R`; `_targets.R` now maps
  `digital_traits` and `digital_reaction` to the export. `SF_DIGITAL_EXPORT`
  overrides the default `data/interim/digital/sf_export`.

## Counts

| Quantity | Export | Cached GWASILIY target |
|---|---:|---:|
| Observations (`unit × trait × time`) | 181,350 | 181,350 |
| Cultivar curves (long coefficient rows) | 73,996 | 73,996 |
| Cultivars | 312 | 312 |
| Plant units | 975 | 975 |
| Traits | 62 | 62 |
| Retained dates | 3 | 3 |
| Mixed-model fits (`lmer_table`) | 18,047 | 18,047 |
| `lm` fallback fits | 1,244 | 1,244 |
| ILR fits (two coordinates each) | 17,707 | 17,707 |
| PCA scores | 17,439 | 17,439 |
| PCA variance rows / components | 56 | 56 |
| Digital loci | 101 | 101 |

`153 loci = 52 field + 101 digital` is unchanged; the move changes the
producer, not the locus set.

## QC

- 27 rows / 9 units dropped: no cultivar code in the merged table.
- Pilot date `2025-07-15` dropped: 24 units, below half of a full run.
- 901 missing trait values retained as `NA`, matching the cached table.
- Value rules: `logit`, `iqr`, `remove` all off (`config.json`).
- Cultivar aliases: only `Мрiя → Мрия` and `СамЕЦ → Самец`.
- Trait units: 68 raw headers mapped, 0 unmatched trait names.
- Decimal year of first retained date: `2025.5366`.

## Parity evidence

Compared against `_targets/objects/digital_traits` and
`_targets/objects/digital_reaction` on 2026-12-08:

- Observation keys: 181,350 / 181,350 matched, 0 duplicate keys.
- `value` max absolute difference: `1.46e-11`; 0 keys above `1e-9`.
- `n_clusters`: identical for every row.
- Curve keys: 73,996 / 73,996 matched, 0 duplicate keys.
- Curve `value` max absolute difference: `4.95e-10`.
- Curve `se` max absolute difference: `5.09e-11`.
- Estimator row counts identical: `lmer_table` 36,094, `lm` 2,488,
  `ilr` 35,414.

PCA recomputed on the exported curves with GWASILIY
`digital_cultivar_pca()`:

- Scores 17,439; loadings 3,304; variance rows 56; parameters 242.
- Variance and component counts identical.
- Scores and loadings identical up to a per-component sign
  (`max |diff| = 1.07e-13` after sign alignment). PCA axis sign is arbitrary;
  the covariate space, and therefore the 101 digital scans, is unchanged.
- `meta` component counts and imputation counts identical (intercept 12,
  slope 11, ilr1 17, ilr2 16 components).

## Verification

Run on 2026-12-08 in the isolated GWASILIY worktree
`/tmp/opencode/gwasiliy-sf-digital` (base `4669fa1`), with
`R_LIBS=/root/development/GWASILIY/.uvr/library` and
`R='/usr/lib/R/bin/Rscript --vanilla'`:

- StatFaRmer producer: `Rscript tests/testthat.R` ->
  `[ FAIL 0 | WARN 3 | SKIP 1 | PASS 254 ]`, 17.9 s. The skip needs
  `tmp/probe_blup_soy325.rds`, unrelated to this move.
- StatFaRmer export: full run on the real project, 32.8 s.
- GWASILIY pipeline: `make pipeline-dry R='...'` ->
  `pipeline valid: 673 target(s)`.
- GWASILIY pre-commit suite: `tests/testthat.R` on commit `6316857` ->
  `[ FAIL 0 | WARN 7 | SKIP 35 | PASS 3626 ]`. The skips are the built
  results and raw artifacts absent from the isolated worktree.
- GWASILIY suite with the foreign `results/` tree mounted read-only:
  `make test R='...'` -> `[ FAIL 1 | WARN 7 | SKIP 2 | PASS 3973 ]`, 166.7 s. The only failure is
  `test-plot-gallery.R:10`: `docs/plots.md` records git sha `2090dcf` and one
  file hash, while the foreign `results/` tree used for the run was generated at
  `4669fa1`. That is plot-gallery drift in a concurrent writer's worktree, not a
  digital-phenotype failure. Skips: Beagle jar absent and the interim digital
  table absent from this worktree.
- GWASILIY gate: `GWAS_GATE_NO_ARTIFACTS=1 make check R='...'` ->
  `graphify gate: 0 failure(s), 0 warning(s)` and the plot contract reports
  `[ .. ] plot contract skipped: no artifacts`. The clean-checkout mode is the
  repository's CI mode: lintr and ruff are clean, the code graph, roxygen
  parameter and cross-reference contracts, seed/subset/dependency contracts,
  documentation citations, ADR/tracker links, README module map, hand-roll
  registry and every `docs/pipeline.md` target all pass. Plain `make check`
  without that flag cannot run the artifact rules in this worktree because
  `results/` and `data/raw/` are gitignored and absent; it reports size drift
  on foreign `data/metrics/*.tsv` files and missing raw artifacts only.

The targeted GWASILIY files were also run directly:
`test-digital.R` -> `[ FAIL 0 | WARN 6 | SKIP 1 | PASS 366 ]` and
`test-sf-digital-export.R` -> `[ FAIL 0 | WARN 0 | SKIP 0 | PASS 7 ]`.

## Versions

- R 4.5.0.
- StatFaRmer export run: `lme4` 2.0.6, `dplyr` 1.2.1.
- GWASILIY cached targets: `lme4` 2.1.0. The `1e-10` curve difference is the
  only version effect observed.

## Skipped / risk

- `digital_field.R`, `digital_blup.R` and `digital_stack.R` are not moved: the
  stack workbook `Стекляшка(1).xlsx` is absent from the copied project, and the
  field/Belgorod branches are outside the glasshouse S1 contract. They remain
  GWASILIY-only.
- The export directory is gitignored. A fresh GWASILIY clone must run
  `Rscript scripts/sf_export_digital.R …` (or set `SF_DIGITAL_EXPORT`) before
  `tar_make()`.
- PCA axes may differ in sign from the cached target; this is expected and does
  not change GWAS results.

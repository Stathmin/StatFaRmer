# F-SF-TRAIT-REDUCTION-SOY325-02 — the 90% cut lands on k = 11 because PC10 reaches only 0.8968

Date: 2026-12-10. Branch: `docs/sf-trait-reduction-soy325` (from `main`, head
`7c21d7c`). Task: `F-SF-TRAIT-REDUCTION-SOY325-02`. Owner: stats worker.

## Finding

The 90% stopping rule lands on k = 11 because cumulative variance at PC10 is
0.8968, 0.0032 below the floor; PC11 adds 0.0169 and reaches 0.9137, a margin
of only 0.0137. The reported k therefore sits one component away from the
floor in both directions, so a later change to the trait set or the aggregation
metric can move it.

## Measured variance at the cut

From the reproduced generator run (same isolated root as the `-01` record):

| component | std_dev | prop_var | cum_prop |
|---|---:|---:|---:|
| PC9 | 1.0875 | 0.0200 | 0.8782 |
| PC10 | 1.0465 | 0.0186 | 0.8968 |
| PC11 | 1.0000 | 0.0169 | 0.9137 |

```console
$ /opt/R-4.6.1/bin/Rscript scripts/validate_trait_reduction_soy325.R
n_traits 59 n_plants 984 k90 11 cum90 0.9137 pca_s 0.19
$ echo $?
0
```

Margins: PC10 is `0.90 - 0.8968 = 0.0032` short; PC11 clears the floor by
`0.9137 - 0.90 = 0.0137`. Dropping one component (k = 10) or adding one
(k = 12) would cross the floor at those distances.

## Aggregation probe

The finding names the aggregation metric, so the same screen was collapsed with
`auc` and `peak` instead of `mean` and the reducer was re-run. The probe is a
one-off script; it is quoted in full here so the row is reproducible without
adding a second committed runner.

```r
#!/usr/bin/env Rscript
root <- "/root/development/StatFaRmer"
source(file.path(root, "shiny", "common", "txy_parse.R"), local = TRUE)
source(file.path(root, "shiny", "common", "plant_collapse.R"), local = TRUE)
source(file.path(root, "shiny", "common", "trait_reduction.R"), local = TRUE)

project_id <- "project_2025-07-14_b51-91_soy"
merged <- as.data.frame(readRDS(file.path(
  root, "data", "digital-gwas-2025-07-14", project_id,
  paste0(project_id, "_merged_table.rds")
)), stringsAsFactors = FALSE)
trait_cols <- .sf_dr_eligible_traits(merged)
clusters <- sort(unique(merged$dbscan_cluster[!is.na(merged$dbscan_cluster)]))

for (metric in c("auc", "peak")) {
  plant_df <- NULL
  for (tr in trait_cols) {
    one <- collapsePlantsBySelectedTimes(
      data = merged, trait = tr, time_col = "dbscan_cluster",
      time_values = clusters, metrics = metric
    )
    names(one)[names(one) == metric] <- tr
    plant_df <- if (is.null(plant_df)) one else merge(
      plant_df, one[, c("unit", tr)], by = "unit", all = TRUE, sort = FALSE
    )
  }
  pca <- reduceTraitsPCA(plant_df, trait_cols = NULL)
  cum <- pca$variance$cum_prop
  k90 <- which(cum >= 0.90)[1L]
  cat(sprintf(
    "metric %s: n_traits %d n_complete %d k90 %d cum90 %.4f pc%d %.4f\n",
    metric, length(pca$meta$trait_cols), pca$meta$n_complete, k90, cum[k90],
    k90 - 1L, cum[k90 - 1L]
  ))
}
```

```console
$ time /opt/R-4.6.1/bin/Rscript /tmp/opencode/trait-run/probe_aggregation.R
metric auc: n_traits 59 n_complete 984 k90 10 cum90 0.9090 pc9 0.8914
metric peak: n_traits 59 n_complete 970 k90 16 cum90 0.9068 pc15 0.8951

real    1m7.475s
$ echo $?
0
```

The cut moves with the aggregation on the identical trait set: `mean` k = 11,
`auc` k = 10 (one component fewer, the move the finding predicts), `peak`
k = 16. `peak` also loses 14 complete cases (970 vs 984) because some traits
have no peak in a cluster.

## Why this closes the row

The numbers were already in the parent artefact; this row records the measured
dependence instead of restating the threshold. There is no defect to fix in the
rule: 0.90 is the declared stopping rule and k = 11 is its correct answer for
the mean aggregation. What was missing is that k travelled without its
aggregation, so the row closes with two consequences:

- a report must name the aggregation beside k (`mean`, k = 11);
- the parent caveat stays and no threshold is changed, because moving the floor
  to make k = 10 or 12 would be post-hoc threshold tuning.

## Files

- `ROADMAP.md` — one new four-field section for this finding.
- `docs/metrics/f-sf-trait-reduction-soy325-02-2026-12-10.md` — this record.
- No code, data or package change; the probe is quoted, not committed.

## Environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript`, R 4.6.1, matching `renv.lock`.
- Packages: unchanged from `renv.lock` (`sparsepca` 1.0.0, `rsvd` 2.0.0,
  `psych` 2.6.9).
- Model lane: deterministic statistics; no LLM and no LAYA service.

## Limit

The probe is a one-off measurement, not a committed test: it repeats the same
35 s data load, so it is quoted rather than added to the gate. It changes only
the aggregation, so it does not measure trait-set drift (dropping or adding
traits); the margin arithmetic above bounds that case but does not run it.
Plant-level PCA still contains non-genetic table/repeat variation.

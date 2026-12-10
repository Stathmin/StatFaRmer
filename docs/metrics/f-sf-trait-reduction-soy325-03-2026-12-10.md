# F-SF-TRAIT-REDUCTION-SOY325-03 — the three dropped traits are constant zero, not lost information

Date: 2026-12-10. Branch: `docs/f-sf-trait-reduction-soy325-03` (from
`origin/main` `6eaae32`). Task: `F-SF-TRAIT-REDUCTION-SOY325-03`. Owner: stats
worker.

## Finding

`reduceTraitsPCA()` on the real soy-325 screen drops
`lightness_0_0_percent`, `lightness_100_100_percent` and
`saturation_0_0_percent`, so 62 offered numeric PlantEye traits become 59 used
traits. The drop is not a property created by plant collapse: all three columns
are already a single value, `0`, in the raw 2976-row table. The collapse only
keeps the constant.

## Measurement

The canonical generator re-ran in an isolated root, so the merged parent
artefact and the repository's `tmp/` were not rewritten:

```console
$ cd /tmp/opencode/trait03/run
$ ln -s /root/development/StatFaRmer/data data
$ ln -s /root/development/StatFaRmer/shiny shiny
$ cp /root/development/StatFaRmer/scripts/validate_trait_reduction_soy325.R scripts/
$ time /opt/R-4.6.1/bin/Rscript scripts/validate_trait_reduction_soy325.R
wrote /tmp/opencode/trait03/run/docs/metrics/sf-trait-reduction-soy325-2026-12-10.md
wrote /tmp/opencode/trait03/run/tmp/sf-trait-reduction-soy325-results.json
n_traits 59 n_plants 984 k90 11 cum90 0.9137 pca_s 0.16

real    0m35.573s
$ echo $?
0
$ /opt/R-4.6.1/bin/Rscript -e 'j <- jsonlite::fromJSON("tmp/sf-trait-reduction-soy325-results.json"); cat("n_traits_input", j$n_traits_input, "n_traits", j$n_traits, "\n"); cat("dropped_zero_var", paste(j$dropped_zero_var, collapse = ", "), "\n")'
n_traits_input 62 n_traits 59
dropped_zero_var lightness_0_0_percent, lightness_100_100_percent, saturation_0_0_percent
```

The generator's `dropped_zero_var` is the reducer's own
`pca$meta$dropped_zero_var`, produced by the same code path the app uses
(`shiny/common/trait_reduction.R`: complete cases across all offered traits,
then `sd(X)`, keep `is.finite(sds) & sds > 0`).

## Why the three are constant

A probe mirrors that path and also reads the raw columns. It sources the
shipped helpers from the repository but writes nothing there:

```r
# /tmp/opencode/trait03/probe.R (full source in the run log)
trait_cols <- .sf_dr_eligible_traits(merged)          # 62
plant_df <- collapse all 62 traits, metric "mean"     # 984 plants
ok <- complete.cases(as.matrix(plant_df[, trait_cols]))  # 970
sds <- apply(X[ok, ], 2, sd)                          # the reducer's filter
```

```console
$ time /opt/R-4.6.1/bin/Rscript probe.R
n_traits_offered 62
n_complete 970 of 984
n_dropped 3
dropped: lightness_0_0_percent, lightness_100_100_percent, saturation_0_0_percent
lightness_0_0_percent | raw n=2976 miss=44 uniq=1 sd=0 range=[0,0] | collapsed miss=14 uniq=1 sd_all=0 sd_cc=0 range=[0,0]
lightness_100_100_percent | raw n=2976 miss=44 uniq=1 sd=0 range=[0,0] | collapsed miss=14 uniq=1 sd_all=0 sd_cc=0 range=[0,0]
saturation_0_0_percent | raw n=2976 miss=44 uniq=1 sd=0 range=[0,0] | collapsed miss=14 uniq=1 sd_all=0 sd_cc=0 range=[0,0]
n_kept 59 min_kept_sd 0.0264029
dropped_sd_cc 0 0 0
zeros_on_dropped_cc 2910
dropped_is_design_id FALSE

real    0m34.411s
```

Reading the three lines:

- Raw rows: 2976 values, 44 `NA`, one distinct non-missing value, `sd` exactly
  0, range `[0, 0]`. The columns are constant before any aggregation.
- Collapsed rows: 984 plants, 14 `NA` (the plants whose raw values were all
  `NA`), one distinct non-missing value, `sd` exactly 0 both on all 984 rows
  and on the 970 complete cases, range `[0, 0]`.
- All 2910 complete-case values of the three columns are exactly 0.
- The kept 59 traits have a smallest `sd` of 0.0264029, so the filter is a clean
  zero/nonzero split, not a near-zero tolerance cutting real signal.
- None of the three is a design ID, so the drop is not an identity leak.

`lightness_0_0_percent` and `lightness_100_100_percent` are the share of
pixels at the two lightness extremes; `saturation_0_0_percent` is the share at
the zero-saturation extreme. All three being 0 means no pixel in this screen
falls on those cutpoints, so there is no between-plant variation to keep.

## Environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` (R 4.6.1), the pin used by the repo
  check scripts.
- Packages: the generator used `sparsepca` 1.0.0, `rsvd`, `psych` 2.6.9 as
  already pinned in `renv.lock`; the probe used base R plus `jsonlite`. No
  package added or changed for this row.
- Model lane: deterministic statistics; no LLM and no LAYA service.

## Files

- `ROADMAP.md` — the `F-SF-TRAIT-REDUCTION-SOY325-03` section.
- `docs/metrics/f-sf-trait-reduction-soy325-03-2026-12-10.md` (this record).
- No code change and no generated-artefact diff: the canonical generator was
  run only in the isolated root.

## Residual risk

- The raw table still holds the `NA` rows, so a different aggregation
  (`auc`, `peak`) would keep the same all-zero constant and drop the same three
  columns. The 59-trait count is stable to the aggregation, unlike k = 11
  (`F-SF-TRAIT-REDUCTION-SOY325-02`).
- If PlantEye later populates any of the three cutpoints, the columns become
  informative and the reducer keeps them; 59 is then a stale expected count.
  Nothing in the gate pins it, so the next report must re-read
  `dropped_zero_var` rather than assume 59.

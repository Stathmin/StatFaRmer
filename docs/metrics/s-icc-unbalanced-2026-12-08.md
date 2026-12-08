# S-ICC-UNBALANCED — REML/bootstrap ICC evidence, 2026-12-08

Task: add a SOTA ICC estimator for unbalanced repeated scans, a committed
unbalanced fixture, and an estimator comparison against S2.

Branch: `feat/icc-unbalanced`. Run environment: R 4.5.0 (2025-04-11), lme4
2.0.6, psych 2.6.5, testthat 3.3.2.

## What changed

- `R/sf_repeatability.R` is untouched; `sf_repeatability()` keeps exactly
  `trait, date, ICC, lower, upper, n` and the psych ICC(2,1) estimator.
- `R/sf_repeatability_reml.R` adds
  `sf_repeatability_reml(project_dir, traits = NULL, out = NULL, scans = NULL,
  boot = 100L, seed = 1L)`.
- `tests/testthat/fixtures/icc-unbalanced/icc_unbalanced_raw.csv` is the
  committed 8-unit × 2-date fixture.
- `tests/testthat/test-sf-repeatability-reml.R` pins unit retention,
  determinism, the `boot = 0` path and the NO3 contract.
- `scripts/icc-unbalanced-compare.R` reproduces every number below.

## Estimator

Per trait × date, `lme4::lmer(value ~ 1 + (1 | unit) + (1 | scan))` with REML
variance components:

```
ICC = var_unit / (var_unit + var_scan + var_resid)
```

`scans = NULL` (default) keeps every available scan; `scans = 2` restricts to
the first two scans, matching the S2 comparison. `n` is the number of distinct
units with at least one non-missing observation for that trait × date, so a
plant with a single scan is counted and contributes to the fit. This differs
from `psych::ICC()`, which requires a complete unit × scan rectangle and drops
incomplete units.

The interval is a percentile parametric bootstrap from `lme4::bootMer()`
(`type = "parametric"`, `use.u = FALSE`, fixed `seed`). The lower and upper
bounds are `NA` when `boot = 0`, when the fit is singular, when the optimizer
does not meet its tolerance, or when fewer than half of the bootstrap
replicates are finite. A singular fit still reports its REML point estimate;
the interval is withheld because the boundary fit does not support one. No
finite interval is fabricated. These reasons are recorded per key in the
`diagnostics` attribute (`status`, `n_units`, `n_obs`, `n_multi`).

## Committed unbalanced fixture

`tests/testthat/fixtures/icc-unbalanced/icc_unbalanced_raw.csv`: one trait
(`height`), 8 units, 2 dates, 26 raw scans. Scans per unit:

| date | U1 | U2 | U3 | U4 | U5 | U6 | U7 | U8 |
|---|---|---|---|---|---|---|---|---|
| 2024-06-01 | 3 | 3 | 2 | 2 | 1 | 1 | 2 | 2 |
| 2024-06-02 | 2 | 2 | 1 | 1 | 1 | 1 | 1 | 1 |

With `scans = 2`, psych needs two complete scans per unit: date 1 has 6
complete units (`n = 6`, ICC 0.9525, bounds 0.0112–0.9949) and date 2 has only
2 complete units, so psych returns `NA` with `n = 2`. REML keeps all 8 units on
both dates: date 1 `n = 8`, ICC 0.9393 with bootstrap bounds 0.6924–0.9978;
date 2 `n = 8`, ICC 0.8768 with `NA` bounds because the scan variance is at the
boundary (`status = "singular"`). With the default `scans = NULL`, REML uses
all 3 scans on date 1 (`n = 8`, ICC 0.8141, bounds 0.4763–0.9937). This is the
fixture proof that single-scan units are retained rather than silently dropped.

## NO3 comparison

Both estimators were run on all 616 configured trait × date keys of
`data/project_NO3`, with `scans = 2` and `boot = 0` for REML (point comparison;
`boot = 0` makes REML bounds `NA` by design).

- 616 keys: psych estimable 560, REML estimable 560.
- The 56 keys not estimable by psych are the same 56 not estimable by REML:
  the four constant traits (`greenness_bin5_percent`, `hue_bin5_percent`,
  `ndvi_bin5_percent`, `npci_bin5_percent`) on all 14 dates.
- 560 keys are estimable by both. `delta = REML - psych`: median 0.000000,
  mean 0.001218, maximum absolute 0.054096, correlation 0.999653.
- Disagreement counts: `|delta| > 0.01` on 21 keys, `|delta| > 0.05` on 1 key,
  `|delta| > 0.10` on 0 keys.
- 308 rows have a larger REML `n` than the psych complete-unit `n`: these are
  the rows where at least one unit has only one of the first two scans. The
  extra units explain the disagreements; the two estimators use the same
  first two scans and the same keys.

Largest disagreements:

| trait | date | psych | REML | delta | n psych | n REML |
|---|---|---|---|---|---|---|
| ndvi_bin1_percent | 2022-04-18 | 0.924986 | 0.979082 | 0.054096 | 222 | 225 |
| npci_bin4_percent | 2022-04-18 | 0.946824 | 0.993948 | 0.047125 | 222 | 225 |
| ndvi_bin2_percent | 2022-04-08 | 0.844382 | 0.886947 | 0.042565 | 215 | 216 |
| psri_bin4_percent | 2022-04-18 | 0.457049 | 0.496823 | 0.039774 | 222 | 225 |
| hue_bin4_percent | 2022-04-12 | 0.736468 | 0.772881 | 0.036413 | 224 | 225 |
| psri_average | 2022-04-18 | 0.961814 | 0.986370 | 0.024556 | 222 | 225 |
| psri_bin4_percent | 2022-04-20 | 0.904913 | 0.929413 | 0.024501 | 220 | 221 |
| ndvi_bin2_percent | 2022-04-18 | 0.894033 | 0.915729 | 0.021696 | 222 | 225 |
| ndvi_bin3_percent | 2022-03-28 | 0.499120 | 0.520628 | 0.021509 | 210 | 211 |
| greenness_bin2_percent | 2022-04-15 | 0.930047 | 0.949077 | 0.019031 | 218 | 219 |

REML fit status on those 560 estimable keys (point estimates all finite):
350 `ok` (bootstrap interval supported), 183 `singular` (point estimate kept,
bounds withheld), 27 `nonconverged` (point estimate kept, bounds withheld), and
56 `constant` (not estimable). Thus the real-data table should use `boot > 0`
only if an interval is needed; 210 of the 560 keys will still carry `NA`
bounds rather than an unsupported interval. This is the honest limit of a
two-scan random-scan model.

## Known-ICC CI coverage

`scripts/icc-unbalanced-compare.R` simulates 100 data sets from the same
two-way model with 20 units, 2 scans, 15% of second scans missing,
`var_unit = 0.5`, `var_scan = 0.2`, `var_resid = 0.3`, so true ICC = 0.5, and
100 parametric-bootstrap replicates per fit.

- Finite 95% intervals: 76/100 (24 fits were singular or non-converged and
  correctly returned `NA` bounds).
- Coverage of the true 0.5 among finite intervals: 0.87 (66/76); counting `NA`
  intervals as misses, 66/100.
- Median finite interval width: 0.611.

The percentile interval undercovers in this small unbalanced design; it is
reported rather than hidden. The fixture-scale design is not a coverage
guarantee.

## Exact commands

```sh
# New estimator and fixture tests
Rscript -e "testthat::test_file('tests/testthat/test-sf-repeatability-reml.R')"

# Existing S2 contract unchanged
Rscript -e "testthat::test_file('tests/testthat/test-sf-repeatability.R')"

# All comparison, status and coverage numbers above
Rscript scripts/icc-unbalanced-compare.R

# Repository gate
Rscript tests/testthat.R
```

## Test output

Targeted new file, 2026-12-08:

```text
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 29 ]
```

Existing S2 file, 2026-12-08:

```text
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 30 ]
```

Full suite, 2026-12-08:

```text
[ FAIL 0 | WARN 3 | SKIP 1 | PASS 322 ]
Duration: 28.2 s
```

The skip is `tmp/probe_blup_soy325.rds not present` in
`test-interface-blup-dr.R`; the three warnings are outside this task.

## Caveats

- The two-way random-scan model estimates a scan main effect from only two or
  three scans, so the scan variance often sits on the boundary; 183/560 NO3
  keys are singular and get no interval. A one-way unit model would avoid that
  boundary but would answer a different repeatability question.
- `n` counts units with any non-missing scan, not complete pairs; that is the
  intended unbalanced-design behaviour and the reason REML `n` can exceed
  psych `n`.
- The production comparison uses `boot = 0`; all REML bounds in that table are
  `NA`. Coverage comes from the separate simulation.
- `date` is still the calendar date of `timestamp_group`, and raw rows outside
  the processed unit × date keys remain excluded, same as S2.

# ADR-0004 — REML mixed-model ICC for unbalanced scans

## Status

Accepted. Decided 2026-12-08; recorded 2026-12-10.

## Context

`sf_repeatability()` reports ICC(2,1) through `psych::ICC()`, which needs a
complete plant × scan rectangle and therefore drops every plant that misses one
of the selected scans. Real screens are unbalanced: on `data/project_NO3`, 308
trait × date rows contain plants with an incomplete scan set, and the S2 table
silently loses them. The alternative estimator has to keep those plants, stay on
the same six-column contract so the two tables are comparable, and not invent a
confidence interval when the fit does not support one:

> ROADMAP.md: `## S-ICC-UNBALANCED — REML/bootstrap ICC on unbalanced scans (2026-12-08)`

## Decision

`R/sf_repeatability_reml.R` adds
`sf_repeatability_reml(project_dir, traits = NULL, out = NULL, scans = NULL,
boot = 100L, seed = 1L)`:

- Estimate per trait × date with `lme4::lmer(value ~ 1 + (1 | unit) + (1 | scan))`
  and report `ICC = var_unit / (var_unit + var_scan + var_resid)`. `scans = NULL`
  (default) uses every available scan, so a plant with at least one non-missing
  observation contributes instead of being dropped.
- Interval: percentile parametric bootstrap through `lme4::bootMer(
  type = "parametric", use.u = FALSE)` with the fixed `seed`, so a rerun on the
  same data is identical.
- A singular or non-converged fit, a failed bootstrap, or `boot = 0` leaves the
  bounds `NA`; no finite interval is fabricated. The point estimate is kept when
  only the interval is withheld, and the `diagnostics` attribute records the
  status (`ok`, `insufficient`, `insufficient_replication`, `constant`,
  `singular`, `nonconverged`, `bootstrap_failed`).
- Output is exactly the S2 six columns — `trait, date, ICC, lower, upper, n` —
  with `n` counting distinct units with at least one non-missing observation.
  `sf_repeatability()` itself is unchanged.

The decision is executed by `R/sf_repeatability_reml.R`
(`sf_repeatability_reml()`, `sf_repeatability_reml_icc()`) and guarded by
`tests/testthat/test-sf-repeatability-reml.R`: "REML counts every unit while
psych drops incomplete units" (fixture `tests/testthat/fixtures/icc-unbalanced/`,
8 units × 2 dates with 3-, 2- and 1-scan units), "REML is deterministic and
boot = 0 yields NA bounds", and "REML keeps the six-column contract on
data/project_NO3". The comparison is recorded in
`docs/metrics/s-icc-unbalanced-2026-12-08.md`.

## Consequences

- 560/560 NO3 keys are estimable by both estimators; `|REML - psych|` has
  median 0 and maximum 0.0541, with 21 keys above 0.01 and one above 0.05, so
  the two agree closely where both are defined.
- 308 rows gain the incomplete units under REML; fixture date 2 is `NA` for
  psych (`n = 2`) and finite with `n = 8` under REML, which is the measured
  proof that the new estimator keeps single-scan plants.
- The bootstrap interval is honest but not free: a 100-replicate known-ICC
  simulation gave 0.87 coverage on 76 finite intervals, so a user who needs
  tighter coverage raises `boot` and accepts the runtime.
- A singular fit is reported with a point estimate and `NA` bounds; consumers
  must not read that as "zero repeatability".
- `lme4` and its bootstrap become part of the reproducibility surface for this
  estimator (lme4 2.0.6, R 4.6.1 in the pinned environment), while S2's `psych`
  path stays as it was.

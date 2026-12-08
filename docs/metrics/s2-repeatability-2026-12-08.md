# S2 — repeatability (ICC) evidence, 2026-12-08

Task: `sf_repeatability()` — ICC per trait × date with a 95% CI.
Implementation commit: `55bfa0a` (`R/sf_repeatability.R`).
Run environment: R 4.5.0 (2025-04-11), psych 2.6.5.

## Estimator

ICC(2,1) — two-way random effects, absolute agreement, single rater — computed
by `psych::ICC()`. Rows are plant units and columns are repeated technical
scans, so the coefficient measures how consistently repeated scans rank and
agree on the same plants. The 95% CI is psych's F-based interval for ICC2
(`lower bound`, `upper bound` in `psych::ICC()$results`).

## Scope on `data/project_NO3`

- Traits: 44 configured (40 estimable, 4 constant: `greenness_bin5_percent`,
  `hue_bin5_percent`, `ndvi_bin5_percent`, `npci_bin5_percent`).
- Dates: 14 calendar dates, 2022-03-25 through 2022-04-20.
- Raters: the first `scans = 2` scans per plant × date by `timestamp`.
- Keys: only unit × date pairs retained in `project_NO3_merged_table.rds`; raw
  scans come from `project_NO3_raw_merged_table.rds`.
- Complete units per row: 210–224 (median 217, mean 216.9).
- Result: **616 rows**, one per trait × date: 560 estimable and 56 not
  estimable (4 constant traits × 14 dates); no duplicate keys.
- ICC range 0.0238–0.9942 (median 0.9213, IQR 0.7801–0.9654); all estimable
  ICC values and both bounds finite; no `lower > ICC` or `ICC > upper` rows.
- 14 rows have a negative lower bound; bounds are not truncated at zero.

## Output contract

Exactly `trait, date, ICC, lower, upper, n`, sorted by `trait` then `date`.

- `date`: `as.Date(timestamp_group)`, ISO `YYYY-MM-DD`.
- `n`: number of complete plant units used for that trait × date.
- CI rule: a row is emitted only when ICC, lower and upper are all finite and
  `lower <= ICC <= upper` holds in the source values. `out` writes the table as
  a TSV (`NA` literal).

## Not-estimable handling

Every configured trait × date in the filtered data keeps exactly one row. A key
is emitted with `NA` `ICC`, `lower` and `upper`, and `n` = complete units, when
any of these holds:

1. no non-missing scans on that date (row kept with `n = 0`);
2. fewer than two scans per unit (no rater dimension);
3. fewer than three complete units after dropping units missing a scan;
4. zero variance in the vector or zero variance in every scan column;
5. `psych::ICC()` errors;
6. the ICC2 row is absent or duplicated;
7. ICC or either CI bound is non-finite.

The six-column contract is unchanged; `NA` is the not-estimable marker. This
replaced the earlier omit-the-key behaviour on 2026-12-08 (see
`docs/metrics/roadmap-2026-12-08.md`).

## Unbalanced design

There is no committed unbalanced fixture; the path was checked ad hoc. Fixture:
two dates, six units × two scans on date 1 with one second scan removed (unit
U3 has one scan), and only two complete units on date 2. Result: one estimable
row for date 1 with `n = 5` (the incomplete unit is dropped) and a date-2 row
with `NA` bounds and `n = 2` (fewer than three complete units). This confirms
the complete-case/balanced subdesign rule above. Adding a committed test was
out of scope for this documentation-only change.

## Exact commands

```sh
# Production table for the project
Rscript -e 'source("R/sf_repeatability.R"); sf_repeatability("data/project_NO3", out = "results/tables/repeatability.tsv")'

# Targeted test
Rscript -e "testthat::test_file('tests/testthat/test-sf-repeatability.R')"

# Repository gate
Rscript tests/testthat.R
```

## Test output

Targeted test, 2026-12-08:

```text
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 20 ]
```

Full suite, 2026-12-08:

```text
[ FAIL 0 | WARN 3 | SKIP 1 | PASS 269 ]
Duration: 16.4 s
```

The skip is `tmp/probe_blup_soy325.rds not present` in
`test-interface-blup-dr.R`; the three warnings are outside S2 (targeted S2 run
reports none).

## Caveats

- ICC is a variance ratio: a low value can mean noisy scans or low between-plant
  variance, not necessarily poor instrument repeatability.
- Unbalanced data are reduced to the complete-unit subdesign; no REML/mixed
  model is fitted, so units missing a scan contribute no information.
- Only the first two scans (`scans = 2`) enter; later scans are ignored.
- psych's F-based interval assumes the two-way random-effects model and is wide
  with two raters; no bootstrap interval is produced.
- `date` is the calendar date of `timestamp_group`; raw rows outside the
  processed unit × date keys are excluded even if present in the raw table.

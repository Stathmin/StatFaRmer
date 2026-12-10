# SF-RE-VALIDATOR-DECIDE — the blocking validator is sourced and the drop/disable cases are tested (2026-12-10)

- Task: `SF-RE-VALIDATOR-DECIDE`, closing
  `CHORE-STATFARMER-20261210-DEAD-RE-VALIDATOR`.
- Repo: `StatFaRmer`; branch `chore/sf-re-validator-decide`, cut from `main`
  (`4d5f1b0`, `merge: chore/statfarmer-20261210 into main (steward)`).
- Run: 2026-12-10; single writer on the checkout.
- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`,
  the pin the repo check scripts use.
- Packages: `lme4` 2.0.6, `dplyr` 1.2.1, `car` 3.1-5, `broom` 1.0.13,
  `testthat` 3.3.2. `broom`, `car`, `carData`, `pbkrtest`, `quantreg`,
  `lubridate` and the `tidyverse` meta-package were installed into the pinned
  R library because `model_resolver.R` loads them and they were absent; no
  repository file outside this row's set changed for that.
- Model lane: deterministic statistics; no LLM, no LAYA service.

## Claim

`shiny/common/random_effects_validator.R` defined
`buildValidatedRandomEffects()` and `shiny/common/model_resolver.R` guarded the
call with `exists(..., mode = "function")`, but no loader sourced the module.
The guard was therefore always false and the resolver always used the direct
`(1|blocking)` fallback. The validation described in
`internal/statfarmer-feature-seams.md` was dead code.

## SOTA basis for the decision

2026 agricultural mixed-model practice models a design factor whose levels are
a sample from a population (blocks, tables, repeat groups) as **random**, so its
variance is partitioned and tested instead of absorbed into the residual; the
treatment set stays fixed. Chaka, Njuho, Piepho & Malela-Majika (2026,
*Journal of Agricultural Science* 164:e28,
doi:10.1017/S0021859626100653) set out that standard for factors with fixed and
random levels and state that partitioning the variability this way gives
"improved estimates and more reliable inference" and enables testing both fixed
and random effects.

That standard has a precondition that 2026 practice still enforces through the
parsimonious-random-effects rule (Bates, Kliegl, Vasishth & Baayen,
arXiv:1506.04967): a random term must be supported by the data. A term with too
few levels, too few observations per level, or almost all data in one level
cannot estimate a between-level variance; fitting it yields a singular or
uninterpretable model, so the term is dropped rather than kept. The validator
encodes exactly that support check:

- `< 3` levels: no variance among levels can be estimated;
- `95%+` of rows in one level: the factor is effectively a constant;
- `50%+` of levels with `< 3` observations: level variances are unstable.

The 2026 source fixes the random-vs-fixed rule, not a numeric level minimum;
the three thresholds above are the module's documented minimal-support
encoding, applied before fitting and independent of the response.

**Decision: option (a), source the module.** Deleting it would remove a
documented seam and keep the direct fallback, which contradicts the 2026
standard (every design block would be fitted unconditionally, including
unsupported ones). Wiring it restores the documented behaviour and makes the
guard true.

## Change

- `shiny/common/stats.R`: added `src('random_effects_validator.R')` to the
  module list, immediately before `src('model_resolver.R')`, so
  `buildValidatedRandomEffects()` exists when the resolver runs.
- `tests/testthat/test-random-effects-validator.R` (new): unit checks for the
  drop reasons (fewer than 3 levels, 50%+ tiny levels, 95%+ single level,
  `unit` always excluded) and two resolver checks on the same invalid blocking
  factor — auto mode does not return `lmer`; `force_method = "lmer"` still fits
  a random intercept (`.batch`).
- `internal/statfarmer-feature-seams.md` already described the validation as
  active, so it now matches the code and needed no edit.

## Measurement

```sh
/opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-random-effects-validator.R")'
```

```text
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 18 ]
```

```sh
grep -rn "random_effects_validator" shiny
```

```text
shiny/common/stats.R:20:    src('anova.R'); src('spline.R'); src('tukey.R'); src('assumptions.R'); src('random_effects_validator.R'); src('model_resolver.R')
```

The auto/forced split is the resolver branch that previously never ran:

- auto: the 11-level `dbscan_cluster` has 500 of 520 rows in one level, so
  `buildValidatedRandomEffects()` returns `NULL`, `use_lmer` is set `FALSE`,
  and the result is not `lmer` (`res$model` is the `aov` fit, reported as `lm`
  by the existing `inherits(model, "lm")` branch);
- forced: the same data with `force_method = "lmer"` keeps the fit, the empty
  random set is replaced by the synthetic `.batch` grouping factor, and
  `lme4::getME(model, "flist")` contains `.batch`.

```sh
/opt/R-4.6.1/bin/Rscript tests/testthat.R
```

```text
[ FAIL 0 | WARN 1 | SKIP 0 | PASS 549 ]
```

The `WARN 1` is the pre-existing suite warning (531 PASS before this row, 549
with the 18 new assertions); no test is skipped now that the packages
`model_resolver.R` loads are installed.

## Files

```text
 shiny/common/stats.R                                   | 2 +-
 tests/testthat/test-random-effects-validator.R         | new
 docs/metrics/sf-re-validator-decide-2026-12-10.md      | new
 ROADMAP.md                                             | row closed
```

`git diff --stat -- shiny` is one line (`stats.R`), as intended for option
(a); the other shipped files named by the row are the new test and this record.

## Limit

The validator is a support screen, not a variance-component test: it drops a
term before fitting and never restores one. A forced `lmer` may still be
singular if the remaining term is weak; the resolver keeps that model on
purpose and logs the singularity. The resolver's high-cardinality auto path
(`dbscan_cluster > 10`) also enables the spline branch, so "disable lmer"
means "no lmer/spline is fitted", which is why the auto test asserts
`model_type != "lmer"` rather than a specific fallback type.

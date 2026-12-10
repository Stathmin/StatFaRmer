# F-SF-BLUP-CONVERGENCE-2-A — the singular-RE guard as a permanent test (2026-12-10)

- Task: `F-SF-BLUP-CONVERGENCE-2-A` (finding from `F-SF-BLUP-CONVERGENCE-2`).
- Repo: `StatFaRmer`; branch `f-sf-blup-convergence-2-a`, cut from
  `origin/main` (`e3be040`, `merge: f-sf-blup-convergence-2 into main (steward)`).
- Run: 2026-12-10; single writer on the checkout.
- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`,
  matching the repo's pinned check scripts.
- Packages: `lme4` 2.0-6, `lmerTest` 3.2-1, `emmeans` 1.11.2-8,
  `estimability` 1.5.1, `numDeriv` 2016.8.1.1, `testthat` 3.3.2. No package
  added or upgraded.
- Model lane: deterministic statistics; no LLM, no LAYA service.

## Claim

`.sf_blup_boundary_fit()` must fire only on a zero-boundary residual variance
(`<= 1e-6` of the total) or a non-zero optimizer code. A random-effect
variance pinned at zero is not a failure: `project_NO3` keeps the
`lmerTest` Satterthwaite branch there. `F-SF-BLUP-CONVERGENCE-2` measured that
on the real table but left no test, because `scripts/verify_blup_convergence.R`
needs the `project_NO3` RDS. This row adds the missing fast guard.

## Delta

- `tests/testthat/test-blup-ranking.R`: two `test_that()` blocks and a local
  `.sf_zero_re_frame()` builder (13 new assertions). No R source changed.
- The frame is 72 rows: four identical replicate blocks over
  `expand.grid(.g = 1:6, k = 1:3)` with `set.seed(11)`. Identical blocks make
  the `(1|.rep)` variance unidentified, so the REML estimate is pinned at
  exactly 0 while the residual variance stays healthy — the `project_NO3`
  shape, without its data dependency.

## Command

```sh
/opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-blup-ranking.R")'
```

```
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 42 ]
```

Baseline on the same branch before this row was `PASS 29` (recorded in
`f-sf-blup-convergence-2-2026-12-10.md`); the 13 new assertions are the two
blocks below.

## Measured: synthetic trigger matrix

| case | RE variance | residual variance | residual / total | `isSingular()` | `opt` | helper | branch |
|---|---|---|---|---|---|---|---|
| zero RE only | `0` | `0.6481771` | `1.0000` | TRUE | 0 | FALSE | `fixed_genotype_lmer`, `df = 66` |
| residual boundary | `1.894808` | `2.284289e-13` | `1.2056e-13` | TRUE | 0 | TRUE | `fixed_genotype_lm` |
| optimizer failure | `0` | `0.6481771` | `1.0000` | TRUE | 1 (set) | TRUE | `fixed_genotype_lm` |
| plain `lm` | — | — | — | — | — | FALSE | not applicable |

Zero-RE case through `.sf_blup_dunnett(checks = "1")`: 5 contrast rows,
`dunnett_model = fixed_genotype_lmer`, `dunnett_note NULL`, 0 warnings,
`df = 66.000000` on every contrast, `SE = 0.3286784`, estimates
`0.1645 .. 2.1370`, `p` in `4.843e-07 .. 6.184e-01`. The lme4
`boundary (singular) fit` line is a message, not a warning, so it does not
enter the warning count. The `lm` df on this frame is 66 as well, so the test
keys on `dunnett_model` and `dunnett_note`, not on the df value alone.

## Re-measured: `project_NO3` (probe, unchanged)

```sh
/opt/R-4.6.1/bin/Rscript scripts/verify_blup_convergence.R
```

```
ALL CHECKS PASSED
```

| selection | model | warnings | `dunnett_message` | rows | df range |
|---|---|---|---|---|---|
| `time_values = 1:6` | `fixed_genotype_lmer` | 0 | `NULL` | 34 | `169.9961 .. 171.1799` |
| all merged clusters | `fixed_genotype_lmer` | 0 | `NULL` | 34 | `170.0203 .. 171.0796` |

| selection | repeat variance | residual variance | `isSingular()` | helper | Hessian eigenvalues |
|---|---|---|---|---|---|
| `time_values = 1:6` | 0 | 220.9902 | TRUE | FALSE | `7.1394e+01 5.4680e+01 3.0745e+00` |
| all merged clusters | 0 | 201.3043 | TRUE | FALSE | `1.9643e+02 6.5436e+01 3.3752e+00` |

The probe still prints `draft isSingular trigger: TRUE`, and the fixed-effects
`lm` on the same data has `df = 173`, so the narrowing is what preserves the
Satterthwaite branch (`F-SF-BLUP-CONVERGENCE-2` already established the two
df ranges are selection-dependent, not a trigger regression).

Mini fixture, same probe: residual variance `6.532584e-15` of total
`1.562643e-02` (`4.180e-13`), helper TRUE, shipped path
`fixed_genotype_lm`, 0 warnings, `df = 8`, `SE = 0.2357023`,
`p` in `1.467834e-08 .. 0.959091`; BLUP ranking `max(abs(BLUP - expected RDS)) = 0`,
levels and ranks identical.

## Acceptance

Met with a measured artefact. The zero-RE-only case now fails a test if the
trigger widens to `isSingular()`: `isSingular() == TRUE` and RE variance 0
with the residual variance intact give helper `FALSE` and
`fixed_genotype_lmer`; the residual-boundary, optimizer-failure and non-lmer
cases give `TRUE`, `TRUE`, `FALSE`. The real-data probe still ends
`ALL CHECKS PASSED` with `df 169.9961 .. 171.1799` on the orchestrator's
selection, and the targeted file is `PASS 42`.

## Skipped / risk

- Not run: full test entrypoint, `R CMD check`, `ci_gate`, `renv::restore()`;
  targeted file plus the read-only probe only, per the task lane.
- The synthetic frame tests the trigger's decision, not lme4's optimizer: a
  near-singular but non-zero variance surface that keeps `opt == 0` and a
  positive Hessian is still accepted, exactly as on `project_NO3`.
- The `opt != 0` branch is exercised by rewriting `optinfo$conv$opt` on a
  converged fit; a genuinely failing optimizer is hard to trigger
  deterministically on 72 rows.

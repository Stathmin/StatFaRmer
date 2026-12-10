# F-SF-BLUP-CONVERGENCE-2 — the boundary trigger ignores a harmless singular RE (2026-12-10)

- Task: `F-SF-BLUP-CONVERGENCE-2`.
- Repo: `StatFaRmer`; branch `f-sf-blup-convergence-2`, cut from
  `origin/main` (`7580ba7`, `merge: f-sf-blup-convergence into main (steward)`).
- Run: 2026-12-10; single writer on the checkout.
- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`,
  matching the repo's pinned check scripts.
- Packages: `lme4` 2.0-6, `lmerTest` 3.2-1, `emmeans` 1.11.2-8,
  `estimability` 1.5.1, `numDeriv` 2016.8.1.1, `testthat` 3.3.2. No package
  added or upgraded.
- Model lane: deterministic statistics; no LLM, no LAYA service.

## Claim

`fitBlupModels(checks = ...)` must keep the `lmer` + `lmerTest` Satterthwaite
path when the only anomaly is a random-effect variance pinned at zero.
`project_NO3` fits `(1|repeat)` with variance exactly 0, so
`lme4::isSingular()` is `TRUE`, but the variance-parameter Hessian is positive
and `lmerTest` emits no warning. Triggering the fixed-effects fallback on
`isSingular()` would throw away valid Satterthwaite df (`169.9961 .. 171.1799`)
and replace them with the `lm` df (`173`). The shipped trigger
`.sf_blup_boundary_fit()` instead fires only when the residual variance is
`<= 1e-6` of the total or `optinfo$conv$opt != 0`.

## Command

```sh
/opt/R-4.6.1/bin/Rscript scripts/verify_blup_convergence.R
```

The script was extended for this task (Hessian eigenvalues, the hypothetical
`isSingular()` trigger, and the `time_values = 1:6` selection). It ends with
`ALL CHECKS PASSED`; every number below is a `stopifnot()`-guarded print from
that run.

## Measured: `project_NO3`

The table is `data/project_NO3/project_NO3_merged_table.rds`, trait
`height_mm`, clusters collapsed with `metrics = c("mean","auc","peak")`,
`checks = "Afina"`. The Dunnett fit is
`.y ~ .g + .trt + (1|.rep) + (1|.tab)`; `(1|repeat)` is zero in both
selections.

| selection | model | warnings | `dunnett_message` | rows | df range |
|---|---|---|---|---|---|
| all merged clusters | `fixed_genotype_lmer` | 0 | `NULL` | 34 | `170.0203 .. 171.0796` |
| `time_values = 1:6` | `fixed_genotype_lmer` | 0 | `NULL` | 34 | `169.9961 .. 171.1799` |

`time_values = 1:6` matches only `dbscan_cluster = 4` in this table (the
orchestrator's selection); all merged clusters is the committed F-1 probe. The
two ranges differ by selection, not by trigger behaviour.

Fit diagnostics on the same models:

| selection | residual variance | repeat variance | residual / total | singular | converged | `.sf_blup_boundary_fit()` |
|---|---|---|---|---|---|---|
| all merged clusters | 201.3043 | 0.0000 | `8.796e-01` | TRUE | TRUE | FALSE |
| `time_values = 1:6` | 220.9902 | 0.0000 | `8.932e-01` | TRUE | TRUE | FALSE |

`lmerTest` variance-parameter Hessian, measured with
`numDeriv::hessian(lmerTest:::devfun_vp, lmerTest:::getVarPar(fit), ...)` at the
fitted optimum:

| selection | Hessian eigenvalues | min |
|---|---|---|
| all merged clusters | `1.9643e+02  6.5436e+01  3.3752e+00` | `+3.3752` |
| `time_values = 1:6` | `7.1394e+01  5.4680e+01  3.0745e+00` | `+3.0745` |

All eigenvalues are positive, so `as_lmerModLT()` takes no negative-eigenvalue
branch and emits no `Model failed to converge` warning. This is why the
Satterthwaite df exists despite the zero repeat variance.

## The discarded draft trigger

The earlier draft returned `TRUE` from `isSingular(fit)`. On both selections
that draft evaluates `TRUE` (the script prints
`draft isSingular trigger: TRUE`), while the shipped helper evaluates `FALSE`.
The fixed-effects `lm` on the same data (`n = 210`, 35 cultivars, 3 treatments)
has `df = 173` for every contrast. Firing the draft would therefore have
reported `df = 173` instead of the measured `169.9961 .. 171.1799`, and would
have dropped the `(1|.tab)` / `(1|.rep)` structure for no statistical reason.

The residual-variance guard is what separates the two cases: `201.30 / 229.0`
and `220.99 / 247.4` are far from `1e-6`, whereas the mini fixture's residual
variance is `6.532584e-15` of total `1.562643e-02` (`4.18e-13`).

## Mini-fixture guard

The degenerate `plant_curve_mini` fixture still takes the fallback: shipped
path returns `fixed_genotype_lm`, 0 warnings, `df = 8`,
`SE = 0.2357023`, `p` in `2.85e-05 .. 1.47e-08`, and a populated
`dunnett_message`. The BLUP ranking table is unchanged:
`max(abs(BLUP − expected RDS)) = 0`, levels and ranks identical. So narrowing
the trigger did not re-open the `df = 0` bug it was written for.

## Targeted test

```sh
/opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-blup-ranking.R")'
```

```
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 29 ]
```

No R source and no test changed; only the probe script was extended.

## Acceptance

Met with a measured artefact. `project_NO3` keeps
`fixed_genotype_lmer`, 0 warnings, `dunnett_message NULL`, 34 rows and
`df 169.9961 .. 171.1799` on the orchestrator's selection (all clusters:
`170.0203 .. 171.0796`); `isSingular()` is `TRUE` but the Hessian is positive
(min eigenvalue `+3.0745` / `+3.3752`), so Satterthwaite inference is valid.
The hypothetical `isSingular()` trigger would fire and give `lm df = 173`,
which the shipped narrow trigger avoids. The mini fixture still falls back to
`lm` with 0 warnings, and the targeted test file is `PASS 29`.

## Skipped / risk

- Not run: full test entrypoint, `R CMD check`, `ci_gate`, `renv::restore()`;
  targeted file plus the probe only, per the task lane.
- The `1:6` selection is not "six clusters": only cluster 4 exists among
  `1:6` in the merged table. It is kept because it is the orchestrator's
  quoted selection; the all-cluster probe is the broader guard.
- The fallback still cannot detect a non-zero but ill-conditioned variance
  surface that leaves `opt == 0` and a positive Hessian; `project_NO3` shows a
  singular RE alone is handled correctly there.

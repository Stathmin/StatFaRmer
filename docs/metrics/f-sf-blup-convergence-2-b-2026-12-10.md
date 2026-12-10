# F-SF-BLUP-CONVERGENCE-2-B — the quoted project_NO3 df range is selection-dependent (2026-12-10)

- Task: `F-SF-BLUP-CONVERGENCE-2-B`.
- Repo: `StatFaRmer`; branch `f-sf-blup-convergence-2-b`, cut from
  `origin/main` (`57a8e6d`, `merge: f-sf-blup-convergence-2-a into main
  (steward)`).
- Run: 2026-12-10; single writer on the checkout.
- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`,
  matching the repo's pinned check scripts.
- Packages: `lme4` 2.0-6, `lmerTest` 3.2-1, `emmeans` 1.11.2-8,
  `estimability` 1.5.1, `numDeriv` 2016.8.1.1, `testthat` 3.3.2. No package
  added or upgraded.
- Model lane: deterministic statistics; no LLM, no LAYA service.

## Claim

The `project_NO3` df range `169.9961 .. 171.1799` quoted by
`SF-BLUP-CONVERGENCE` / `F-SF-BLUP-CONVERGENCE-2` is not the range of the whole
merged table. It belongs to `time_values = 1:6`, which intersects the table's
`dbscan_cluster` values in exactly one cluster (`4`). All merged clusters give
`170.0203 .. 171.0796`. Both selections keep `fixed_genotype_lmer`, 0 warnings,
a `NULL` `dunnett_message` and 34 contrast rows, so the difference is the time
selection, not a boundary-trigger regression.

## Command

```sh
/opt/R-4.6.1/bin/Rscript scripts/verify_blup_convergence.R
```

Sections 5 and 6 of that script print and `stopifnot()`-guard both ranges. The
run ends with `ALL CHECKS PASSED`.

## Table

`data/project_NO3/project_NO3_merged_table.rds`, trait `height_mm`, clusters
collapsed with `metrics = c("mean","auc","peak")`, `checks = "Afina"`. The
Dunnett fit is `.y ~ .g + .trt + (1|.rep) + (1|.tab)`; `(1|repeat)` is zero in
both selections.

The table has 18 non-NA clusters: `4,7,14,16,20,21,22,24,25,26,27,28,29,30,31,32,33,34`
(3915 rows). `time_values = 1:6` matches only `4`.

| selection | matched clusters | model | warnings | `dunnett_message` | rows | df range |
|---|---|---|---|---|---|---|
| all merged clusters | 18 clusters, `4..34` | `fixed_genotype_lmer` | 0 | `NULL` | 34 | `170.0203 .. 171.0796` |
| `time_values = 1:6` | `4` | `fixed_genotype_lmer` | 0 | `NULL` | 34 | `169.9961 .. 171.1799` |

## Fit diagnostics (all-cluster selection)

Printed by section 5 on the same run:

- residual variance `201.3043`; repeat variance `0.0000`.
- `isSingular() == TRUE`, `converged == TRUE`.
- `.sf_blup_boundary_fit() == FALSE` (the residual variance is far from the
  `1e-6` of total boundary).
- lmerTest variance-parameter Hessian eigenvalues
  `1.9643e+02 6.5436e+01 3.3752e+00`, min `+3.3752`, so Satterthwaite df is
  finite and no convergence warning is emitted.
- The discarded `isSingular()`-only trigger would still be `TRUE` here and
  would report `lm` `df = 173` instead.

The `time_values = 1:6` fit also stays on the lmer branch with 0 warnings and
the same 34 rows; `F-SF-BLUP-CONVERGENCE-2` measured its residual variance at
`220.9902`.

## Guard change

`scripts/verify_blup_convergence.R` already printed both ranges. This task
tightened the assertions so the claim is executable:

- Section 5 now pins the all-cluster range exactly
  (`abs(min(df) - 170.0203) < 1e-3`, `abs(max(df) - 171.0796) < 1e-3`)
  instead of only `169 < df < 173`.
- Section 6 asserts `intersect(clusters, 1:6)` is exactly `4` before pinning
  `169.9961 .. 171.1799`.
- No R source and no test changed.

## Skipped / risk

- Not run: full test entrypoint, `R CMD check`, `ci_gate`, `renv::restore()`;
  the read-only probe only, per the task lane.
- The exact ranges are tied to this committed table and to
  `metrics = c("mean","auc","peak")`; a different collapse changes the fit and
  would (correctly) fail the new constants with a clear message rather than
  drift silently.

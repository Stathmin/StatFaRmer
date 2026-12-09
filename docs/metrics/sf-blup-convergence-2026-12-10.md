# SF-BLUP-CONVERGENCE — no non-converged lmer on the checks path (2026-12-10)

- Task: `SF-BLUP-CONVERGENCE`.
- Repo: `StatFaRmer`; branch `f-sf-blup-convergence`, cut from `origin/main`
  (`5f80bd8`, `merge: f-sf-blup-soy325-02 into main (steward)`).
- Run: 2026-12-10; single writer on the checkout.
- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`,
  matching the repo's pinned check scripts.
- Packages: `lme4` 2.0-6, `lmerTest` 3.2-1, `emmeans` 1.11.2-8,
  `estimability` 1.5.1, `testthat` 3.3.2. No package added or upgraded.
- Model lane: deterministic statistics; no LLM, no LAYA service.

## Claim

`fitBlupModels(data, checks = "cvA")` fits the Dunnett contrast on a secondary
genotype-fixed LMM in `.sf_blup_dunnett()`
(`shiny/common/blup_ranking.R`). On the 4-cultivar `plant_curve_mini` fixture
that fit has residual variance `5.998858e-15` (the cultivar means are exact),
so the variance partition is on the zero boundary. `emmeans`' requested
`lmer.df = "satterthwaite"` then routes the contrast through
`lmerTest::calcSatterth()` → `as_lmerModLmerTest()` → `as_lmerModLT()`, whose
numDeriv Hessian of the variance-parameter deviance has a negative eigenvalue
(`-1.4e-05`). `lmerTest` warns three times (once per contrast row), the df
collapses to 0, and `meta$dunnett_message` stayed `NULL`, so the returned frame
looked trustworthy.

## Baseline (before the change)

Targeted file, `origin/main` `5f80bd8`:

```sh
/opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-blup-ranking.R")'
```

```
[ FAIL 0 | WARN 3 | SKIP 0 | PASS 27 ]
```

All three warnings are `Model failed to converge with 1 negative eigenvalue:
-1.4e-05`, attributed to `fitBlupModels()` at `test-blup-ranking.R:92:3`
through `.sf_blup_dunnett()` → `as.data.frame(ctr)` →
`lmerTest::calcSatterth()`. The same fixture yielded:

```
success: TRUE
dunnett_message: NULL
contrast  estimate       SE df t.ratio p.value
cvB - cvA        2 6.6e-08  0 30306314  0.9591
cvC - cvA        4 6.8e-08  0 58802887  0.9591
cvD - cvA        6 6.8e-08  0 88204331  0.9591
```

Full entrypoint baseline:

```
[ FAIL 0 | WARN 4 | SKIP 1 | PASS 443 ]  EXIT=0
```

`Model failed to converge` appears 3 times in that output. The fourth warning
is the pre-existing X11 warning in `test-sf-qc-report.R`, unrelated.

## SOTA decision (2026)

For a contrast model whose variance component sits on the boundary, the
current guidance is to simplify the random structure rather than to keep a
non-converged fit or to trust its Wald/Satterthwaite output:

- Bolker et al., *GLMM FAQ*, section "Singular fits" (revision 2026-12-09):
  "If a variance component is zero, dropping it from the model will have no
  effect on any of the estimated quantities"; the page also cites
  Matuschek et al. (2017) and Bates et al. (2015) as recommending model
  simplification, and notes that "Wald statistics and likelihood ratio tests
  may be inappropriate" for singular fits (`?lme4::isSingular`).
- Bates, Kliegl, Vasishth & Baayen (2015, v2 2018), *Parsimonious Mixed
  Models*, arXiv:1506.04967: failure to converge "typically is not due to a
  suboptimal estimation algorithm, but is a consequence of attempting to fit a
  model that is too complex to be properly supported by the data"; the paper
  provides diagnostics and guides model simplification.
- Matuschek, Kliegl, Vasishth, Baayen & Bates (2017), *Balancing Type I error
  and power in linear mixed models*, J. Memory and Language 94:305–315:
  parsimonious random structure when the maximal one is singular.
- Kuznetsova, Brockhoff & Christensen (2017), *lmerTest Package: Tests in
  Linear Mixed Effects Models*, J. Stat. Softw. 82(13): the Satterthwaite df
  is derived from the fitted variance-covariance parameters, so it is not
  defined at a zero boundary; on this fixture it returns `df = 0`.

Chosen behaviour: keep the BLUP fit and its ranking table unchanged; when the
Dunnett fit's variance component is on the zero boundary (or the optimizer did
not converge), refit the same fixed part as a fixed-effects `lm` and record the
fallback in `meta$dunnett_message`. This is the "fall back to a fixed-effects
`lm` for the Dunnett contrast" branch of the task. Rejected alternatives:
`success = FALSE` would discard a valid ranking table for a contrast-only
problem; asymptotic df would hide the boundary and report `z` p-values from the
same `6.6e-08` SE.

## Change

`shiny/common/blup_ranking.R`:

- New `.sf_blup_boundary_fit()` returns `TRUE` when `fit@optinfo$conv$opt != 0`
  or the residual variance is `<= 1e-6 *` the total variance. A merely singular
  random effect (theta zero, as on `project_NO3`) is deliberately not treated
  as a failure, because `lmerTest` handles it without a warning — that was
  verified, see below.
- `.sf_blup_dunnett()` keeps the fixed RHS separately, fits the LMM as before,
  and on a boundary fit refits `lm(.y ~ .g [+ .trt])` (RE terms dropped). The
  frame carries `dunnett_model` (`fixed_genotype_lmer` or
  `fixed_genotype_lm`) and `dunnett_note`.
- `fitBlupModels()` copies the note to `meta$dunnett_message` and adds
  `meta$dunnett_model`. `meta$success` stays `TRUE`: the ranking fit succeeded;
  the contrast caveat is now explicit.
- The BLUP formula and fit are untouched.

`tests/testthat/test-blup-ranking.R`:

- The checks test now wraps the call in `expect_no_warning()`, asserts the
  `fixed_genotype_lm` fallback model and asserts the populated
  `meta$dunnett_message`; it no longer asserts `expect_null(dunnett_message)`.

## After: `plant_curve_mini` fixture

```sh
/opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-blup-ranking.R")'
```

```
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 29 ]
```

Probe:

```
success: TRUE
dunnett_model: fixed_genotype_lm
dunnett_formula: .y ~ .g
dunnett_message: Dunnett fit: residual variance at the zero boundary (or fit
not converged); fell back to fixed-effects lm without the random terms, so
Satterthwaite df was not used.

contrast  estimate        SE df t.ratio p.value
cvB - cvA 2.000000 0.2357023  8   8.485  <.0001
cvC - cvA 4.166667 0.2357023  8  17.678  <.0001
cvD - cvA 6.166667 0.2357023  8  26.163  <.0001
```

The fallback drops the boundary random term, so on this unbalanced synthetic
fixture (`cvC`/`cvD` appear only in `repeat = 2`) their means are no longer
adjusted for the 0.5 repeat effect and move from 4/6 to 4.1667/6.1667. That is
the cost of an identified error term; the previous frame was not a usable
alternative (`df = 0`, `p = 0.9591` for `t ≈ 3e7`).

The ranking fit is separate and unchanged: `max(abs(blup − expected_rds)) = 0`
against `tests/testthat/fixtures/blup_geno_mini.expected.rds`, and the
`genotype_table matches committed expected RDS` test still passes.

## After: `project_NO3` (non-degenerate, singular RE that is safe)

Probe: `project_NO3_merged_table.rds`, trait `height_mm`, clusters 1–6,
`metrics = "mean"`, `checks = "Afina"`.

```
success: TRUE  model: fixed_genotype_lmer  warnings: 0
dunnett_message: NULL
rows: 34  df range: 169.9961 .. 171.1799
```

`(1|repeat)` is exactly zero here, so the fit is singular, but `lmerTest`'s
variance-parameter Hessian is positive and Satterthwaite df is finite; the
fallback must not fire, and it does not. This is the guard against a
too-broad singularity trigger (an earlier draft used `isSingular()` and
wrongly moved this probe to `lm`, `df = 173`).

## Full suite

Before:

```
[ FAIL 0 | WARN 4 | SKIP 1 | PASS 443 ]  EXIT=0
Model failed to converge: 3 occurrences
```

After (final run):

```
[ FAIL 0 | WARN 1 | SKIP 1 | PASS 445 ]  EXIT=0
Model failed to converge: 0 occurrences
```

The only remaining warning is the unrelated X11 warning in
`test-sf-qc-report.R`; the warning count therefore goes `4 → 1`, and all
three `Model failed to converge` lines are gone. The pass count rises by 2
from the two new explicit assertions.

## Implication for the 326-cultivar screen

On the real 325/326-cultivar screen the Dunnett model keeps the LMM branch
(`project_NO3`: `df ≈ 170`, 0 warnings); the fallback is inert unless the
residual variance collapses or the optimizer fails, and when it does fire the
Dunnett table now carries an explicit `dunnett_message` instead of a
clean-looking frame with `df = 0`.

## Acceptance

Met: targeted file is `FAIL 0 | WARN 0 | SKIP 0 | PASS 29`, the same test
asserts `expect_no_warning()` plus the fallback model and message; the full
entrypoint exits 0 (`FAIL 0 | WARN 1 | SKIP 1 | PASS 445`) with no
`Model failed to converge`; the report records before/after counts, the SOTA
sources, the mini-fixture result and the 326-cultivar implication.

## Skipped / risk

- The fallback model drops the repeat block on the synthetic fixture, so two
  Dunnett estimates move by 0.167. The BLUP ranking table is bit-identical.
- Not run: `R CMD check`, `ci_gate`, `renv::restore()`; targeted tests plus the
  suite entrypoint only, per the task lane.
- A boundary that is not residual-zero and not an optimizer failure (e.g. a
  positive-definite Hessian with a non-singular but ill-conditioned variance
  surface) would still go through `lmerTest`; `project_NO3` shows that a
  singular RE alone is handled correctly there.

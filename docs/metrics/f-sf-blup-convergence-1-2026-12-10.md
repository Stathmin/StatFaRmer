# F-SF-BLUP-CONVERGENCE-1 — the Dunnett fallback reproduces; two quoted figures are imprecise (2026-12-10)

- Task: `F-SF-BLUP-CONVERGENCE-1`, orchestrator finding from `SF-BLUP-CONVERGENCE`.
- Repo: `StatFaRmer`; branch `f-sf-blup-convergence`, cut from `origin/main`
  (`5f80bd8`, `merge: f-sf-blup-soy325-02 into main (steward)`).
- Commits on the branch: `17577e8` (the fix from `SF-BLUP-CONVERGENCE`),
  `4b13c27` (this row: roadmap section + probe script), this artefact (second
  commit of this row).
- Run: 2026-12-10; single writer on the checkout.
- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`,
  matching the repo's pinned check scripts.
- Packages: `lme4` 2.0.6, `lmerTest` 3.2.1, `emmeans` 1.11.2.8,
  `estimability` 1.5.1. No package added or upgraded.
- Model lane: deterministic statistics; no LLM, no LAYA service.

## Claim

`fitBlupModels(data, checks = "cvA")` used to return a Dunnett frame from a
non-converged `lmer` on the `plant_curve_mini` fixture: three `Model failed to
converge with 1 negative eigenvalue: -1.4e-05` warnings, Satterthwaite
`df ≈ 0`, and `meta$dunnett_message = NULL`. The fix detects a zero-boundary
residual variance (or `optinfo$conv$opt != 0`), refits the same fixed part as
`lm`, and records `fixed_genotype_lm` plus a message. This row re-measures the
whole claim with one committed command; no R source and no test changed.

## Command

```sh
/opt/R-4.6.1/bin/Rscript scripts/verify_blup_convergence.R
```

Output (repo root, 3.9 s):

```text
R version 4.6.1 (2026-06-24)
  lme4         2.0.6
  lmerTest     3.2.1
  emmeans      1.11.2.8
  estimability 1.5.1

== mini fixture: boundary Dunnett fit ==
residual variance      : 6.532583968e-15
total variance         : 1.562643235e-02
residual / total       : 4.180e-13
optimizer code         : 0
.sf_blup_boundary_fit  : TRUE

== pre-fix path: emmeans + lmerTest Satterthwaite on the same lmer ==
   contrast estimate           SE          df  t.ratio  p.value
1 cvB - cvA        2 6.599285e-08 0.001986181 30306314 0.959091
2 cvC - cvA        4 6.802387e-08 0.001986181 58802887 0.959091
3 cvD - cvA        6 6.802387e-08 0.001986181 88204331 0.959091
warnings: 3
  Model failed to converge with 1 negative eigenvalue: -1.4e-05
  Model failed to converge with 1 negative eigenvalue: -1.4e-05
  Model failed to converge with 1 negative eigenvalue: -1.4e-05

== shipped path: fitBlupModels(checks = 'cvA') ==
warnings               : 0
success                : TRUE
dunnett_model          : fixed_genotype_lm
dunnett_formula        : .y ~ .g
dunnett_message        : Dunnett fit: residual variance at the zero boundary (or fit not converged); fell back to fixed-effects lm without the random terms, so Satterthwaite df was not used.
   contrast estimate        SE df   t.ratio      p.value
1 cvB - cvA 2.000000 0.2357023  8  8.485281 2.851115e-05
2 cvC - cvA 4.166667 0.2357023  8 17.677670 1.608348e-07
3 cvD - cvA 6.166667 0.2357023  8 26.162951 1.467834e-08

== BLUP ranking invariance ==
max(abs(BLUP - expected RDS)): 0.000e+00
levels identical       : TRUE
ranks identical        : TRUE

== project_NO3: singular RE, positive Hessian, lmer branch ==
warnings               : 0
dunnett_model          : fixed_genotype_lmer
dunnett_message        : NULL
singular / converged   : TRUE / TRUE
contrast rows          : 34
df range               : 170.0203 .. 171.0796
residual variance      : 201.3043
repeat variance        : 0.0000
isSingular             : TRUE
.sf_blup_boundary_fit  : FALSE

ALL CHECKS PASSED
```

The script asserts each number with `stopifnot()` and exits non-zero if the
behaviour or the BLUP ranking changes.

## What it confirms

### 1. The boundary trigger fires on the mini fixture

The Dunnett frame is fitted as
`.y ~ .g + (1|.rep) + (1|.tab)` on 12 collapsed plants (4 cultivars, 3 tables,
2 repeats). The residual variance is `6.532584e-15` of a total
`1.562643e-02` — ratio `4.18e-13`, far below the `1e-6` threshold — and the
optimizer code is 0, so `.sf_blup_boundary_fit()` returns `TRUE`. The table
random effect is effectively zero as well (`6.26e-23`), so the variance
partition is unidentified.

### 2. The pre-fix path is still broken if the lmer is kept

Running `emmeans(..., lmer.df = "satterthwaite")` and
`as.data.frame(contrast(...))` on that fitted lmer reproduces the finding
exactly: three `Model failed to converge with 1 negative eigenvalue: -1.4e-05`
warnings; `df = 0.001986181` (prints as `0`), `t = 30306314` and
`p = 0.959091`. The warning is signalled from the `as.data.frame()` conversion,
not from `contrast()` itself — which is why a bare `expect_no_warning()` around
a frame that is never converted would miss it.

### 3. The shipped path replaces it with an explicit `lm`

`fitBlupModels(..., checks = "cvA")` now emits 0 warnings, returns
`meta$dunnett_model = "fixed_genotype_lm"`, a populated
`meta$dunnett_message`, and a frame with `df = 8`, `SE = 0.2357023`,
`p = 2.85e-05 / 1.61e-07 / 1.47e-08`. `meta$success` stays `TRUE`; the
message is the caveat.

### 4. The BLUP ranking fit is untouched

`max(abs(genotype_table$blup − expected RDS)) = 0`, and the level and rank
vectors are identical to `tests/testthat/fixtures/blup_geno_mini.expected.rds`.
The fallback is confined to the Dunnett frame.

### 5. A singular-but-safe real fit does not trigger the fallback

On `data/project_NO3/project_NO3_merged_table.rds` (all 18 merged clusters,
trait `height_mm`, `metrics = "mean"`, `checks = "Afina"`), the Dunnett fit
stays `fixed_genotype_lmer`: 0 warnings, `dunnett_message = NULL`, 34 contrast
rows, `df 170.0203 .. 171.0796`. The fit is singular (`(1|repeat)` variance
exactly 0) but the residual variance is `201.3043`, so
`.sf_blup_boundary_fit()` is `FALSE` and `lmerTest` handles it. This is the
guard against triggering on `isSingular()` alone.

## Targeted test

```sh
/opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-blup-ranking.R")'
```

```
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 29 ]
```

Matches the parent row's `FAIL 0 | WARN 0 | SKIP 0 | PASS 29`. `lme4` prints
`boundary (singular) fit` as a message (not a warning); it does not affect the
warning count.

## Evidence discrepancies

The behavioural claims hold, but two figures in `SF-BLUP-CONVERGENCE` are not
reproducible as written:

- **Residual variance.** The parent row quotes `5.998858e-15`. That value is
  the residual variance of the `.y ~ .g + (1|.rep)` fit (no table RE), which
  this probe reproduces bit-for-bit (`5.998857686e-15`). The shipped Dunnett
  formula on the same frame includes `(1|.tab)`, so the model the helper
  actually fits has residual variance `6.532583968e-15`. Both are on the zero
  boundary; the decision is unaffected, but the quoted number belongs to a
  model the code does not fit.
- **`project_NO3` df range.** The parent row quotes
  `169.9961 .. 171.1799` without a committed probe. With every merged cluster
  the range is `170.0203 .. 171.0796`; the first six selected times give
  `170.0035 .. 170.6852`, and the raw merged table over clusters 1–6 gives
  `169.8612 .. 172.9995`. The range is selection-dependent, so it cannot be
  treated as a fixed evidence value. The qualitative claim — lmer branch,
  finite Satterthwaite df near 170, message `NULL`, 0 warnings — reproduces in
  all variants.

Neither discrepancy changes the fix. The committed script is now the source of
truth for the reproducible numbers.

## Acceptance

Met: the finding's core claim reproduces with a committed one-command probe —
the boundary trigger fires, the pre-fix frame has three convergence warnings
and `df ≈ 0` with `meta$dunnett_message = NULL`, the shipped path returns
`fixed_genotype_lm` with `df = 8`, `SE = 0.2357023`, `p < .0001` and a
populated message, the BLUP table is bit-identical, and a singular-but-safe
real fit keeps the lmer branch. The targeted test file is
`FAIL 0 | WARN 0 | SKIP 0 | PASS 29`. The two imprecise evidence figures are
recorded above.

## Skipped / risk

- Not run: full suite entrypoint, `R CMD check`, `ci_gate`, `renv::restore()`;
  targeted file plus the probe only, per the task lane. The parent row's
  full-suite counts (`WARN 4 → 1`, `PASS 443 → 445`, exit 0) are not re-run
  here.
- The fallback still drops the repeat block on the degenerate fixture, so two
  Dunnett estimates move (4 → 4.1667, 6 → 6.1667) while the ranking table does
  not. That is the documented cost of an identified error term.
- `p = 0.9591` is an artefact of the old `df ≈ 0` frame; it is quoted here only
  as evidence of the pre-fix failure, not as a usable result.

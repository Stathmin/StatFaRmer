# F-ENV-EMMEANS-MISSING-02 — lmerTest 3.2-1 pinned; Satterthwaite df computed (2026-12-10)

- Task: `F-ENV-EMMEANS-MISSING-02`, orchestrator finding from `ENV-EMMEANS-MISSING`.
- Repo: `StatFaRmer`; branch `env/emmeans-missing-02`, cut from `origin/main`
  (`fcb958e`, `merge: env/emmeans-missing-01 into main (steward)`).
- Commits: `1f03a27` (roadmap row), this artefact (same branch).
- Run: 2026-12-10; single writer on the checkout.
- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`,
  matching the pin the check scripts for this repo use.
- Packages: `lmerTest` 3.2-1 (new), `emmeans` 1.11.2-8, `lme4` 2.0-6,
  `reformulas` 0.4-4, `numDeriv` 2016.8-1.1, `MASS` 7.3-66,
  `ggplot2` 4.0-3, `pbkrtest` 0.5.5 — all from
  `/opt/R-4.6.1/lib/R/library` only.
- Model lane: deterministic statistics; no LLM, no LAYA service.

## Claim

`shiny/common/blup_ranking.R` requests `lmer.df = "satterthwaite"` at two
`emmeans::emmeans()` calls (the treatment table at line 451 and the Dunnett
FE model at line 190). Without `lmerTest`, `emmeans` ignored the request,
printed `Cannot use mode = "satterthwaite" because *lmerTest* package is not
installed` and returned asymptotic `df = Inf`, so the contrast ran with
asymptotic inference. This row installs `lmerTest` at a pinned version and
measures the same probe before and after.

## Baseline (before the install)

```sh
/opt/R-4.6.1/bin/Rscript /tmp/opencode/probe_emmeans.R
```

```
boundary (singular) fit: see help('isSingular')
boundary (singular) fit: see help('isSingular')
Cannot use mode = "satterthwaite" because *lmerTest* package is not installed
success: TRUE
dunnett_message: NULL (assertion expect_null holds)
class: summary_emm data.frame  rows: 3  cols: contrast,estimate,SE,df,z.ratio,p.value
 contrast  estimate           SE  df      z.ratio p.value
 cvB - cvA        2 6.599285e-08 Inf 30306314.000  <.0001
 cvC - cvA        4 6.802387e-08 Inf 58802887.000  <.0001
 cvD - cvA        6 6.802387e-08 Inf 88204331.000  <.0001

Degrees-of-freedom method: asymptotic
P value adjustment: fdr method for 3 tests
p-col match: TRUE
emmeans: 1.11.2.8  estimability: 1.5.1  mvtnorm: 1.3.3
```

The probe is `plant_curve_mini.rds` → `collapsePlantsBySelectedTimes()` →
`fitBlupModels(trait = "mean", apply_spatial = FALSE, checks = "cvA")`.

## Install and pin

`lmerTest` 3.2-1 (CRAN-current on the run date; packaged 2026-03-05) was
installed into the pinned interpreter from the CRAN source tarball:

```sh
cd /tmp/opencode
curl -fsSLO https://cloud.r-project.org/src/contrib/lmerTest_3.2-1.tar.gz
/opt/R-4.6.1/bin/Rscript -e 'install.packages("lmerTest_3.2-1.tar.gz",
  repos = NULL, type = "source", lib = "/opt/R-4.6.1/lib/R/library")'
```

```
* installing *source* package ‘lmerTest’ ...
** this is package ‘lmerTest’ version ‘3.2-1’
** package ‘lmerTest’ successfully unpacked and MD5 sums checked
** using staged installation
** R
** data
*** moving datasets to lazyload DB
** inst
** byte-compile and prepare package for lazy loading
** help
*** installing help indices
** building package indices
** testing if installed package can be loaded from temporary location
** testing if installed package can be loaded from final location
** testing if installed package keeps a record of temporary installation path
* DONE (lmerTest)
```

Its declared dependencies are all already in the pinned library:
`Depends: R (>= 3.2.5), lme4 (>= 1.1-10), stats, methods`;
`Imports: numDeriv, MASS, ggplot2, reformulas`; `Suggests: pbkrtest`.
`emmeans` 1.11.2-8 itself lists `lmerTest (>= 2.0.32)` under `Suggests`.

Pinned with a targeted `renv.lock` record (no full snapshot, so the existing
lockfile stays byte-identical apart from the new record):

```sh
/opt/R-4.6.1/bin/Rscript -e 'renv::record(list(lmerTest = list(
  Package = "lmerTest", Version = "3.2-1",
  Source = "Repository", Repository = "CRAN")), project = ".")'
```

Resulting entry:

```json
"lmerTest": {
  "Package": "lmerTest",
  "Version": "3.2-1",
  "Source": "Repository",
  "Repository": "CRAN"
}
```

`renv.lock` still parses with `jsonlite::fromJSON()` and `renv::restore()`
resolves the same 3.2-1 from CRAN. Installed and locked version agree:

```
lmerTest 3.2.1 /opt/R-4.6.1/lib/R/library/lmerTest
lock: 3.2-1 Repository CRAN
```

`packageVersion()` prints `3.2.1` for the `3.2-1` tarball version (R
normalises `-` to `.`), the same convention as the `emmeans` row.

## After: `plant_curve_mini` fixture

Same probe, now with `lmerTest` present:

```
boundary (singular) fit: see help('isSingular')
boundary (singular) fit: see help('isSingular')
Warning messages:
1: Model failed to converge with 1 negative eigenvalue: -1.4e-05
2: Model failed to converge with 1 negative eigenvalue: -1.4e-05
3: Model failed to converge with 1 negative eigenvalue: -1.4e-05
success: TRUE
dunnett_message: NULL (assertion expect_null holds)
class: summary_emm data.frame  rows: 3  cols: contrast,estimate,SE,df,t.ratio,p.value
 contrast  estimate           SE df      t.ratio p.value
 cvB - cvA        2 6.599285e-08  0 30306314.000  0.9591
 cvC - cvA        4 6.802387e-08  0 58802887.000  0.9591
 cvD - cvA        6 6.802387e-08  0 88204331.000  0.9591

Degrees-of-freedom method: satterthwaite
P value adjustment: fdr method for 3 tests
p-col match: TRUE
```

The fallback message is gone and the frame reports `satterthwaite`, but this
fixture is degenerate: its contrast `SE` is `6.6e-08` (the four cultivar means
are exact), so the Satterthwaite denominator df collapses to 0 and the
`t` distribution pushes `p` to 0.96. The three warnings are `lmerTest`'s
`as_lmerModLT()` convergence check on the same singular FE fit
(`as.data.frame(ctr)` → `calcSatterth()`), not a new pipeline branch.

## After: `data/project_NO3` (non-degenerate data)

Probe `/tmp/opencode/probe_real.R`: `project_NO3_merged_table.rds`, trait
`height_mm`, `dbscan_cluster` levels 1–6, `metrics = "mean"`,
`fitBlupModels(trait = "mean", apply_spatial = FALSE, checks = "Afina")`.

```
collapsed rows: 211  cultivars: 36
success: TRUE
dunnett_message: NULL
class: summary_emm,data.frame  rows: 34  cols: contrast,estimate,SE,df,t.ratio,p.value
 contrast                      estimate       SE     df t.ratio p.value
 Aist - Afina                  40.27379 8.622050 170.54   4.671  0.0001
 Altigo - Afina                -2.11220 8.624099 170.59  -0.245  0.8814
 Andromeda - Afina             19.91353 8.582738 170.00   2.320  0.0732
 Azotofiksiruyushchaya - Afina 10.18189 8.595852 170.18   1.185  0.5421
 Biryuza - Afina                6.04080 8.623669 170.58   0.700  0.7836
 Bylina - Afina                35.13781 8.622022 170.53   4.075  0.0006
...
Results are averaged over the levels of: .trt
Degrees-of-freedom method: satterthwaite
P value adjustment: fdr method for 34 tests
df range: 169.996052211093 .. 171.179859560975
warnings: 0
lmerTest: 3.2.1
```

On data with a real residual variance the requested method is honoured
(`df ≈ 170` over 34 contrasts), the ratio column is `t.ratio` instead of
`z.ratio`, and no warning is emitted. No app or test code reads `z.ratio` or `t.ratio`;
the name appears only in documentation.

## Targeted tests

```sh
/opt/R-4.6.1/bin/Rscript -e 'library(testthat); set_max_fails(Inf);
  r <- test_file("tests/testthat/test-blup-ranking.R", reporter="silent");
  d <- as.data.frame(r);
  cat("FAIL", sum(d$failed), "WARN", sum(d$warning),
      "SKIP", sum(d$skipped), "PASS", sum(d$passed), "\n")'
```

```
FAIL 0 WARN 3 SKIP 0 PASS 27
```

The three warnings are all attributed to the `checks` test's
`fitBlupModels()` call (`test-blup-ranking.R:92:3`) and carry the same
`Model failed to converge with 1 negative eigenvalue: -1.4e-05` text from the
mini fixture; there are no failures and no skips. Compared with the previous
row the only change is `WARN 0 → 3`, produced by `lmerTest`'s convergence
check on the degenerate fixture.

Adjacent affected paths (same `emmeans` request, no source change):

| file | result |
|---|---|
| `test-blup-ranking.R` | FAIL 0, WARN 3, SKIP 0, PASS 27 |
| `test-interface-blup-dr.R` | FAIL 0, WARN 0, SKIP 1, PASS 58 (skip: optional soy325 probe fixture) |
| `test-sf-repeatability-reml.R` | FAIL 0, WARN 0, SKIP 0, PASS 29 |

## Acceptance

Met. `requireNamespace("lmerTest")` is TRUE at 3.2-1, the version is pinned in
`renv.lock` (`Source: Repository`, `Repository: CRAN`), the probe no longer
prints the fallback message and reports `Degrees-of-freedom method:
satterthwaite`, real project data yields finite `df ≈ 170` over 34 contrasts
with 0 warnings, and the targeted file is `FAIL 0 | WARN 3 | SKIP 0 | PASS 27`.
No R source and no test changed in this row.

## Skipped / risk

- The mini fixture now reports `df = 0` and 3 `lmerTest` negative-eigenvalue
  warnings where it previously reported `df = Inf`, `z.ratio` and `p < .0001`.
  That is a property of the fixture (exact means, `SE ≈ 6.6e-08`, singular
  fit), not of the real pipeline; `project_NO3` shows `df ≈ 170` and 0
  warnings. The targeted test still passes.
- The contrast frame's ratio column changes `z.ratio` → `t.ratio` on the
  `lmerMod` branch, which is what applying a `t` distribution implies. No app
  code reads `z.ratio` or `t.ratio`.
- Lock/install drift, pre-existing and untouched: `renv.lock` pins `lme4`
  1.1-37 while the interpreter has 2.0-6, and `reformulas` 0.4.1 vs 0.4-4.
  `lmerTest` 3.2-1 was built against 2.0-6; a fresh `renv::restore()` would
  rebuild it against 1.1-37, which still satisfies its `lme4 (>= 1.1-10)`
  floor. Not exercised here (a full restore reinstalls the whole library).
- `tukey.R` also requests `satterthwaite`; it now gets the same finite-df
  treatment. No Tukey test file exists, so that path is not measured in this
  row.
- `R/sf_project_manifest.R` records versions of `lme4` and `emmeans` but not
  `lmerTest`, so a manifest does not capture which df method a run used.
  Adding it changes the manifest schema/test expectations and is left as a
  follow-up decision, not part of this env row.
- Not run: full suite, `R CMD check`, `ci_gate`, and a fresh-system
  `renv::restore()`. Only the affected test files were run, per the task lane.

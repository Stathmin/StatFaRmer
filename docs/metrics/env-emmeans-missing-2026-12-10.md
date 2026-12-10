# ENV-EMMEANS-MISSING — emmeans available, Dunnett-vs-checks assertion runs (2026-12-10)

Task: close the environment gap that made the `fitBlupModels(checks = ...)`
contrast test skip. Branch `env/emmeans-missing`, cut from `origin/main`
(`8bbb760`). One writer on the checkout; no merge to `main`.

Run environment: R 4.6.1 (2026-06-24) from `/opt/R-4.6.1`,
`emmeans` 1.11.2-8, `estimability` 1.5.1, `mvtnorm` 1.3-3,
`numDeriv` 2016.8-1.1, `lme4` 2.0.6 (already present).

## Reported state

Orchestrator finding from `SF-BLUP-DR-ROW: Record BLUP and trait reduction in
ROADMAP with acceptance`:

- the `fitBlupModels(checks = ...)` contrast path is covered only by a test
  that skips without `emmeans`, leaving the checks branch unverified;
- evidence: `test-blup-ranking.R:90` skip reason
  `'{emmeans} is not installed'`; `requireNamespace("emmeans")` is `FALSE`.

Baseline probe before the fix:

```sh
/opt/R-4.6.1/bin/Rscript -e 'cat(requireNamespace("emmeans", quietly = TRUE), "\n")'
```

```
FALSE
```

## Measured state now

Probe (the command from the finding, plus version and path):

```sh
/opt/R-4.6.1/bin/Rscript -e 'cat(R.version.string, "\n");
  cat("requireNamespace:", requireNamespace("emmeans", quietly = TRUE), "\n");
  cat("version:", as.character(packageVersion("emmeans")), "\n");
  cat("path:", find.package("emmeans"), "\n")'
```

Output:

```
R version 4.6.1 (2026-06-24)
requireNamespace: TRUE
version: 1.11.2.8
path: /opt/R-4.6.1/lib/R/library/emmeans
```

`.libPaths()` is `/opt/R-4.6.1/lib/R/library` only, so the package lives in
the pinned interpreter, not in a user library.

## Installed set and pin

Installed into `/opt/R-4.6.1/lib/R/library` from CRAN, pinned to the versions
already recorded in `renv.lock`:

| package | installed | `renv.lock` | source |
|---|---|---|---|
| `emmeans` | 1.11.2-8 | 1.11.2-8 | Repository (CRAN) |
| `estimability` | 1.5.1 | 1.5.1 | Repository (CRAN) |
| `mvtnorm` | 1.3-3 | 1.3-3 | Repository (CRAN) |
| `numDeriv` | 2016.8-1.1 | 2016.8-1.1 | Repository (CRAN) |

`renv.lock` already carried all four records, so no lockfile edit was needed
and `renv::restore()` reproduces the same versions. Verified from the lock
side by `jsonlite::fromJSON("renv.lock")`, which printed the same four
versions with `Source: Repository`; comparison was by version string only,
so the lock is unchanged in this branch.

`emmeans` needs `estimability`, `mvtnorm` and `numDeriv` at runtime;
`multcomp` and `lmerTest` are only `Suggests` and were not needed for the
checks path. `emmeans` 1.11.2-8 is no longer CRAN-current (2.0.5), so the
pinned build was installed from the CRAN archive tarball
`src/contrib/Archive/emmeans/emmeans_1.11.2-8.tar.gz`; same for the two
archived imports. This keeps the installed tree and the lockfile in agreement.

## Targeted test

```sh
/opt/R-4.6.1/bin/Rscript -e 'library(testthat); set_max_fails(Inf);
  test_file("tests/testthat/test-blup-ranking.R", reporter = "silent")'
```

Result: `27 pass, 0 fail, 0 skip, 0 warn` over 6 tests. The checks test
contributes 5 passing assertions; before the install it was 1 skip and 0
assertions, matching `test-blup-ranking.R:90`.

| run | `emmeans` probe | checks test | file totals |
|---|---|---|---|
| reported (2026-12-09) | `FALSE` | skip | 22 pass, 1 skip |
| this run (2026-12-10) | `TRUE` (1.11.2-8) | 5 pass | 27 pass, 0 skip |

## Checks branch measurement

Probe script `/tmp/opencode/probe_emmeans.R`: `plant_curve_mini.rds` →
`collapsePlantsBySelectedTimes()` → `fitBlupModels(trait = "mean",
apply_spatial = FALSE, checks = "cvA")`.

```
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
```

So the branch does more than not skip: it produces the Dunnett frame, the
p-value column and the FDR adjustment the assertion claims.

## Files changed in this branch

- `ROADMAP.md`: one section, `ENV-EMMEANS-MISSING`, with the four field labels.
- `docs/metrics/env-emmeans-missing-2026-12-10.md`: this artefact.
- No R source, no test, no `renv.lock` change; the package versions were
  already pinned and only the installed tree was missing.

## Skipped / risk

- `lmerTest` is absent, so `emmeans(lmer.df = "satterthwaite")` silently
  falls back to asymptotic df: the probe prints
  `Cannot use mode = "satterthwaite" because *lmerTest* package is not
  installed` and `df = Inf`. The contrast still runs; whether the project
  wants small-sample df is a separate decision, not part of this row.
- The mini fixture fits report `boundary (singular) fit`, which is a property
  of the 4-cultivar fixture, not of the emmeans install; the assertions use
  tolerance and pass.
- Not run: full suite, `R CMD check`, `ci_gate`, and a fresh-system
  `renv::restore()` (would reinstall the whole library). Only the affected
  test file was run.

Correction (2026-12-10): `lme4 2.0.6 (already present)` above was an
unpinned version — `renv.lock` pins `lme4` 1.1-37. The drift and its fix are
recorded in `docs/metrics/env-emmeans-missing-r2-2026-12-10.md`; the
measurements in this file were taken with 2.0-6 installed.

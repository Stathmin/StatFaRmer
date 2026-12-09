# F-ENV-EMMEANS-MISSING-01 — emmeans present at the pinned version; checks-Dunnett test runs (2026-12-10)

- Task: `F-ENV-EMMEANS-MISSING-01`, orchestrator finding from `ENV-EMMEANS-MISSING`.
- Repo: `StatFaRmer`; branch `env/emmeans-missing-01`, cut from `origin/main`
  (`5b59a35`, `merge: env/emmeans-missing into main (steward)`).
- Commits: `e54371e` (roadmap row), this artefact (same branch).
- Run: 2026-12-10; single writer on the checkout.
- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`,
  matching the pin the check scripts for this repo use.
- Packages: `emmeans` 1.11.2-8, `estimability` 1.5.1, `mvtnorm` 1.3-3,
  `numDeriv` 2016.8-1.1, `lme4` 2.0.6, `testthat` 3.3.2 — all from
  `/opt/R-4.6.1/lib/R/library` only.
- Model lane: deterministic statistics; no LLM, no LAYA service.

## Claim

`fitBlupModels(checks = ...)` builds its Dunnett contrast with
`emmeans::contrast(method = "dunnett")`. When `emmeans` was absent from
`/opt/R-4.6.1`, `tests/testthat/test-blup-ranking.R:90` skipped on
`skip_if_not_installed("emmeans")` and the `checks` branch had no executed
coverage while the suite still looked green. This row re-measures the merged
fix: the package is present at the version `renv.lock` pins, the skip is gone,
and the checks test now asserts the contrast frame.

## Probe (the command from the finding, plus version and path)

```sh
/opt/R-4.6.1/bin/Rscript -e 'cat(R.version.string,"\n");
  cat("requireNamespace:", requireNamespace("emmeans", quietly=TRUE), "\n");
  cat("version:", as.character(packageVersion("emmeans")), "\n");
  cat("path:", find.package("emmeans"), "\n")'
```

```
R version 4.6.1 (2026-06-24)
requireNamespace: TRUE
version: 1.11.2.8
path: /opt/R-4.6.1/lib/R/library/emmeans
```

`.libPaths()` is `/opt/R-4.6.1/lib/R/library` alone, so the package is in the
pinned interpreter, not in a user library. R prints `1.11.2.8` for the
`1.11.2-8` tarball version (R normalises `-` to `.` in `packageVersion()`).

## Pin

```sh
/opt/R-4.6.1/bin/Rscript -e 'j<-jsonlite::fromJSON("renv.lock",simplifyVector=FALSE);
  for (p in c("emmeans","estimability","mvtnorm","numDeriv"))
    cat(p, j$Packages[[p]]$Version, j$Packages[[p]]$Source, "\n");
  cat("lock R:", j$R$Version, "\n")'
```

```
emmeans 1.11.2-8 Repository
estimability 1.5.1 Repository
mvtnorm 1.3-3 Repository
numDeriv 2016.8-1.1 Repository
lock R: 4.6.1
```

Installed tree and lockfile agree on all four versions, all `Repository`
(CRAN), and the lock now declares the measured R series `4.6.1`. No lockfile
edit in this row; the entries came with `ENV-EMMEANS-MISSING` and
`F-ENV-PSYCH-MISSING-02`.

Installed-vs-lock check from the interpreter side:

```
emmeans        1.11.2.8     /opt/R-4.6.1/lib/R/library/emmeans
estimability   1.5.1        /opt/R-4.6.1/lib/R/library/estimability
mvtnorm        1.3.3        /opt/R-4.6.1/lib/R/library/mvtnorm
numDeriv       2016.8.1.1   /opt/R-4.6.1/lib/R/library/numDeriv
```

## Targeted test

```sh
/opt/R-4.6.1/bin/Rscript -e 'library(testthat); set_max_fails(Inf);
  r <- test_file("tests/testthat/test-blup-ranking.R", reporter="silent");
  d <- as.data.frame(r);
  cat("FAIL", sum(d$failed), "WARN", sum(d$warning),
      "SKIP", sum(d$skipped), "PASS", sum(d$passed), "\n")'
```

```
FAIL 0 WARN 0 SKIP 0 PASS 27
```

Per test:

| test | result |
|---|---|
| genotype ranks length equals n genotypes on collapsed mini | 5 pass |
| 1-level treatment yields empty treatment_table + message | 4 pass |
| multi-time raw input is blocked with success=FALSE | 3 pass |
| genotype_table matches committed expected RDS | 5 pass |
| **checks non-NULL yields Dunnett contrast data.frame** | **5 pass** |
| skipped spatial keeps original trait in formula and meta$y_col | 5 pass |

The checks test contributes 5 assertions and 0 skips; before the package
install the same test was 1 skip and 0 assertions (`test-blup-ranking.R:90`).

## Checks branch measurement

Probe `/tmp/opencode/probe_emmeans.R`: `plant_curve_mini.rds` →
`collapsePlantsBySelectedTimes()` → `fitBlupModels(trait = "mean",
apply_spatial = FALSE, checks = "cvA")`. Output:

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

So the branch produces the Dunnett frame, the p-value column and the FDR
adjustment the assertion claims; `success` is `TRUE` and
`meta$dunnett_message` stays `NULL`.

## Acceptance

Met. The probe reports `requireNamespace("emmeans") == TRUE` at `1.11.2-8`,
the pinned interpreter is `R 4.6.1` as `renv.lock` now records, the targeted
file is `FAIL 0 | WARN 0 | SKIP 0 | PASS 27`, and the `checks` test is 5
passing assertions over a 3-row `summary_emm` frame. No R source, test or
dependency definition changed in this row.

## Skipped / risk

- `lmerTest` is absent, so `emmeans` falls back from the requested
  `satterthwaite` df to asymptotic df: the probe prints
  `Cannot use mode = "satterthwaite" because *lmerTest* package is not
  installed` and `df = Inf`. The contrast still runs; small-sample df is a
  separate decision, not part of this row.
- The mini fixture fits report `boundary (singular) fit`, a property of the
  4-cultivar fixture rather than of the install; the assertions use tolerance
  and pass.
- Not run: full suite, `R CMD check`, `ci_gate`, and a fresh-system
  `renv::restore()` (would reinstall the whole library). Only the affected
  test file was run, per the task lane.
- Detailed pre-fix baseline and install provenance:
  `docs/metrics/env-emmeans-missing-2026-12-10.md`.

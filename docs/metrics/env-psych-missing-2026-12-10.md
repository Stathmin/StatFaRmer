# ENV-PSYCH-MISSING — psych available to the S2 suite, 2026-12-10

Task: close the environment gap that made `sf_repeatability()` return `NA`
ICC and bounds. Branch: `env/psych-missing`, cut from `origin/main`
(`0d7ca6e`). One writer on the checkout; no merge to `main`.

Run environment: R 4.6.1 (2026-06-24) from `/opt/R-4.6.1`,
`psych` 2.6.9, `testthat` 3.3.2, `renv` 1.3.1.

## Reported state

Orchestrator finding from `SF-BLUP-DR-ROW`:

- `/opt/R-4.6.1/bin/Rscript -e 'requireNamespace("psych", quietly=TRUE)'`
  is `FALSE`.
- 7 failures in `test-sf-repeatability.R` at lines 48–52, 66 and 94 with the
  final line `[ FAIL 7 | WARN 1 | SKIP 2 | PASS 431 ]`
  (log `/tmp/opencode/sf-blup-dr-suite.log`, 2026-12-09 20:25).
- `sf_repeatability()` depends on `psych::ICC()`; `S-ICC-UNBALANCED` and
  `SF-S2-REPEATABILITY` quote results from it.

## Measured state now

Probe (the command from the finding):

```sh
/opt/R-4.6.1/bin/Rscript -e 'cat(R.version.string, "\n");
  cat("requireNamespace:", requireNamespace("psych", quietly = TRUE), "\n");
  cat("version:", as.character(packageVersion("psych")), "\n");
  cat("path:", find.package("psych"), "\n")'
```

Output:

```
R version 4.6.1 (2026-06-24)
requireNamespace: TRUE
version: 2.6.9
path: /opt/R-4.6.1/lib/R/library/psych
```

The package is installed in the pinned interpreter, not in a user library
(`.libPaths()` = `/opt/R-4.6.1/lib/R/library`).

## Pin

`renv.lock` records `psych` 2.6.9 with `Source: Repository` (CRAN), commit
`74d0aad` (`chore(deps): pin psych 2.6.9 in renv.lock (S2 repeatability)`),
merged to `main` as `0d7ca6e`. A fresh `renv::restore()` therefore installs
the same version. Verified from the lockfile:

```sh
/opt/R-4.6.1/bin/Rscript -e 'j <- jsonlite::fromJSON("renv.lock",
  simplifyVector = FALSE);
  cat("lock psych:", j$Packages$psych$Version, j$Packages$psych$Source, "\n");
  cat("lock R:", j$R$Version, "\n")'
```

```
lock psych: 2.6.9 Repository
lock R: 4.5.1
```

## Targeted test

```sh
/opt/R-4.6.1/bin/Rscript -e 'library(testthat); set_max_fails(Inf);
  test_file("tests/testthat/test-sf-repeatability.R")'
```

Result: `[ FAIL 0 | WARN 0 | SKIP 0 | PASS 30 ]` — all 30 assertions pass,
including the contract columns, finite bounds, the 616-row NO3 table with 56
not-estimable rows, and the zero-variance trait keeping `NA` bounds.

## Full suite

```sh
/opt/R-4.6.1/bin/Rscript tests/testthat.R
```

Result: exit 0; final line `[ FAIL 0 | WARN 1 | SKIP 2 | PASS 438 ]`.
The 7 former failures recovered (`PASS 431` → `438`). The remaining warning
is `unable to open connection to X11 display ''` from
`test-sf-qc-report.R` (rendering without a display), and the 2 skips are
`{emmeans}` absent and the optional `tmp/probe_blup_soy325.rds` probe.

## Comparing with the reported log

| run | psych probe | repeatability | suite |
|---|---|---|---|
| 2026-12-09 20:25 `/tmp/opencode/sf-blup-dr-suite.log` | `FALSE` | 7 fail | `[ FAIL 7 \| WARN 1 \| SKIP 2 \| PASS 431 ]` |
| 2026-12-10 this run | `TRUE` (2.6.9) | 30 pass | `[ FAIL 0 \| WARN 1 \| SKIP 2 \| PASS 438 ]` |

## Files changed in this branch

- `ROADMAP.md`: one section, `ENV-PSYCH-MISSING`, with the four field labels.
- `docs/metrics/env-psych-missing-2026-12-10.md`: this artefact.
- No R source, test or dependency definition changed; the pin landed earlier.

## Skipped / risk

- `renv.lock` still declares `R 4.5.1` while the pinned interpreter is 4.6.1.
  That mismatch predates this task; the lock is not activated by
  `tests/testthat.R` (no `.Rprofile`), so it does not affect the run. Fixing
  it would require a full `renv::snapshot()` and is out of scope here.
- The suite entrypoint uses `stop_on_failure = FALSE`, so it exits 0 even with
  failures; the fail count is quoted next to the pass count for that reason.
- Not run: full gate / `R CMD check` (not this workers turn), and no
  fresh-system `renv::restore()` (would reinstall the whole library).

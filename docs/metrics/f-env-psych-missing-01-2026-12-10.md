# F-ENV-PSYCH-MISSING-01 — psych 2.6.9 present and pinned; S2 repeatability suite green (2026-12-10)

- Task: `F-ENV-PSYCH-MISSING-01`, orchestrator finding from `ENV-PSYCH-MISSING`.
- Repo: `StatFaRmer`; branch `env/psych-missing`, cut from `origin/main`
  (`0d7ca6e`, `merge: chore/pin-psych into main (steward)`).
- Commits: `74d0aad` (lockfile pin, already on `main`), `267ccef`
  (roadmap section + detailed artefact).
- Run: 2026-12-09T23:19 +03:00; shift 2026-12-10.
- Interpreter: `R version 4.6.1 (2026-06-24)`, `/opt/R-4.6.1/bin/Rscript`.
- Packages: `psych` 2.6.9 (added by this lane, pinned in `renv.lock`),
  `testthat` 3.3.2.
- Model lane: deterministic statistics; no LLM, no LAYA service.

## Claim

`sf_repeatability()` calls `psych::ICC()`. Without the package it returned
`NA` ICC and bounds, and `tests/testthat/test-sf-repeatability.R` failed 7
times, blocking `S-ICC-UNBALANCED` and `SF-S2-REPEATABILITY` acceptance.
Both are now measured green in the pinned interpreter, and the version is in
the lockfile.

## Probe (the command from the finding)

```sh
/opt/R-4.6.1/bin/Rscript -e 'cat(R.version.string,"\n");
  cat("requireNamespace:", requireNamespace("psych", quietly=TRUE), "\n");
  cat("version:", as.character(packageVersion("psych")), "\n");
  cat("path:", find.package("psych"), "\n")'
```

```
R version 4.6.1 (2026-06-24)
requireNamespace: TRUE
version: 2.6.9
path: /opt/R-4.6.1/lib/R/library/psych
```

Installed in the pinned interpreter's own library, not in a user library.

## Pin

```sh
/opt/R-4.6.1/bin/Rscript -e 'j <- jsonlite::fromJSON("renv.lock", simplifyVector=FALSE);
  cat("lock psych:", j$Packages$psych$Version, j$Packages$psych$Source, "\n");
  cat("lock R:", j$R$Version, "\n")'
```

```
lock psych: 2.6.9 Repository
lock R: 4.5.1
```

`74d0aad` added the `psych` 2.6.9 entry (CRAN `Repository` source), merged to
`main` as `0d7ca6e`.

## Targeted test

```sh
/opt/R-4.6.1/bin/Rscript -e 'library(testthat);
  r <- test_file("tests/testthat/test-sf-repeatability.R", reporter="silent");
  df <- as.data.frame(r);
  cat("FAIL", sum(df$failed), "WARN", sum(df$warning),
      "SKIP", sum(df$skipped), "PASS", sum(df$passed), "\n")'
```

```
FAIL 0 WARN 0 SKIP 0 PASS 30
```

Covers the contract columns, finite bounds, the 616-row NO3 table with 56
not-estimable rows, and the zero-variance trait keeping `NA` bounds.

## Full suite (log, not re-run by this lane)

`/tmp/opencode/env-psych-suite-final.log`, from `/opt/R-4.6.1/bin/Rscript
tests/testthat.R`, exit 0:

```
[ FAIL 0 | WARN 1 | SKIP 2 | PASS 438 ]
```

The 7 psych failures recovered (`PASS 431` → `438`). Warning is the X11
device warning in `test-sf-qc-report.R`; skips are `{emmeans}` absent and the
optional `tmp/probe_blup_soy325.rds` probe.

| run | psych probe | repeatability | suite |
|---|---|---|---|
| 2026-12-09 20:25 `sf-blup-dr-suite.log` | `FALSE` | 7 fail | `[ FAIL 7 \| WARN 1 \| SKIP 2 \| PASS 431 ]` |
| 2026-12-10 this lane | `TRUE` (2.6.9) | 30 pass | `[ FAIL 0 \| WARN 1 \| SKIP 2 \| PASS 438 ]` |

## Acceptance

Met. No R source, test or dependency definition outside `renv.lock` changed;
the pin landed before this branch.

## Skipped / risk

- `renv.lock` declares `R 4.5.1` while the interpreter is 4.6.1, so the lock
  does not reproduce the measured R series on a fresh restore
  (`F-ENV-PSYCH-MISSING-01-2`). Predates this task; `tests/testthat.R` does not
  activate renv.
- `tests/testthat.R` sets `stop_on_failure = FALSE`, so exit 0 alone is not a
  gate; the FAIL count must be quoted (`F-ENV-PSYCH-MISSING-01-3`).
- Full gate / `R CMD check` and a fresh `renv::restore()` were not run
  (outside this lane).
- Detailed measurements, including the earlier failure log:
  `docs/metrics/env-psych-missing-2026-12-10.md`.

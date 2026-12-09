# F-ENV-PSYCH-MISSING-02 — renv.lock vs the pinned interpreter's R series

Date: 2026-12-10. Branch: `env/psych-missing-02` (from `main`).
Task: `F-ENV-PSYCH-MISSING-02`. Owner: environment worker.

## Finding

`ENV-PSYCH-MISSING` closed the `psych` availability gap, but `renv.lock`
recorded `R$Version = "4.5.1"` while every metric and test in the repo runs on
`R version 4.6.1 (2026-06-24)` from `/opt/R-4.6.1`. renv's own version gate
(`renv:::renv_status_check_version`) compares only major.minor and returned
`FALSE`, so the lockfile did not certify the environment that produced the
measurements.

## Run environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`,
  `R.home()` = `/opt/R-4.6.1/lib/R`, `.libPaths()` =
  `/opt/R-4.6.1/lib/R/library`.
- `renv` 1.3.1, `jsonlite` 2.0.0 (both from that library).
- No `.Rprofile`; `tests/testthat.R` does not activate renv.

## Before the change (`main`, `a492974`)

```sh
/opt/R-4.6.1/bin/Rscript -e '
lock <- renv:::renv_lockfile_read("renv.lock")
cat("lockfile R:", lock$R$Version, "\n")
cat("interpreter:", as.character(getRversion()), "\n")
cat("status_check(same series):", renv:::renv_status_check_version(lock), "\n")
renv:::renv_load_r(getwd(), lock$R)'
```

```
lockfile R: 4.5.1
interpreter: 4.6.1
The lockfile was generated with R 4.5.1, but you're using R 4.6.1.

status_check(same series): FALSE
load_r output:
ℹ Using R 4.6.1 (lockfile was generated with R 4.5.1)
```

## Change

`renv.lock` `R.Version`: `"4.5.1"` → `"4.6.1"`.

The field was rewritten through renv's own writer, not by hand-editing JSON, so
it carries renv's encoding of `R.version` major.minor:

```sh
/opt/R-4.6.1/bin/Rscript -e '
lock <- renv:::renv_lockfile_read("renv.lock")
lock$R$Version <- renv:::renv_lockfile_init_r_version(getwd())
renv:::renv_lockfile_write(lock, "renv.lock")'
```

`git diff` is one line:

```diff
   "R": {
-    "Version": "4.5.1",
+    "Version": "4.6.1",
```

## After the change

Same probe:

```
lockfile R: 4.6.1
interpreter: 4.6.1
status_check(same series): TRUE
packages: 187
```

`renv:::renv_load_r()` prints no version-mismatch line.

Plain JSON read, as the finding quoted it:

```sh
/opt/R-4.6.1/bin/Rscript -e 'j <- jsonlite::fromJSON("renv.lock"); cat(j$R$Version, "\n")'
# 4.6.1
```

## Invariants

The package section is untouched. Compared against `git show main:renv.lock`:

```sh
/opt/R-4.6.1/bin/Rscript -e '
a <- renv:::renv_lockfile_read("/tmp/opencode/renv-main.lock")
b <- renv:::renv_lockfile_read("renv.lock")
cat("main pkgs:", length(a$Packages), "new pkgs:", length(b$Packages), "\n")
cat("same names:", identical(sort(names(a$Packages)), sort(names(b$Packages))), "\n")
cat("identical packages:", identical(a$Packages, b$Packages), "\n")'
```

```
main pkgs: 187 new pkgs: 187
same names: TRUE
identical packages: TRUE
```

Repositories block is unchanged (`CRAN`, `https://cloud.r-project.org`).

Scratch restore probe (copy of `renv.lock` + `renv/` in `/tmp/opencode`,
`packages = character(0)`, so nothing is installed):

```sh
/opt/R-4.6.1/bin/Rscript -e 'options(renv.consent=TRUE);
  renv::restore(project=getwd(), library=file.path(getwd(),"lib"),
                packages=character(0), prompt=FALSE)'
# - The library is already synchronized with the lockfile.
```

That path does not run the R-version gate itself (it also stayed silent with
the old lock), so the gate functions above are the evidence, not this probe.

## Targeted checks

- No test or script reads `renv.lock`:
  `grep -rln "renv\|lockfile" tests/ R/ shiny/ scripts/` returns only
  `shiny/wizard/{generate_processed,minimal_preprocess,generate_raw}.R`, which
  reference renv activation for child processes, not the lockfile contents.
- The lockfile parses with both `renv:::renv_lockfile_read` and
  `jsonlite::fromJSON`, and the 187 package records are identical to `main`.

## Not changed

- No `.Rprofile`. Adding one would activate renv in every run and point
  `.libPaths()` at `renv/library/R-4.6/...`, which does not exist in this
  checkout (gitignored); the suite currently uses the pinned interpreter's
  system library. That is a separate behavioural change and would put the
  measured environment at risk.
- Test entrypoint unchanged.

## Residual risk

- `renv.lock` records `renv` 1.1.5, but the installed `renv` in
  `/opt/R-4.6.1` is 1.3.1. Out of scope here; it does not affect the R-version
  gate above.
- With no `.Rprofile`, renv is not activated automatically, so the lockfile is
  documentation plus a restore target, not an enforced runtime. This task
  makes the recorded series match the interpreter; it does not add activation.

## Acceptance

- `jsonlite::fromJSON("renv.lock")$R$Version` → `4.6.1`, equal to the
  interpreter's major.minor. Met.
- `renv:::renv_status_check_version()` → `TRUE` (was `FALSE`). Met.
- Package records unchanged (187/187, identical). Met.

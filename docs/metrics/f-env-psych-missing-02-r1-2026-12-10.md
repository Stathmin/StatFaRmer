# F-ENV-PSYCH-MISSING-02-R1 — renv.lock and the bootstrap script pinned renv 1.1.5

Date: 2026-12-10. Branch: `env/psych-missing-02-r1` (from `origin/main` `6d34107`).
Task: `F-ENV-PSYCH-MISSING-02-R1`. Owner: environment worker.

## Finding

`F-ENV-PSYCH-MISSING-02` fixed the R series in `renv.lock` and recorded, in its
Residual risk, that the lock still declares `renv` 1.1.5 while the pinned
interpreter has `renv` 1.3.1. `renv/activate.R` pinned the same 1.1.5, so a
fresh clone bootstrapped `renv` 1.1.5 before reading the lockfile: the tool
that restores the environment was one minor release behind the tool that
produced its contents.

## Run environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`.
- Installed `renv` 1.3.1 from the pinned library; `jsonlite` 2.0.0.
- No `.Rprofile` in the checkout, so tests and metrics never activate `renv`.

## Before the change (`origin/main` `6d34107`)

```sh
/opt/R-4.6.1/bin/Rscript -e '
lock <- renv:::renv_lockfile_read("renv.lock")
cat("lockfile renv:", lock$Packages$renv$Version, "\n")
cat("installed renv:", as.character(packageVersion("renv")), "\n")
cat("same:", renv:::renv_version_eq(lock$Packages$renv$Version, as.character(packageVersion("renv"))), "\n")
cat("activate.R pin:", sub(".*version <- \"([^\"]+)\".*", "\\1", grep("^  version <- \"", readLines("renv/activate.R"), value=TRUE)[1]), "\n")'
```

```
lockfile renv: 1.1.5
installed renv: 1.3.1
same: FALSE
activate.R pin: 1.1.5
```

The consequence is the bootstrap itself. Copying `origin/main`'s
`renv/activate.R` and `renv.lock` into an empty directory and sourcing the
script, as a fresh clone would:

```sh
mkdir -p /tmp/opencode/boottest-old/renv
git -C . show origin/main:renv/activate.R > /tmp/opencode/boottest-old/renv/activate.R
git -C . show origin/main:renv.lock   > /tmp/opencode/boottest-old/renv.lock
cd /tmp/opencode/boottest-old && RENV_PATHS_ROOT=$PWD/.renv_cache \
  /opt/R-4.6.1/bin/Rscript -e 'source("renv/activate.R"); cat("loaded renv:", as.character(packageVersion("renv")), "\n")'
```

```
# Bootstrapping renv 1.1.5 ---------------------------------------------------
- Downloading renv ... OK
- Installing renv  ... OK
loaded renv: 1.1.5
```

## Change

`renv::upgrade()` — renv's own path for moving a project to the installed
release. It rewrites the lockfile record and the activate script together:

```sh
/opt/R-4.6.1/bin/Rscript -e 'renv::upgrade(project=getwd(), prompt=FALSE)'
```

```
A new version of the renv package will be installed:
- renv   [1.1.5 -> 1.3.1]
This project will use the newly-installed version of renv.
- Lockfile written to ".../renv.lock".
- Updating activate script
```

`renv.lock` `Packages$renv` becomes renv's canonical short self-record
(`Package`, `Version`, `OS_type`, `NeedsCompilation`, `Repository`, `Source`),
`Version: "1.1.5"` → `"1.3.1"`. `renv/activate.R` line 5 becomes
`version <- "1.3.1"` with the matching `md5`; the rest of the diff is the
1.3.1 bootstrap body (cache install, repo parsing), not a hand edit.

`renv::upgrade()` also creates a project `.Rprofile` that sources
`renv/activate.R`. That file was removed: the previous artefact deliberately
kept `renv` inactive (`renv/library/` does not exist in this checkout), and
adding activation would change `.libPaths()` for every test. The pinned
library stays in force.

## After the change

Same probe:

```
lockfile renv: 1.3.1
installed renv: 1.3.1
same: TRUE
activate.R pin: 1.3.1
```

Bootstrap of the new pair in an empty directory:

```sh
mkdir -p /tmp/opencode/boottest/renv
cp renv/activate.R /tmp/opencode/boottest/renv/ && cp renv.lock /tmp/opencode/boottest/
cd /tmp/opencode/boottest && RENV_PATHS_ROOT=$PWD/.renv_cache \
  /opt/R-4.6.1/bin/Rscript -e 'source("renv/activate.R"); cat("loaded renv:", as.character(packageVersion("renv")), "\n")'
```

```
# Bootstrapping renv 1.3.1 ---------------------------------------------------
- Downloading renv ... OK
- Installing renv  ... OK
loaded renv: 1.3.1
```

## Invariants

Compared against `git show origin/main:renv.lock`:

```sh
/opt/R-4.6.1/bin/Rscript -e '
a <- renv:::renv_lockfile_read("/tmp/opencode/renv-main.lock")
b <- renv:::renv_lockfile_read("renv.lock")
cat("main pkgs:", length(a$Packages), "new pkgs:", length(b$Packages), "\n")
a$Packages$renv <- NULL; b$Packages$renv <- NULL
cat("identical packages minus renv:", identical(a$Packages, b$Packages), "\n")
cat("R version:", a$R$Version, "->", b$R$Version, "\n")'
```

```
main pkgs: 191 new pkgs: 191
identical packages minus renv: TRUE
R version: 4.6.1 -> 4.6.1
```

`R$Version` stays `4.6.1`; only the `renv` record and its bootstrap script
move. Repositories block unchanged.

## Targeted checks

- No test or script reads the lockfile's `renv` record:
  `grep -rln "renv.lock\|lockfile" scripts/ R/ shiny/ tests/ internal/`
  returns only `scripts/validate_blup_soy325.R` and
  `scripts/validate_trait_reduction_soy325.R`, which print package versions in
  prose, not parse the lock.
- No R source or test changed, so no test suite is affected; the run
  environment (pinned `/opt/R-4.6.1`, `renv` 1.3.1 already installed) is
  identical before and after.
- `jsonlite::fromJSON("renv.lock")$R$Version` → `4.6.1`, so the
  `F-ENV-PSYCH-MISSING-02` fix survives this change.

## Not changed

- No `.Rprofile` (removed after `renv::upgrade()` created one).
- No package records other than `renv`; no `R$Version`; no repositories.
- Installed `renv` not downgraded to 1.1.5: moving the pin up to the
  interpreter is the smaller change and points a fresh restore at CRAN's
  current release.

## Residual risk

- The lockfile was generated by `renv` 1.1.5 and now names 1.3.1, whose
  snapshot output can differ in record shape; a future `renv::snapshot()`
  may reformat other records. That is a separate, reviewable diff.
- With no `.Rprofile`, `renv` is not activated automatically, so this pin is
  still a restore target and bootstrap version, not an enforced runtime.

## Acceptance

- `renv:::renv_lockfile_read("renv.lock")$Packages$renv$Version` → `1.3.1`,
  equal to `packageVersion("renv")`; `renv:::renv_version_eq(...)` → `TRUE`
  (was `FALSE`). Met.
- Fresh-clone bootstrap loads `renv` 1.3.1 (was 1.1.5). Met.
- 191 package records otherwise identical to `origin/main`, R series still
  `4.6.1`. Met.

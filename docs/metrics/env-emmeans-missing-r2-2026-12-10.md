# ENV-EMMEANS-MISSING-R2 — installed lme4 put back to the `renv.lock` pin (2026-12-10)

- Task: `ENV-EMMEANS-MISSING-R2`, orchestrator finding from
  `ENV-EMMEANS-MISSING`.
- Repo: `StatFaRmer`; branch `env/emmeans-missing-r1-r3`, cut from
  `origin/main` (`2bd9ab8`).
- Run: 2026-12-10; single writer on the checkout.
- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`.
- Model lane: deterministic statistics; no LLM, no LAYA service.

## Claim

`renv.lock` pins `lme4` 1.1-37, but the pinned interpreter had `lme4` 2.0-6
installed. `docs/metrics/env-emmeans-missing-2026-12-10.md` listed
`lme4 2.0.6 (already present)` as run environment and did not report the
mismatch, so the artefact described an environment that the lockfile does not
reproduce. The `emmeans` path itself worked; the defect is pin fidelity.

Measured before the fix (`lme4` as it sat in the library):

```
$ /opt/R-4.6.1/bin/Rscript -e 'cat(as.character(packageVersion("lme4")), "\n")'
2.0.6
$ grep -A2 '"lme4": {' renv.lock
    "lme4": {
      "Package": "lme4",
      "Version": "1.1-37",
```

## Reproduction

One command compares the two sides and prints `match: FALSE` while the drift
exists:

```sh
cd /root/development/StatFaRmer
/opt/R-4.6.1/bin/Rscript -e '
  lock <- jsonlite::fromJSON("renv.lock")$Packages$lme4$Version
  inst <- as.character(packageVersion("lme4"))
  cat("lock:", lock, " installed:", inst, " path:", find.package("lme4"), "\n")
  cat("match:", identical(gsub("-", ".", lock), gsub("-", ".", inst)), "\n")'
```

The pre-fix package was kept as an installed tree (`/var/tmp/r2-oldlib`, from
`/var/tmp/lme4-2.0-6-backup.tgz`), so the defect stays reproducible on demand
without touching `/opt` again:

```sh
R_LIBS=/var/tmp/r2-oldlib /opt/R-4.6.1/bin/Rscript -e '<the same expression>'
```

```
lock: 1.1-37  installed: 2.0.6  path: /var/tmp/r2-oldlib/lme4
match: FALSE
```

## Fix

The lock is the pin, so the interpreter was moved to it, the same direction the
`emmeans` row already used for an archived version. `lme4` 1.1-37 was installed
from the CRAN archive tarball into the pinned library:

```sh
curl -fsSLO https://cran.r-project.org/src/contrib/Archive/lme4/lme4_1.1-37.tar.gz
TMPDIR=/var/tmp/r2-tmp /opt/R-4.6.1/bin/Rscript -e \
  'install.packages("/var/tmp/lme4_1.1-37.tar.gz", repos = NULL,
   type = "source", lib = "/opt/R-4.6.1/lib/R/library")'
```

It compiles against the installed toolchain (`g++ (Debian 14.2.0-19)`,
`Rcpp` 1.1.2, `RcppEigen` 0.3.4.0.2, `Matrix` 1.7.6) and ends
`* DONE (lme4)`. `renv.lock` needed no edit: it already carried
`Version: 1.1-37`, `Source: Repository`, `Repository: CRAN`.

## Shown gone

```sh
cd /root/development/StatFaRmer
/opt/R-4.6.1/bin/Rscript -e '<the comparator expression above>'
```

```
lock: 1.1-37  installed: 1.1.37  path: /opt/R-4.6.1/lib/R/library/lme4
match: TRUE
```

`packageVersion()` prints `1.1.37` for the `1.1-37` tarball version (R
normalises `-` to `.`), the same convention `renv.lock` uses elsewhere.

The downgrade does not break the df path this repository depends on:
`lmerTest` 3.2-1 loads, `emmeans(lmer.df = "satterthwaite")` reports
`Degrees-of-freedom method: satterthwaite` with finite `df`
(`169.996 .. 171.180` over 34 Dunnett rows on `data/project_NO3`), and a
synthetic `lmer` fit returns `df = 36`. Both are recorded with commands in
`docs/metrics/env-emmeans-missing-r3-2026-12-10.md`.

## Targeted tests

```sh
TMPDIR=/var/tmp/r2-tmp /opt/R-4.6.1/bin/Rscript -e 'library(testthat);
  set_max_fails(Inf);
  for (f in c("tests/testthat/test-blup-ranking.R",
              "tests/testthat/test-interface-blup-dr.R",
              "tests/testthat/test-sf-repeatability-reml.R")) {
    r <- test_file(f, reporter = "silent"); d <- as.data.frame(r)
    cat(basename(f), "FAIL", sum(d$failed), "WARN", sum(d$warning),
        "SKIP", sum(d$skipped), "PASS", sum(d$passed), "\n") }'
```

| file | result |
|---|---|
| `test-blup-ranking.R` | FAIL 0, WARN 0, SKIP 0, PASS 55 |
| `test-interface-blup-dr.R` | FAIL 0, WARN 0, SKIP 0, PASS 63 |
| `test-sf-repeatability-reml.R` | FAIL 0, WARN 0, SKIP 0, PASS 29 |

With `lme4` 2.0-6 the same first file reported `FAIL 0 | WARN 3 | SKIP 0 |
PASS 27` (assertion count grew when `d120147` added tests); the three
`negative eigenvalue` warnings came from that fixture and are gone under
1.1-37.

## Remaining drift, measured and not touched

The wider pin is looser than the `lme4` row shows. Comparing the lock against
`installed.packages(lib.loc = "/opt/R-4.6.1/lib/R/library")`, after normalising
`-` to `.`:

- 191 packages locked, 329 installed, 172 in common;
- 100 of those 172 still differ in version (`shiny` 1.11.1 vs 1.14.0,
  `dplyr` 1.1.4 vs 1.2.1, `Matrix` 1.7-4 vs 1.7.6, `Rcpp` 1.1.0 vs 1.1.2,
  `reformulas` 0.4.1 vs 0.4-4, and 95 more);
- 19 locked packages are not installed at all (`checkmate`, `dbscan`,
  `e1071`, `flextable`, `fontBitstreamVera`, `fontLiberation`, `fontquiver`,
  `gdtools`, `here`, `janitor`, `languageserver`, `microbenchmark`, `moments`,
  `multcomp`, `multcompView`, `plotly`, `proxy`, `shinyjs`, `TH.data`).

`lme4` 2.0-6 itself needs `Rcpp (>= 1.1.1-1.1)` and `reformulas (>= 0.4.3.1)`;
the locked `Rcpp` 1.1.0 and `reformulas` 0.4.1 cannot build it, a second reason
the lock cannot be resolved by moving `lme4` up alone. A full
`renv::snapshot()` would rewrite 100 records and is a separate decision; this
row changes neither the lock nor those packages.

## Blocker

None for the `lme4` pin. The 100-version drift and the 19 missing locked
packages are named above as the next environment decision; until then
`renv::restore()` on a clean host installs a different tree from the one this
repo runs on.

## Files changed in this branch

- `ROADMAP.md`: this row.
- `docs/metrics/env-emmeans-missing-r2-2026-12-10.md`: this artefact.
- `docs/metrics/env-emmeans-missing-2026-12-10.md`: one pointer line, so the
  old `lme4 2.0.6 (already present)` claim is no longer left standing.
- `docs/INDEX.md`: the artefact row.
- The installed `lme4` in `/opt/R-4.6.1/lib/R/library`; no `renv.lock`, R
  source or test change.

Rollback, if the older `lme4` ever has to be undone:
`tar xzf /var/tmp/lme4-2.0-6-backup.tgz -C /opt/R-4.6.1/lib/R/library`.

Acceptance: the artefact reproduces the defect with the exact command it names
(comparator `match: FALSE` against the preserved pre-fix tree) and shows it
gone (`match: TRUE`), names the rollback tarball and the remaining drift.

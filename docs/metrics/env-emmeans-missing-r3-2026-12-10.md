# ENV-EMMEANS-MISSING-R3 — the `satterthwaite` fallback chain, measured (2026-12-10)

- Task: `ENV-EMMEANS-MISSING-R3`, orchestrator finding from
  `ENV-EMMEANS-MISSING`.
- Repo: `StatFaRmer`; branch `env/emmeans-missing-r1-r3`, cut from
  `origin/main` (`2bd9ab8`).
- Run: 2026-12-10; single writer on the checkout.
- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`.
- Packages: `emmeans` 1.11.2-8, `lme4` 1.1-37, `lmerTest` 3.2-1,
  `pbkrtest` 0.5.5, all in `/opt/R-4.6.1/lib/R/library` only.
- Model lane: deterministic statistics; no LLM, no LAYA service.

## Claim

`shiny/common/blup_ranking.R:244` asks
`emmeans::emmeans(fit_fe, specs = ".g", lmer.df = "satterthwaite")`. `emmeans`
treats that as a preference, not a promise: with `lmerTest` missing it prints
`Cannot use mode = "satterthwaite" because *lmerTest* package is not
installed` and continues. The finding was filed while the contrast then came
back with asymptotic `df = Inf` and a `z.ratio` column.

The fallback is two steps, and both were measured on `data/project_NO3`
(211 collapsed rows, 36 cultivars, 34 Dunnett rows against `Afina`):

| state | `lmerTest` | `pbkrtest` | printed method | `df` | ratio column |
|---|---|---|---|---|---|
| A | absent | present | `kenward-roger` | 169.001 .. 170.181 | `t.ratio` |
| B | absent | absent | `asymptotic` | `Inf .. Inf` | `z.ratio` |
| C (current tree) | present | present | `satterthwaite` | 169.996 .. 171.180 | `t.ratio` |

State B is the defect exactly as filed. State A is the same defect one
package earlier: `pbkrtest` 0.5.5 is installed, so `emmeans` silently swaps
the requested Satterthwaite df for Kenward-Roger instead of dropping to
`df = Inf`. Either way the contrast runs with a df method the caller did not
ask for.

## Reproduction

Absence is simulated in a private mount namespace, so the shared
`/opt/R-4.6.1` library is never modified — the same mount in the parent
namespace still shows the 11 files of `lmerTest` afterwards.

```sh
# state A: lmerTest hidden
unshare -m --propagation private bash -c \
  'mount -t tmpfs -o size=1m tmpfs /opt/R-4.6.1/lib/R/library/lmerTest &&
   cd /root/development/StatFaRmer &&
   TMPDIR=/var/tmp/r3-tmp /opt/R-4.6.1/bin/Rscript /var/tmp/r3-probe.R'

# state B: lmerTest and pbkrtest hidden
unshare -m --propagation private bash -c \
  'mount -t tmpfs -o size=1m tmpfs /opt/R-4.6.1/lib/R/library/lmerTest;
   mount -t tmpfs -o size=1m tmpfs /opt/R-4.6.1/lib/R/library/pbkrtest;
   cd /root/development/StatFaRmer &&
   TMPDIR=/var/tmp/r3-tmp /opt/R-4.6.1/bin/Rscript /var/tmp/r3-probe.R'

# state C: current tree
cd /root/development/StatFaRmer
TMPDIR=/var/tmp/r3-tmp /opt/R-4.6.1/bin/Rscript /var/tmp/r3-probe.R
```

Probe `/var/tmp/r3-probe.R` (not committed; reproduce by pasting):

```r
library(testthat)
source("tests/testthat/helper-statfarmer.R")
sf_source_common("txy_parse.R"); sf_source_common("spatial_residualize.R")
sf_source_common("plant_collapse.R"); sf_source_common("blup_ranking.R")
x <- as.data.frame(readRDS("data/project_NO3/project_NO3_merged_table.rds"))
tv <- levels(x$dbscan_cluster)[1:6]
collapsed <- collapsePlantsBySelectedTimes(x, trait = "height_mm",
  time_col = "dbscan_cluster", time_values = tv, metrics = c("mean"))
msgs <- character(); warns <- character()
out <- withCallingHandlers(
  fitBlupModels(collapsed, trait = "mean", apply_spatial = FALSE, checks = "Afina"),
  message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
  warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
d <- out$meta$dunnett
cat("rows:", nrow(d), " cols:", paste(names(d), collapse = ","), "\n")
cat("df range:", paste(range(d$df), collapse = " .. "), "\n")
cat("messages:", length(msgs), paste(unique(msgs), collapse = " | "), "\n")
print(utils::head(d, 3))
cat("lmerTest:", requireNamespace("lmerTest", quietly = TRUE),
    " pbkrtest:", requireNamespace("pbkrtest", quietly = TRUE), "\n")
```

Output, state B (the filed defect):

```
cols:contrast,estimate,SE,df,z.ratio,p.value  rows: 34
df range: Inf .. Inf
 contrast          estimate       SE  df z.ratio p.value
 Aist - Afina      40.27379 8.622050 Inf   4.671  <.0001
 Altigo - Afina    -2.11220 8.624099 Inf  -0.245  0.8811
messages: 4 boundary (singular) fit: see help('isSingular')
 | Cannot use mode = "satterthwaite" because *lmerTest* package is not installed
Degrees-of-freedom method: asymptotic
```

Output, state A (`pbkrtest` present, no message from the df switch beyond the
same one):

```
cols:contrast,estimate,SE,df,t.ratio,p.value  rows: 34
df range: 169.00059682141 .. 170.180567066927
Degrees-of-freedom method: kenward-roger
```

## Shown gone

Current tree (state C), same command:

```
cols:contrast,estimate,SE,df,t.ratio,p.value  rows: 34
df range: 169.996052211093 .. 171.179859560975
Degrees-of-freedom method: satterthwaite
messages: 2 boundary (singular) fit: see help('isSingular')
lmerTest: TRUE  pbkrtest: TRUE
```

No `Cannot use mode` message. A synthetic non-degenerate fit agrees:
`lmer(y ~ g + (1|g))` on 40 rows returns
`Degrees-of-freedom method: satterthwaite` with `df = 36 36 36 36`, so the
finite df is not an artefact of the boundary fixture.

`lmerTest` 3.2-1 is also recorded in `renv.lock` (`Source: Repository`,
`Repository: CRAN`), so a fresh restore installs it and the fallback does not
return through the lockfile.

## Targeted tests

```sh
TMPDIR=/var/tmp/r2-tmp /opt/R-4.6.1/bin/Rscript -e 'library(testthat);
  set_max_fails(Inf); r <- test_file("tests/testthat/test-blup-ranking.R",
  reporter = "silent"); d <- as.data.frame(r);
  cat("FAIL", sum(d$failed), "WARN", sum(d$warning), "SKIP", sum(d$skipped),
      "PASS", sum(d$passed), "\n")'
```

`FAIL 0 | WARN 0 | SKIP 0 | PASS 55` over 9 tests, including the `checks`
test that builds the Dunnett contrast. None of the tests names `z.ratio` or
`t.ratio`; the column name is documentation-only.

## Backlog this row leaves behind

The requested df method is not visible in any exported result.
`R/sf_project_manifest.R` records `lme4` and `emmeans` versions but not
`lmerTest`, and the contrast frame carries the df value without the method
label, so a reader of a CSV cannot tell whether `df = 170` came from
Satterthwaite, Kenward-Roger or a fixed-effects `lm` fallback. Making the
manifest record the df method is a schema change with its own test
expectations, so it stays a decision for the manifest owner, not an
environment edit.

## Blocker

None. `requireNamespace("lmerTest")` is TRUE and the requested method is in
force on both the real and the synthetic fit.

## Files changed in this branch

- `ROADMAP.md`: this row.
- `docs/metrics/env-emmeans-missing-r3-2026-12-10.md`: this artefact.
- `docs/INDEX.md`: the artefact row.
- No R source, test or `renv.lock` change in this row.

Acceptance: the artefact reproduces the defect with the exact command it names
(states A and B in a private mount namespace, `df = Inf` with `z.ratio` in
state B) and shows it gone in state C (`satterthwaite`, `df ≈ 170`,
`t.ratio`); the remaining invisibility of the df method names its file
(`R/sf_project_manifest.R`).

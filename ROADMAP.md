# StatFaRmer roadmap

What is planned, in progress or blocked. New work starts here before code.
Status legend: **open**, **in progress**, **done**, **blocked**, **decision**.

## F-ROADMAP-FIELD-TAXONOMY-DUP-R2 — the three clone rows are terminal (2026-12-10)

**Status: done (2026-12-10).** Owner: roadmap worker.

The row expected `DUP-1`/`-2`/`-3` to be `pending` and to produce three more
artefacts. They were dispatched at 03:53, 04:49 and 05:00 and are `done`; their
three artefacts (199/190/204 lines) are merged. The premise is stale by three
worker runs, and no dispatchable clone remains.

- **Правка.** No repo or queue edit. On a copy of the two queue files the three
  clones were reset to `pending` and then retired through
  `taskqueue.py retire`; the live queue is untouched and its rows stay `done`.
  Evidence: `docs/metrics/f-roadmap-field-taxonomy-dup-r2-2026-12-10.md`.
- **Проверка.** The scheduler's own selection predicate
  (`scheduler.py:1111`/`:1114`) on the live plan/state reports `dispatchable
  clones: 0`; the same predicate on the copy reports 3 before `retire` and 0
  after. Family: 11 `FIELD-TAXONOMY` rows, 9 `done`, 2 `running` (this run).
  `scripts/verify_roadmap_fields.R` passes.
- **Блокер.** None for closing the clones. No ingestion-side duplicate
  detector was added: skipping findings that overlap a `done` task would also
  swallow legitimate follow-ups, and this row itself is one.
- **Следствие.** The three artefacts exist for one merged measurement (9 real
  artefacts, 1604 lines, plus one symlink); this row makes ten. Preventing a
  new clone is an orchestrator policy call, not a `taskqueue.py` threshold.

Acceptance: the artefact reproduces the defect with the exact command it names
(three clones reset to `pending` on a copy are three dispatchable ids) and shows
it gone (`retire` → 0; live queue → 0).

## F-ROADMAP-FIELD-TAXONOMY-DUP-R1 — the queue's removal is now durable (2026-12-10)

**Status: done (2026-12-10).** Owner: roadmap worker.

The duplicate was re-dispatched because `taskqueue.py remove` deleted the plan
row and wrote nothing to `plan-status.json`. The finding file stayed in
`findings/`, the next `findings` pass re-queued the id with no state entry, and
`retired` was already terminal at dispatch but never written. The defect is in
the queue tooling, not in the ROADMAP row or the previous artefact.

- **Правка.** `/root/night/taskqueue.py` (outside the repo, no history):
  `remove` now calls `remove_task()`, which drops the row and writes
  `status: retired` with a reason to the state file; `ingest_findings()` skips
  an id whose state is `retired`/`done` before it reads the plan; `add_task()`
  refuses to re-add a closed id. The three queue paths gained `NIGHT_*`
  overrides so the check runs the real CLI on copies. Evidence:
  `docs/metrics/f-roadmap-field-taxonomy-dup-r1-2026-12-10.md`.
- **Проверка.** On a copy: removal without a tombstone plus `findings` re-adds
  the id (`1 finding(s) added`, state `{}`); `remove` plus the same `findings`
  pass adds 0, plan `[]`, state `{'status': 'retired', 'reason': 'removed
  from the plan'}`. `taskqueue.py --self-check` prints `queue_retirement=ok`
  and exits 0; `scheduler.py --self-check` still prints `rework_closure=ok`.
  Live evidence: inbox `.done` at 01:39, `sent_at` 03:42:56, worker
  `ses_da2987a96ffePxABul6X0XWxG4`.
- **Блокер.** None for the tooling. The tool is not under version control, so
  the patch is reviewable only through the artefact's diff and md5 pair.
- **Следствие.** A removed id is closed for ingestion and dispatch, not only
  for the plan. Operators who want the work back must queue a new id; the live
  `plan-2026-11-30.json` and `plan-status.json` were not edited, and the rows
  already dispatched stay `done`.

Acceptance: the artefact reproduces the defect with the exact commands it names
(copy of the queue, `remove` semantics without a tombstone → `findings` re-adds
the id) and shows it gone (tombstone written → 0 findings added).

## F-ENV-PSYCH-MISSING-02-R1 — the lockfile and bootstrap pin the interpreter's renv 1.3.1 (2026-12-10)

**Status: done (2026-12-10).** Owner: environment worker.

`F-ENV-PSYCH-MISSING-02` fixed the R series but left `renv.lock` and
`renv/activate.R` at `renv` 1.1.5 while `/opt/R-4.6.1` has `renv` 1.3.1. A
fresh clone bootstrapped 1.1.5 from `activate.R` before reading the lock.

- **Правка.** `renv::upgrade(project=getwd(), prompt=FALSE)` moved the lock
  record and the activate script to 1.3.1 in one step (renv's own path). The
  `.Rprofile` that `renv::upgrade()` creates was deleted so `renv` stays
  inactive, as in the previous row. Evidence:
  `docs/metrics/f-env-psych-missing-02-r1-2026-12-10.md`.
- **Проверка.** `renv:::renv_lockfile_read("renv.lock")$Packages$renv$Version`
  → `1.3.1`, `packageVersion("renv")` → `1.3.1`,
  `renv:::renv_version_eq(...)` `FALSE` → `TRUE`. Bootstrap of the new pair in
  an empty directory prints `Bootstrapping renv 1.3.1` and loads 1.3.1; the
  same probe on `origin/main`'s pair loads 1.1.5. 191 package records are
  identical apart from `renv`, `R$Version` stays `4.6.1`.
- **Блокер.** None.
- **Следствие.** The lockfile was generated by `renv` 1.1.5 and now names
  1.3.1, so a future `renv::snapshot()` may reformat other records. With no
  `.Rprofile` the pin is the bootstrap and restore target, not an enforced
  runtime, so tests keep using `/opt/R-4.6.1`'s library.

Acceptance: the artefact reproduces the defect with the exact command it names
(`renv:::renv_version_eq` → `FALSE` and a bootstrap of `origin/main`'s
`renv/activate.R` loading 1.1.5) and shows it gone (`TRUE`, bootstrap loading
1.3.1).

## ENV-EMMEANS-MISSING-R3 — the `satterthwaite` fallback chain, measured (2026-12-10)

**Status: done (2026-12-10).** Owner: environment worker.

`shiny/common/blup_ranking.R:244` requests `lmer.df = "satterthwaite"`;
`emmeans` treats that as a preference. With `lmerTest` absent it prints
`Cannot use mode = "satterthwaite" because *lmerTest* package is not
installed` and continues, so the contrast runs under a df method the caller
did not ask for.

- **Правка.** No repo code changed. Measured the fallback chain in a private
  mount namespace, so the shared `/opt/R-4.6.1` library stayed intact:
  `lmerTest` hidden → `kenward-roger`, `df 169.001 .. 170.181`, `t.ratio`;
  `lmerTest` and `pbkrtest` hidden → `asymptotic`, `df = Inf`, `z.ratio`;
  current tree → `satterthwaite`, `df 169.996 .. 171.180`. Evidence:
  `docs/metrics/env-emmeans-missing-r3-2026-12-10.md`.
- **Проверка.** Same probe `fitBlupModels(checks = "Afina")` on
  `data/project_NO3` (211 rows, 36 cultivars, 34 Dunnett rows) in the three
  states above; a synthetic `lmer(y ~ g + (1|g))` returns
  `satterthwaite`, `df = 36`. `test-blup-ranking.R` FAIL 0/WARN 0/SKIP
  0/PASS 55 (9 tests, `checks` test included). `lmerTest` 3.2-1 is pinned in
  `renv.lock` (`Source: Repository`, `Repository: CRAN`).
- **Блокер.** None. `requireNamespace("lmerTest")` is TRUE and the requested
  df method is in force.
- **Следствие.** `df = Inf` needs both `lmerTest` and `pbkrtest` missing; with
  `pbkrtest` present the silent substitution is to Kenward-Roger instead.
  The backlog item is narrower than filed and still real: the df method is
  not recorded in any export — `R/sf_project_manifest.R` lists `lme4` and
  `emmeans` versions but not `lmerTest`, and the contrast frame carries `df`
  without the method label, so a reader cannot tell which df produced
  `p.value`. Changing that manifest schema is a separate decision for its
  owner.

Acceptance: the artefact reproduces the defect with the exact command it names
(states A and B in a private mount namespace, `df = Inf` with `z.ratio` in
state B) and shows it gone in the current tree (`satterthwaite`, `df ≈ 170`,
`t.ratio`).

## ENV-EMMEANS-MISSING-R2 — installed lme4 put back to the `renv.lock` pin (2026-12-10)

**Status: done (2026-12-10).** Owner: environment worker.

`renv.lock` pins `lme4` 1.1-37; the pinned interpreter had 2.0-6 installed.
The `emmeans` artefact listed `lme4 2.0.6 (already present)` and did not
report the mismatch, so its "pinned environment" claim did not hold for
`lme4`.

- **Правка.** Installed `lme4` 1.1-37 from the CRAN archive tarball into
  `/opt/R-4.6.1/lib/R/library`, moving the interpreter to the lock instead of
  the lock to the interpreter (2.0-6 needs `Rcpp (>= 1.1.1-1.1)` and
  `reformulas (>= 0.4.3.1)`, which the lock cannot satisfy). No `renv.lock`
  edit, no R source or test change. Evidence:
  `docs/metrics/env-emmeans-missing-r2-2026-12-10.md`.
- **Проверка.** Comparator over `jsonlite::fromJSON("renv.lock")` and
  `packageVersion("lme4")`: `lock: 1.1-37 installed: 2.0.6 match: FALSE`
  before (pre-fix tree preserved at `/var/tmp/r2-oldlib`), `installed: 1.1.37
  path: /opt/R-4.6.1/lib/R/library/lme4 match: TRUE` after. `lmerTest` 3.2-1
  still loads and `emmeans` reports `Degrees-of-freedom method:
  satterthwaite`, `df 169.996 .. 171.180` on `data/project_NO3`.
  `test-blup-ranking.R` FAIL 0/WARN 0/SKIP 0/PASS 55,
  `test-interface-blup-dr.R` 0/0/0/63, `test-sf-repeatability-reml.R` 0/0/0/29.
- **Блокер.** None for the `lme4` pin. Wider drift remains and is measured,
  not fixed: 100 of 172 common packages still differ in version (`shiny`,
  `dplyr`, `Matrix`, `Rcpp`, `reformulas`, …) and 19 locked packages are not
  installed (`checkmate`, `dbscan`, `e1071`, `multcomp`, `plotly`, …), so
  `renv::restore()` on a clean host still builds a different tree.
- **Следствие.** The lock now matches the interpreter for the package this
  row names, and the old artefact carries a correction pointer. The remaining
  100-version drift needs its own row and a full `renv::snapshot()` decision.

Acceptance: the artefact reproduces the defect with the exact command it names
(comparator `match: FALSE` against the preserved pre-fix tree) and shows it
gone (`match: TRUE`).

## ENV-EMMEANS-MISSING-R1 — a full `/tmp` makes Rscript exit 0 with empty stdout (2026-12-10)

**Status: done (2026-12-10).** Owner: environment worker.

`/tmp` is a 15 GB tmpfs and `/tmp/opencode` filled it to 100%. R creates
`tempdir()` before it evaluates anything, so `Rscript -e ...` printed nothing,
wrote nothing and exited 0; every literal probe command in a metrics artefact
returned 0 bytes, and a `testthat` file reported success from an empty run.

- **Правка.** No repo code changed. The defect is reproduced on a 256 K
  scratch tmpfs (`mount -t tmpfs -o size=256k`) with `TMPDIR` on it, and shown
  gone with `TMPDIR=/var/tmp/r1-tmp` on the disk partition. Nothing under
  `/tmp` was deleted: `/tmp/opencode` belongs to the running night
  orchestration and removing 14 G of in-flight files is destructive.
  Evidence: `docs/metrics/env-emmeans-missing-r1-2026-12-10.md`.
- **Проверка.** `TMPDIR=/var/tmp/r1-full Rscript -e 'cat("hello\n")'` → exit 0,
  0 stdout bytes, 0 stderr bytes; the same with `test_file(...)` → exit 0,
  0 bytes. `TMPDIR=/var/tmp/r1-tmp` → `hello` + `tempdir:
  /var/tmp/r1-tmp/RtmpOYniV2` (43 bytes). Host `df -h /tmp` → 15 G, 14 G used,
  743 M avail, 96%; `du -sh /tmp/opencode` → 14 G (`rt` 5.9 G,
  `f0214-marker-test.db` 1.5 G).
- **Блокер.** None for the finding. `/tmp` stays a 15 GB tmpfs with 743 M
  headroom and `/tmp/opencode` still holds 14 G; a run that starts while it is
  full silently reports success again.
- **Следствие.** R work must carry `TMPDIR` on the disk partition until the
  tmpfs is drained. No gate script pins `TMPDIR` today, so the empty-report
  path is still reachable from a normal `Rscript tests/testthat.R` call.

Acceptance: the artefact reproduces the defect with the exact command it names
(256 K tmpfs at 100%, `TMPDIR` on it, exit 0 with 0 stdout bytes) and shows it
gone under a disk-backed `TMPDIR`.

## CHORE-StatFaRmer-20261210 — weekly chore: tree, worktrees, debt, junk, lint, docs, artefacts, README, dead code (2026-12-10)

**Status: done (2026-12-10).** Owner: housekeeping worker.

Ten-item audit recovered from the programme rules (C-HOUSEKEEPING-AUDIT,
C-WORKTREE-BUDGET, T-DOCS-SLIM, C-MAIN-SYNC). Housekeeping only: no feature.

- **Правка.** Added `docs/INDEX.md` (every doc, ADR and metrics artefact; the
  16 records without a direct ROADMAP/test/script citation are marked historical
  with their sha256) and registered
  `CHORE-STATFARMER-20261210-DEAD-RE-VALIDATOR` for the one module that is never
  sourced. Local `main` fast-forwarded to `origin/main` `4d5f1b0`. Nothing was
  deleted and no branch was switched. Evidence:
  `docs/metrics/chore-statfarmer-2026-12-10.md`.
- **Проверка.** On the audit base `4d5f1b0` the first-pass index had 99 rows
  (17 docs, 4 ADRs, 78 metrics), 100 links, 0 broken, 62 direct citations (16
  uncited, unmarked) and **0** `historical` rows; the 16 historical rows with
  sha256 and the corrected 17/4/78 split are the rework `de35a90`, which is what
  the record reports.
  Otherwise: tree clean at start (0 dirty, 0 untracked); 1 worktree at an
  existing path (budget 8); 3 local branches, all 0 commits ahead of
  `origin/main`; no ignored directory above 100 MB (largest `data` 30 MB); 102
  R files parse with 0 errors. Re-measured on `origin/main` `ff47e02` (22
  commits later, index hand-maintained): same tree and worktree facts, 12 local
  branches all 0 ahead, 104 R files parse with 0 errors, 105 rows / 106 links /
  84 metrics / 68 cited / 16 historical rows still hash-matching. After this
  pass the branch index is 110 rows / 111 links / 89 metrics / 73 cited, once
  the two unrouted metrics files and the three close records gained rows.
  `verify_adr_register.R`, `verify_roadmap_fields.R` and
  `verify_blup_board_claims.R` exit 0; `test-blup-board-claims.R` passes 24.
- **Блокер.** None for the audit. `random_effects_validator.R` was unwired; it is
  sourced now and the decision is closed in
  `CHORE-STATFARMER-20261210-DEAD-RE-VALIDATOR` below. The remote
  feature branch `origin/feat/soy325-temporal-dr-biology` stays unmerged with no
  board row; it needs an owner decision (row + rebase, or delete).
- **Следствие.** The docs index is hand-maintained: a new doc adds its row in
  the same commit. README carries no measured counts (only versions and links),
  so item 8 is not applicable; the repo is not an R package, so there is no
  vignette count to hold.

Acceptance: each of the ten items has a state (fixed / task / not applicable)
with one line of evidence in `docs/metrics/chore-statfarmer-2026-12-10.md`; the
tree is clean; the worktree gate is green; targeted checks pass.

Closed again on 2026-12-10 as already implemented: the seam above is on
`origin/main`, so this pass adds no audit code. The board-facing record is
`docs/metrics/chore-statfarmer-20261210-2026-12-10.md` (the id-carrying path
differs from the canonical audit name); it names the drift between the audit
base and `ff47e02` and fixes the two index orphans
(`sf-re-validator-decide-2026-12-10.md`, `sf-trait-reduction-k-decide-2026-12-10.md`)
that had no row.

## CHORE-STATFARMER-20261210-DEAD-RE-VALIDATOR — the blocking-validation module was never sourced (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

Found by the weekly chore: `shiny/common/random_effects_validator.R` defines
`buildValidatedRandomEffects()`, and `shiny/common/model_resolver.R` calls it
behind `exists(..., mode = "function")`. Nothing ever sources the file, so the
guard was always false and the direct `(1|blocking)` fallback ran;
`internal/statfarmer-feature-seams.md` described the validation as active.

- **Правка.** Chose option (a) and wired it: `shiny/common/stats.R` now calls
  `src('random_effects_validator.R')` immediately before `model_resolver.R`, so
  `buildValidatedRandomEffects()` exists when the resolver runs. Added
  `tests/testthat/test-random-effects-validator.R` covering every drop reason
  (fewer than 3 levels, 50%+ tiny levels, 95%+ single level, `unit` excluded)
  and the resolver branch: auto mode drops an unsupported term and does not
  return `lmer`; `force_method = "lmer"` still fits a random intercept. The
  choice follows the 2026 agricultural LMM standard for random design factors
  (Chaka, Njuho, Piepho & Malela-Majika, *J. Agric. Sci.* 164:e28,
  doi:10.1017/S0021859626100653) under the parsimonious random-effects rule
  (Bates et al., arXiv:1506.04967) that unsupported terms must be removed
  rather than fitted singular. Evidence:
  `docs/metrics/sf-re-validator-decide-2026-12-10.md`.
- **Проверка.** `grep -rn "random_effects_validator" shiny` now prints
  `shiny/common/stats.R:20: src('anova.R'); ... src('random_effects_validator.R');
  src('model_resolver.R')`. The targeted file reports
  `FAIL 0 | WARN 0 | SKIP 0 | PASS 18`; the full gate
  `/opt/R-4.6.1/bin/Rscript tests/testthat.R` exits 0 with
  `FAIL 0 | WARN 1 | SKIP 0 | PASS 549` (531 before the row). Auto mode on an
  invalid 11-level blocking factor returns an `aov`/`lm` fit, not `lmer`; the
  forced path returns `lmer` with the synthetic `.batch` term in
  `getME(model, "flist")`.
- **Блокер.** None. `broom`, `car`, `carData`, `pbkrtest`, `quantreg`,
  `lubridate` and `tidyverse` were installed into the pinned R library because
  the already-shipped `model_resolver.R` loads them and the gate otherwise
  cannot source the file.
- **Следствие.** The app now applies the support screen before choosing a
  random intercept: an unsupported blocking factor is dropped, and auto mode
  falls back to `aov` instead of fitting `lmer`. Deleting the module was
  rejected because it would keep the unconditional `(1|blocking)` fit and
  remove a documented seam.

Acceptance: option (a) is implemented with a targeted test; the module is
sourced and both the drop and disable cases are asserted.

## F-SF-BLUP-MODEL-IDENT-ROW-02 — the `h2_entry`/`r_bar` API question is closed independently of the table term (2026-12-10)

**Status: done (2026-12-10).** Owner: documentation worker.

Orchestrator finding from `SF-BLUP-MODEL-IDENT-ROW`: the row still said callers
must derive `h2_entry`/`r_bar` because a model decision was pending; the shipped
`fitBlupModels()` returns both, so that text was stale independently of the
`(1|table_no)` question.

- **Правка.** No code change: `shiny/common/blup_ranking.R` already computes
  `r_bar` (harmonic mean of plants per genotype, lines 556-561) and `h2_entry`
  (lines 563-568) and returns both beside `h2` (lines 626-627), and the roxygen
  header names them (line 291). The stale paragraph survived in the evidence
  record `docs/metrics/f-sf-blup-soy325-03-2026-12-10.md`, which still asked
  whether the function should return the pair and told callers to derive it;
  it now marks the question closed in a paraphrase. The board guard was narrowed
  so a `-ROW-*` reconciliation section is not counted as a second model
  definition: `scripts/verify_blup_board_claims.R` excludes
  `SF-BLUP-MODEL-IDENT-ROW` headers before the one-section assertion, and the
  four guard tests target `SF-BLUP-MODEL-IDENT-01` explicitly.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript scripts/verify_blup_model_ident_soy325.R`
  exits 0 with `ALL CHECKS PASSED` and prints `r_bar: 3.000000`,
  `h2 plot basis: 0.820504`, `h2 entry mean: 0.932035` (lane A) and
  `0.593803` / `0.814319` (lane B). `grep -c 'callers must derive'` on the
  evidence record is 0 after the edit; the board row
  `F-SF-BLUP-SOY325-03` already carried the closed wording at base.
  `scripts/verify_blup_board_claims.R` exits 0 with `blup model sections: 1`,
  `model quotes: 2 of 2`, `lane B quotes: 3 of 3`; the guard file runs
  `FAIL 0 | WARN 0 | SKIP 0 | PASS 24`. Evidence:
  `docs/metrics/f-sf-blup-model-ident-row-02-2026-12-10.md`.
- **Блокер.** None.
- **Следствие.** The API question is closed on code, board and evidence record;
  a caller reads `h2_entry` and `r_bar` from the fit result and does not
  recompute them from `varcomp`. The stale text was independent of the model
  change: it would have been wrong even with `(1|table_no)` still in the formula.

Acceptance: closed with a measured artefact; the source lines, the verifier
output and the zero count for the stale phrase are quoted in
`docs/metrics/f-sf-blup-model-ident-row-02-2026-12-10.md`.

## F-SF-BLUP-BOARD-CLAIM-GUARD-01 — the board BLUP claims are now guarded by executable checks (2026-12-10)

**Status: done (2026-12-10).** Owner: documentation worker.

Orchestrator finding from `SF-BLUP-BOARD-CLAIM-GUARD`: before the guard,
`ROADMAP.md` was the only protection against a later row re-quoting the
superseded 0.909 entry-mean H2 or reopening the BLUP model decision; nothing
failed the gate on that drift. This row re-verifies the guard on the merged
board and records what each drift does.

- **Правка.** No code change: `scripts/verify_blup_board_claims.R`,
  `tests/testthat/test-blup-board-claims.R` and the `tests/testthat.R` wiring
  are already on the board (`a02fb09`, `4ded0fd`), and `db01903` narrowed the
  guard to exclude `SF-BLUP-MODEL-IDENT-ROW-*` headings. This row adds the
  board section and reworks the record
  `docs/metrics/f-sf-blup-board-claim-guard-01-2026-12-10.md`: the earlier
  `/tmp` probe table targeted the first `SF-BLUP-MODEL-IDENT` heading, which
  is now the `-ROW-02` section the guard ignores, so the negative evidence is
  the committed test file instead.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript scripts/verify_blup_board_claims.R`
  exits 0 on the live board and prints `blup model sections: 1`, `model
  decision lines: 0`, `stale 0.909 sections: 0`, `model quotes: 2 of 2`,
  `lane B quotes: 3 of 3`, `lane B app default: present`; the single counted
  section is `F-SF-BLUP-MODEL-IDENT-01` at `ROADMAP.md:349`. `Rscript
  tests/testthat/test-blup-board-claims.R` exits 0 with seven cases and 24
  assertions: one positive case, then six drift fixtures that each target
  `SF-BLUP-MODEL-IDENT-01` explicitly and assert `res$status == 1L` (missing
  heading, reopened decision line, unlabelled 0.909, missing 851.013, missing
  0.814319, missing `app default`). `grep -c verify_blup_board_claims
  tests/testthat.R` is 1, so the guard runs before `test_dir()`.
- **Блокер.** None. Two recorded limits: the guard reads only `ROADMAP.md`, so
  a flipped `apply_spatial` default stays green
  (`F-SF-BLUP-DEFAULT-LANE-CLAIM-GUARD-01-LIMIT`); and the `-ROW-*` exclusion
  means a reconciliation section can quote a wrong model number, accepted as
  deliberate because such rows must quote historical numbers while the single
  definition section stays pinned.
- **Следствие.** A later row that re-quotes the superseded H2, reopens the
  model decision or drops a lane-B quote from the definition section now fails
  the gate with a named token instead of relying on the prose. The full gate
  was last measured at FAIL 0 / PASS 510 on the guard branch; this row re-runs
  only the guard and its test file.

Acceptance: the guard exits 0 on the live board with `model quotes: 2 of 2`
and `lane B quotes: 3 of 3`; the committed test file asserts exit 1 for all
six drift fixtures, including the four named by the finding; the record is
`docs/metrics/f-sf-blup-board-claim-guard-01-2026-12-10.md`.
## F-SF-BLUP-DEFAULT-LANE-CLAIM-GUARD-01-LIMIT — the guard does not check the `apply_spatial = TRUE` code default (2026-12-10)

**Status: done (2026-12-10).** Owner: documentation worker.

Orchestrator finding from `F-SF-BLUP-DEFAULT-LANE-CLAIM-GUARD-01`: the board
guard is a documentation check. It cannot detect a source change that flips
`shiny/app/module_blup_ranking.R:65` away from `value = TRUE`, which would
decouple the shipped default from the lane B the board quotes.

- **Правка.** No code change: this row records the measured design limit. The
  probe copies the board, the guard and the module into `/tmp`, flips line 65
  to `value = FALSE`, and shows the guard still exits 0. Evidence:
  `docs/metrics/f-sf-blup-default-lane-claim-guard-01-limit-2026-12-10.md`.
- **Проверка.** `grep -c` in `scripts/verify_blup_board_claims.R` is 0 for
  `module_blup_ranking`, 0 for `apply_spatial` and 0 for `value = TRUE`; the
  only file the guard opens is `ROADMAP.md`. On the copied tree the guard
  prints `lane B quotes: 3 of 3` and `lane B app default: present` and exits 0
  both before and after the flip, so the shipped default moved from lane B
  (`0.814319`) to lane A (`0.932035`) with no gate change.
- **Блокер.** None. The guard works as designed; the limit is that board text
  and source defaults are not coupled. A source check is a separate row.
- **Следствие.** The guard protects the prose, not the code. If the default is
  flipped, the app ships the spatial-off lane while the board still calls lane
  B the app default; only a check that reads the module default and compares
  it to the board quote would catch that.

Acceptance: the limit is measured on a mutated copy — the guard exits 0 with
the default flipped — and the record is
`docs/metrics/f-sf-blup-default-lane-claim-guard-01-limit-2026-12-10.md`.
## F-SF-TRAIT-REDUCTION-SOY325-03 — three PlantEye columns are zero-variance after plant collapse (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

Orchestrator finding from `SF-TRAIT-REDUCTION-SOY325`: the reducer drops
`lightness_0_0_percent`, `lightness_100_100_percent` and
`saturation_0_0_percent`, so 62 offered traits become 59 used traits. This row
measures whether the drop loses information.

- **Правка.** No code change. A one-off probe (quoted in the record) mirrors
  the reducer's own path — collapse all 62 traits to one row per plant, take
  the 970 complete cases, compute `sd` per trait — and also reads the same
  three columns in the raw 2976-row table. The canonical generator
  `scripts/validate_trait_reduction_soy325.R` re-ran in an isolated root, so no
  merged artefact was rewritten. Evidence:
  `docs/metrics/f-sf-trait-reduction-soy325-03-2026-12-10.md`.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript scripts/validate_trait_reduction_soy325.R`
  in the isolated root exits 0, prints `n_traits 59 n_plants 984 k90 11
  cum90 0.9137`, and its JSON reports `n_traits_input 62`, `n_traits 59`,
  `dropped_zero_var lightness_0_0_percent, lightness_100_100_percent,
  saturation_0_0_percent`. The probe prints, for each of the three, raw
  `n=2976 miss=44 uniq=1 sd=0 range=[0,0]` and collapsed `miss=14 uniq=1
  sd_all=0 sd_cc=0 range=[0,0]`; all 2910 complete-case values are exactly 0.
  The smallest kept-trait `sd` is 0.0264029, so the cut is a clean zero/nonzero
  split, and none of the three is a design ID.
- **Блокер.** None. The three columns are already constant zero in the raw
  table; the collapse preserves the constant, it does not create it. If a
  future screen populates them, the reducer will keep them and the count
  returns to 62.
- **Следствие.** Dropping the three is lossless on this screen: they carry no
  information before or after plant collapse, so 62 to 59 is a property of the
  data, not reducer tuning. Any later report that pins 59 traits must name the
  soy-325 screen and its aggregation.

Acceptance: closed with a measured artefact; the zero-variance claim is shown
on both the raw rows and the collapsed complete-case rows, and the canonical
generator reproduces the 62 → 59 count.

## SF-TRAIT-REDUCTION-SOY325 — trait reduction validated on the real 325-cultivar soybean screen (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

Validation of `reduceTraitsPCA()` on the real 325-cultivar soybean screen
(`project_2025-07-14_b51-91_soy`, 2976 plant × time rows, 76 columns). The
shipped reducer is covered on a 4-trait synthetic frame; this row covers it on
62 numeric PlantEye traits collapsed to one row per plant.

- **Правка.** Added `scripts/validate_trait_reduction_soy325.R` (one command:
  `/opt/R-4.6.1/bin/Rscript scripts/validate_trait_reduction_soy325.R`). It
  loads the merged table, collapses all four dbscan clusters with
  `collapsePlantsBySelectedTimes(..., metrics = "mean")`, runs
  `reduceTraitsPCA()` on every eligible numeric trait, asserts the design-ID
  contract, and benchmarks sparse PCA (`sparsepca` 1.0.0, l0/ZeroNet),
  varimax factor analysis (`psych` 2.6.9) and correlation clustering. Added
  `timestamp` to `.sf_dr_design_cols` and one targeted test in
  `tests/testthat/test-trait-reduction.R`; no reducer logic changed.
- **Проверка.** 62 numeric traits offered, 59 used after dropping
  `lightness_0_0_percent`, `lightness_100_100_percent`,
  `saturation_0_0_percent`; 984 plants (970 complete cases). k = 11 components
  reach cumulative 0.9137 (PC10 0.8968); PC1 0.3127, PC2 0.1937, PC3 0.1447,
  PC1–PC3 0.6512. Runtime 33.1 s collapse, 0.1 s reducer, 34.3 s total.
  `out$meta$trait_cols` has no design IDs, `out$plant_df_with_pcs` keeps 984
  rows with `unit`/`cultivar`. Sparse l0 at alpha 0.0225 keeps 5/6/5 traits
  with 3-PC variance 0.6211 (95.4% of dense) and congruence
  0.982/0.874/0.896; varimax FA keeps 53/59 salient traits; clustering gives
  4 groups + 3 singletons. Sources followed: SP-SPCA 2026
  (arXiv:2603.13806) and the 2026 Nordic wheat multi-sensor redundancy study
  (doi:10.1016/j.atech.2026.102833). Evidence:
  `docs/metrics/sf-trait-reduction-soy325-2026-12-10.md`.
- **Блокер.** None. Plant-level PCA contains table/repeat variation by design;
  this row validates the reducer, not genetic ranking.
- **Следствие.** Sparse PCA is materially more interpretable than the dense
  default (5/6/5 traits per PC at 95.4% of the dense 3-PC variance) but the
  shipped default stays dense PCA: the pre-registered stability rule gives
  `spread: 6` (k90 = 11 / 10 / 16 for mean / auc / peak), so the count is not
  stable across aggregations and `decision: dense` follows; see
  `SF-TRAIT-REDUCTION-K-DECIDE`. Dense PCA remains the 90%-variance reference
  at k = 11.

## F-SF-TRAIT-REDUCTION-SOY325-01 — sparse l0 PCA is materially more interpretable than the dense default on the real soy-325 table (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

Orchestrator finding from `SF-TRAIT-REDUCTION-SOY325`: dense PC1-PC3 are
59-trait blends (max abs loading 0.295), so no trait passes 0.30 on any dense
axis; sparse l0 at alpha 0.0225 names 5/6/5 traits while keeping 95.4% of the
dense 3-PC variance (0.6211 vs 0.6512), with congruence 0.982/0.874/0.896.
Varimax FA keeps 53/59 salient traits, so it is not more compact.

- **Правка.** No code change: the reducer and the sparse comparison are already
  in `scripts/validate_trait_reduction_soy325.R` (`7c21d7c`). This row records
  the finding with its own reproduced run instead of re-deriving the table.
  Evidence: `docs/metrics/f-sf-trait-reduction-soy325-01-2026-12-10.md`.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript scripts/validate_trait_reduction_soy325.R`
  in an isolated root (symlinked `data`/`shiny`, no repo writes) exits 0 and
  prints `n_traits 59 n_plants 984 k90 11 cum90 0.9137`; the JSON reports
  `sparse.alpha 0.0225`, `sparse.nnz 5 6 5`, `sparse.pve3 0.62107731`,
  `sparse.congruence 0.98233746 0.87413287 0.89585092`,
  `factor_analysis.salient_traits 53`, `pve3 0.65120099`. The generated
  markdown is identical to the merged artefact except the runtime line.
- **Блокер.** None. The sparse l0 problem is nonconvex; the fixed grid and the
  95% variance floor make the selection reproducible, not globally optimal.
- **Следствие.** The sparse l0 view stays the interpretable companion and dense
  PCA stays the deterministic default; no shipped default changed.

Acceptance: closed with a measured artefact; the positive claim, the 95.4%
variance retention and the FA non-compactness are quoted from a reproduced run.

## F-SF-TRAIT-REDUCTION-SOY325-02 — the 90% cut lands on k = 11 because PC10 reaches only 0.8968 (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

Orchestrator finding from `SF-TRAIT-REDUCTION-SOY325`: cumulative variance at
PC11 is 0.9137, just over the 0.90 floor; any later change to the trait set or
aggregation metric can move the reported k by one component.

- **Правка.** No code change. This row records the borderline and measures it:
  the same screen is collapsed with `auc` and `peak` instead of `mean`, and the
  90% cut moves. The probe is a one-off `/tmp` script, quoted in full in the
  record; committed evidence is
  `docs/metrics/f-sf-trait-reduction-soy325-02-2026-12-10.md`.
- **Проверка.** The generator prints `k90 11 cum90 0.9137`; PC10 is 0.8968
  (0.0032 below the floor), PC11 adds 0.0169 (margin 0.0137). The aggregation
  probe prints `metric auc: n_traits 59 n_complete 984 k90 10 cum90 0.91
  pc9 0.8914` and `metric peak: n_traits 59 n_complete 970 k90 16 cum90
  0.9068 pc15 0.8951` (4-dp values in the record).
- **Блокер.** None. The probe is not committed because it repeats the same 35 s
  data load for a one-off measurement; its command and output are in the record.
- **Следствие.** k = 11 is a mean-aggregation number with a 0.0137 margin; a
  report must name the aggregation beside k. The parent caveat stays and no
  threshold is changed.

Acceptance: closed with a measured artefact; k and its margin are quoted, and
the aggregation probe shows the one-component move.

## SF-TRAIT-REDUCTION-K-DECIDE — the sparse component count is rejected by the pre-registered stability rule (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

The parent row `SF-TRAIT-REDUCTION-SOY325` said the shipped default stayed
dense PCA until a stable sparse component count was chosen and no task owned
that choice. The three k90 values (mean 11, auc 10, peak 16) show the count
moves with the aggregation summary, so this row closes the decision with a
rule that was registered before the measurement.

- **Правка.** Added `scripts/verify_trait_reduction_k_choice.R`. It loads the
  same merged soy-325 table, collapses it with `mean`, `auc` and `peak`, runs
  the shipped dense `reduceTraitsPCA()`, and applies the named constant
  `STABILITY_RULE`: `stable iff the mean/auc/peak k90 spread is <= 1, k* =
  ceiling(mean of the three k90 values), and each sparse PC at k* keeps >=
  0.85 congruence with its dense counterpart`. The rule is quoted verbatim in
  the record under `## Rule` before the measurement. No reducer code changed
  (outcome b). Evidence:
  `docs/metrics/sf-trait-reduction-k-decide-2026-12-10.md`.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript
  scripts/verify_trait_reduction_k_choice.R` exits 0 and prints `metric mean:
  k90 11 cum90 0.9137`, `metric auc: k90 10 cum90 0.91`, `metric peak: k90
  16 cum90 0.9068`, `spread: 6`, `decision: dense`. The script states
  `set.seed(20261210)` for any sparse fit. `git diff --stat -- shiny` is empty
  and the retired deferral phrase no longer occurs in `ROADMAP.md` (grep count
  0).
- **Блокер.** None. Sparse is rejected for this table, not proven useless:
  the 0.85 congruence test and any sparse refit are skipped because the first
  conjunct (spread <= 1) already fails; a later trait set or aggregation could
  pass it and reopen the choice with the same rule.
- **Следствие.** Dense PCA is the decided default with the rule and the three
  k90 values named; a report must still name the aggregation beside k because
  the cut spans 10-16. Sparse l0 at alpha 0.0225 stays a benchmarked companion
  (nnz 5/6/5, pve3 0.6211), not a shipped method.

Acceptance: the decision is measured by one committed script, the rule precedes
the numbers in the record, and no reducer code changed.

## F-SF-BLUP-DEFAULT-LANE-CLAIM-GUARD-01 — the board guard pins the shipped spatial-on lane B, not only lane A (2026-12-10)

**Status: done (2026-12-10).** Owner: documentation worker.

Orchestrator finding from `SF-BLUP-DEFAULT-LANE-CLAIM-GUARD`: the
`F-SF-BLUP-MODEL-IDENT-01` section quotes lane B (`243.138`, `0.593803`,
`0.814319`, "app default") as the shipped app default, but
`scripts/verify_blup_board_claims.R` checked only lane A (`851.013`,
`0.932035`). A later row could delete lane B or its "app default" label and
stay green, reopening redteam point (a): a spatial-off lane read as the shipped
model.

- **Правка.** `scripts/verify_blup_board_claims.R` keeps rules (a)–(d) and
  adds rule (e): the single model section must quote `243.138`, `0.593803` and
  `0.814319` and the case-insensitive phrase `app default`, while rule (f)
  keeps the lane-A quotes `851.013` and `0.932035`. The drift error names each
  missing token, so the process exits 1. `tests/testthat/test-blup-board-claims.R`
  adds two negative fixtures (drop `0.814319`; drop `app default`) on a mutated
  copy of the live board. This row adds the board section and the measured
  record `docs/metrics/f-sf-blup-default-lane-claim-guard-01-2026-12-10.md`.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript scripts/verify_blup_board_claims.R`
  exits 0 with `lane B quotes: 3 of 3` and `lane B app default: present`
  beside `model quotes: 2 of 2`; the lane-A check still passes. Deleting
  `0.814319` exits 1 with `missing token(s) in the BLUP model section:
  0.814319`; deleting `app default` exits 1 with `...: app default`.
  `/opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R` reports
  `sections: 50`, `nonuniform: 0`, and `testthat::test_file()` passes
  `test-blup-board-claims.R` and `test-roadmap-fields.R`.
- **Блокер.** None. The guard is a board check only; it does not read the
  `apply_spatial = TRUE` code default, by design.
- **Следствие.** The board cannot drop the shipped spatial-on lane B or its
  "app default" label while lane A still passes, so the redteam (a) misreading
  cannot reopen silently. The `apply_spatial` code default stays outside this
  guard and needs a separate source check if that coupling is wanted.

Acceptance: the guard exits 0 on the live board with lane B quoted 3 of 3 and
`app default` present; removing either lane B or its label exits 1 naming the
missing token; the negative fixtures pass; the record is
`docs/metrics/f-sf-blup-default-lane-claim-guard-01-2026-12-10.md`.

## F-SF-BLUP-MODEL-IDENT-01 — the shipped BLUP model no longer aliases genotype with table (2026-12-10)

**Status: done (2026-12-10).** Owner: documentation worker.

Orchestrator finding from `SF-BLUP-MODEL-IDENT`: every cultivar sits on exactly
one table on the soy-325 screen, so the table main effect is aliased with
genotype (fixed design `~ cultivar + table` is rank deficient by 40 = tables −
1). The 618.8/240.5 variance split is a ridge artefact (sum 859.236 vs no-table
851.013, 0.97%), `cor(BLUP − BLUE, table ranef) = −0.9866`, and the table term
reorders cultivars across tables (14/20 top-20 overlap, rho 0.888). This row
records the fix, the measurement and the remaining shipped description that
still advertised the term.

- **Правка.** The model fix landed in `d120147`: `fitBlupModels()` detects that
  every genotype occurs on one table level, sets
  `meta$geno_nested_in_table = TRUE`, omits `(1|table_no)` and explains it in
  `meta$table_re_note`; the term is still kept when genotype and table are
  crossed (mini fixture, `project_NO3`). This row adds the board section, the
  measured record `docs/metrics/f-sf-blup-model-ident-01-2026-12-10.md`, and
  corrects the BLUP "About" tab, which still printed the unconditional
  `+ (1|table_no)` model; it now states the crossed/nested rule. The two design
  notes (`docs/statfarmer-dr-and-blups-design.md`,
  `docs/statfarmer-dr-blups-handoff.md`) gain a stale-model note beside the
  pre-fix formula, and the older `SF-BLUP-MODEL-IDENT` artefact cross-references
  this F-row record and names the component as cultivar+batch, so the two are
  not read as duplicates and 851.013 is not read as genetic variance. The check
  script now measures both lanes: `apply_spatial = FALSE` (the SF-row design
  comparison) and `apply_spatial = TRUE` (the BLUP tab default, line 65).
- **Проверка.** `/opt/R-4.6.1/bin/Rscript scripts/verify_blup_edge_shrinkage_soy325.R`
  reproduces the pre-fix defects: fixed design 365 columns / rank 325 /
  deficiency 40, vg 618.781 + vt 240.454 (sum 859.236) vs no-table vg 851.013
  (0.97%), rho 0.888, 14/20 overlap, `var(BLUP)/var(BLUE)` 0.560,
  `cor(BLUP − BLUE, table ranef)` −0.9866, within-table rho 1.0000 in 41/41.
  `/opt/R-4.6.1/bin/Rscript scripts/verify_blup_model_ident_soy325.R` passes
  `stopifnot()` on both identified-term lanes. Spatial off (lane A): formula
  `mean ~ (1|cultivar) + (1|repeat)`, cultivar+batch 851.013, repeat 2.991,
  residual 186.170, `h2` 0.820504, `h2_entry` 0.932035, rho 1.0000, 20/20,
  `var(BLUP)/var(BLUE)` 0.8687, within-table rho 1.0000 in 41/41. Spatial on,
  the app default (lane B): `mean_spat_resid ~ (1|cultivar) + (1|repeat)`,
  cultivar+batch 243.138, repeat 0.544, residual 166.321, `h2` 0.593803,
  `h2_entry` 0.814319. Both lanes omit `(1|table_no)`; the plot-basis `h2` is
  now pinned in each lane.
  `testthat::test_file("tests/testthat/test-blup-ranking.R")` passes the nested
  fixture (table term absent, `vg`/BLUPs equal to a fit with the column
  deleted), and `scripts/verify_roadmap_fields.R` reports `nonuniform: 0`.
  Re-verified on `origin/main` `427b0ce` (2026-12-10): both scripts still exit
  0, `tests/testthat.R` exits 0 (`PASS 520`), and the reconciled SOY325 rows
  still label the 0.909 lane `superseded`; see
  `docs/metrics/f-sf-blup-model-ident-row-01-2026-12-10.md`.
- **Блокер.** None. A fixed `table_no` term was considered and rejected: it is
  rank deficient by construction and identifies only `cultivar + table`.
- **Следствие.** The shipped BLUP is one identified genotype+batch effect; the
  ridge split, the 0.888 rank correlation and the 14/20 top-20 overlap are no
  longer what the app reports. The 851.013 (spatial off) and 243.138 (spatial
  on) components still contain the aliased table share: dropping the term
  removes the arbitrary split and the table-induced reordering, not the
  confounding, and the H² values are design H², not genetic. The design notes
  keep their historical formula but now name the shipped rule.

Acceptance: the pre-fix defects and the identified-term numbers reproduce from
the named commands on both lanes (spatial off and the app-default spatial on);
the record names the component as cultivar+batch, not genetic; the shipped
"About" text matches the conditional table term; the record is
`docs/metrics/f-sf-blup-model-ident-01-2026-12-10.md`.

Closed 2026-12-10 as already implemented, with no model change: the two
sub-findings are covered by the lane split and the naming above.
`F-SF-BLUP-MODEL-IDENT-01-3` (the shipped lane is the spatial-on default set at
`shiny/app/module_blup_ranking.R:65`; `851.013`/`0.932035` is lane A and
`243.138`/`0.814319` is the shipped lane B) and `F-SF-BLUP-MODEL-IDENT-01-4`
(`851.013` and `243.138` are genotype+batch, design H², not genetic variance)
were re-checked on `origin/main` `ff47e02`. Records:
`docs/metrics/f-sf-blup-model-ident-01-3-2026-12-10.md` and
`docs/metrics/f-sf-blup-model-ident-01-4-2026-12-10.md`; both re-ran the check
scripts with no drift.

## F-SF-BLUP-DR-ROW-STALE-1 — the "28 sections" acceptance is base-relative, measured on three trees (2026-12-10)

**Status: done (2026-12-10).** Owner: documentation worker.

`SF-BLUP-DR-ROW`'s acceptance said `grep -c '^## ' ROADMAP.md` = 28. That was
true on the row's base `91b5bd5`, but the 23 merges up to `docs/f-adr-backfill-2`
(`60bc3a2`) added 19 sections (BLUP/soy/convergence findings, the
field-taxonomy dup rows, exit-code and ADR rows), so the same command returns
47 there. A section count is tree-relative; it cannot hold after later merges
unless the base commit is named.

- **Правка.** Anchored the sentence to the row's base tree: `91b5bd5` returns
  28, `origin/main` `859509f` returns 47. Added this row. No other text, code
  or test changed.
- **Проверка.** `grep -c '^## ' ROADMAP.md` = 28 at `91b5bd5`, 47 at
  `60bc3a2`, 47 at `origin/main` `859509f`, and 48 on this branch after the
  row is added. `scripts/verify_roadmap_fields.R` prints `sections: 48`,
  `uniform: 48`, `nonuniform: 0`, and
  `testthat::test_file("tests/testthat/test-roadmap-fields.R")` passes on the
  same tree. Full record:
  `docs/metrics/f-sf-blup-dr-row-stale-1-2026-12-10.md`.
- **Блокер.** None for the measurement. The merge-order question is answered by
  history: `859509f` merged `docs/sf-blup-dr-row-stale` after the ADR-backfill
  rows, so the branch content now sits on `main` on top of 47 sections.
- **Следствие.** A reader on `main` no longer reads a 28 that is false there;
  the quoted count now names its base commit. Future section-count acceptance
  text should either name the base or use the shape check
  (`scripts/verify_roadmap_fields.R`) instead of an absolute count.

Acceptance: the quoted count is stated against a named commit and reproduces
on three trees; `scripts/verify_roadmap_fields.R` reports `nonuniform: 0` on
the branch; the record is
`docs/metrics/f-sf-blup-dr-row-stale-1-2026-12-10.md`.

## F-ADR-BACKFILL-2 — a gate guard for the ADR register (2026-12-10)

**Status: done (2026-12-10).** Owner: documentation worker.

The register added by `SF-ADR-BACKFILL` had no executable guard:
`scripts/verify_roadmap_fields.R` reads only `ROADMAP.md`, so a renamed ADR
file, a removed README link, a missing record heading or a renamed board
heading left a dead reference that no test caught, and the acceptance check
(`ls docs/adr/ADR-*.md | wc -l`) was manual. This row adds one deterministic
script and runs it from the repository gate; it changes no ADR record and no
decision.

- **Правка.** Added `scripts/verify_adr_register.R`, which asserts that the
  record glob and the README index agree, every README link resolves, each
  record has exactly `Status`, `Context`, `Decision` and `Consequences` with
  non-empty bodies, and every quoted `> ROADMAP.md:` line exists verbatim;
  added `tests/testthat/test-adr-register.R` with one negative fixture per
  drift. `tests/testthat.R` runs the guard before `test_dir()`, and this row
  is added to the board. Artefact:
  `docs/metrics/f-adr-backfill-2-2026-12-10.md`.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript scripts/verify_adr_register.R` exits
  0 at 4 records, 4 README links, 4/4 records with the four headings and 5/5
  quotes resolving. `testthat::test_file("tests/testthat/test-adr-register.R")`
  passes, and `tests/testthat.R` fails when any of the four drift cases is
  injected.
- **Блокер.** None. The register and its five quotes already exist; the gap was
  only that nothing executed a check against them.
- **Следствие.** A dead ADR reference now fails the suite instead of waiting for
  a reader; adding a record requires its README row in the same change, and
  changing a board heading requires updating the quote.

## SF-ADR-BACKFILL — four decisions moved from the board into an ADR register (2026-12-10)

**Status: done (2026-12-10).** Owner: documentation worker.

StatFaRmer had no `docs/adr/`. Four decisions that govern code lived only in
this file and in `docs/plans/2026-12-08-s1-s4-phenotype-api.md`: the S1
six-column phenotype contract, the C-locale radix sort, the I2 four-stage run
registry and the REML ICC for unbalanced scans. A reader could see what changed
and how it was checked, but not why the design is what it is, so a later worker
could reopen a closed question. This row adds the register and does not change
any code, test, script, config or dependency.

- **Правка.** Documentation only: `docs/adr/README.md` (chosen template plus the
  four-record index), `docs/adr/ADR-0001-s1-six-column-phenotype-contract.md`,
  `docs/adr/ADR-0002-c-locale-radix-sort.md`,
  `docs/adr/ADR-0003-i2-four-stage-run-registry.md`,
  `docs/adr/ADR-0004-reml-icc-unbalanced-scans.md`, and this row. The artefact
  at `docs/metrics/sf-adr-backfill-2026-12-09.md` records the standard chosen,
  the five `sha256` values and the commands.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R`
  exits 0 at 46/46 uniform, each label 46/46. `ls docs/adr/ADR-*.md | wc -l`
  gives 4; each record has `Status`, `Context`, `Decision` and `Consequences`,
  names its `R/` file and `tests/testthat/` file, and quotes the matching
  heading of this board. Every README link resolves to one of the four files.
  `testthat::test_file()` on `test-sf-export-gwas.R`,
  `test-sf-project-manifest.R`, `test-sf-run.R` and
  `test-sf-repeatability-reml.R` passes, so each record still describes the
  code it governs. Evidence: `docs/metrics/sf-adr-backfill-2026-12-09.md`.
- **Блокер.** None. The decisions were already accepted and merged; the only
  gap was that no record stated the rationale, and the source facts for all
  four are in this file plus the merger commits, so nothing had to be
  re-decided.
- **Следствие.** The register is now the place a new worker reads before
  reopening a contract, a sort order, a stage order or an estimator; the board
  stays the place to see state and proof, and each ADR names the board heading
  so the two cannot drift silently.

## TESTTHAT-EXIT-CODE — the red-suite exit code is already fixed; measured per case (2026-12-10)

**Status: done (2026-12-10).** Owner: environment worker.

Orchestrator finding from `SF-BLUP-DR-ROW: Record BLUP and trait reduction in
ROADMAP with acceptance`: `test_dir()` used `stop_on_failure = FALSE` and the
entrypoint discarded the result, so a seven-failure suite exited 0. The defect
is real but already closed: `37f4e03` (`F-ENV-PSYCH-MISSING-03`) replaced the
discarded call with an explicit `quit(status = 1)`, and the row
`ENV-PSYCH-MISSING-03` below records it. This row does not rewrite the fix; it
re-measures the current `main` with the pinned interpreter and records the
re-dispatch.

- **Правка.** Documentation only: this row plus the artefact at the task path
  `docs/metrics/testthat-exit-code-2026-12-10.md`, which is a symlink to the
  `f-` name `docs/metrics/f-testthat-exit-code-2026-12-10.md` (one measurement,
  two names, same pattern as `F-ROADMAP-FIELD-TAXONOMY`). `tests/testthat.R`
  is already the fixed entrypoint (`37f4e03`); no test, script, config or
  dependency changes.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript tests/testthat.R` on this branch
  prints `[ FAIL 0 | WARN 1 | SKIP 1 | PASS 463 ]` and exits 0. The same real
  entrypoint on three controlled trees under
  `/tmp/opencode/testthat-exit-code/cases` gives exit 1 / 1 / 0 for
  fail / error / green, against the pre-fix entrypoint
  (`37f4e03^:tests/testthat.R`) which gives exit 0 / 0 / 0 for the same
  trees: red detection 2/2 after, 0/2 before, no false positive. Evidence:
  both artefact names resolve to one 100644 blob:
  `testthat-exit-code-2026-12-10.md` is the 120000 symlink and
  `f-testthat-exit-code-2026-12-10.md` its target.
- **Блокер.** None. The 7 failures from the original run were the missing
  `psych` package (`ENV-PSYCH-MISSING`), fixed by `686bf44`; the current suite
  is green, so the exit-1 path is proved on controlled failing and erroring
  trees instead of by re-triggering the incident.
- **Следствие.** The finding is closed by the merged fix and this re-measured
  proof; an exit-code-only CI gate now rejects a red suite. No code path
  changed in this run, so the suite's pass/fail decision is untouched.

## F-ROADMAP-FIELD-TAXONOMY-DUP-3-1 — the merged DUP row states the symlink direction backwards (2026-12-10)

**Status: done (2026-12-10).** Owner: roadmap worker.

Orchestrator finding from `F-ROADMAP-FIELD-TAXONOMY-DUP-3`: the merged row
`F-ROADMAP-FIELD-TAXONOMY-DUP` called
`docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md` the symlink and
`f-roadmap-field-taxonomy-2026-12-10.md` its target, so the `f-` path would
point at itself. `git ls-tree 65647fc docs/metrics/` shows the reverse: the old
`roadmap-field-taxonomy-2026-12-10.md` is the 120000 symlink and the `f-` path
is the 100644 blob. Both names resolve, so the link is sound and only the
sentence is wrong. This row corrects it; the artefact records the commands that
prove the direction.

- **Правка.** Documentation only: corrected the `Блокер` sentence in
  `F-ROADMAP-FIELD-TAXONOMY-DUP` so the old path is the symlink and the `f-`
  path is the real file, and added this row plus
  `docs/metrics/f-roadmap-field-taxonomy-dup-3-1-2026-12-10.md`. No file,
  symlink, script, test, config or dependency change.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R`
  exits 0 at 44/44 uniform, each label 44/44;
  `testthat::test_file('tests/testthat/test-roadmap-fields.R')` passes.
  Direction: `git ls-tree 65647fc docs/metrics/` gives 100644 blob `33a237d` on
  the `f-` path and 120000 blob `1f4345d` on the old path; `readlink` on the old
  path prints `f-roadmap-field-taxonomy-2026-12-10.md`; both names share inode
  1721323 and md5 `266c5999…`. `grep -n "is a symlink to" ROADMAP.md`
  returns two lines: the corrected `Блокер` sentence and this `Проверка` line
  itself. Evidence:
  `docs/metrics/f-roadmap-field-taxonomy-dup-3-1-2026-12-10.md`.
- **Блокер.** None. The sentence was the only defect: `git ls-tree 65647fc` and
  `readlink` resolve both names to the one 100644 blob, and the correction
  changes no path.
- **Следствие.** The merged row now names the real file and the alias in the
  right order, so a reader following it lands on the 100644 blob without a
  self-referential symlink claim. The DUP-3 row's own wording stays as the
  historical record of the inversion it found.

## F-ROADMAP-FIELD-TAXONOMY-DUP-3 — `65647fc` created a second path instead of renaming (2026-12-10)

**Status: done (2026-12-10).** Owner: roadmap worker.

Orchestrator finding from `F-ROADMAP-FIELD-TAXONOMY-DUP`: `git show --summary`
on `65647fc` reports `create mode 100644
docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md` plus `mode change 100644
=> 120000 docs/metrics/roadmap-field-taxonomy-2026-12-10.md`, not a rename. The
old path was not deleted; it was retyped to a symlink, so git had no deletion
to pair with the new file and counted all 146 artefact lines as additions. One
measurement now sits behind two names, which is what makes the duplicate row
look like distinct work. The symlink is kept because the merged ROADMAP row
cites the old path, so deleting it would break that reference; the artefact
records both paths resolving to one file.

- **Правка.** Documentation only: this row plus
  `docs/metrics/f-roadmap-field-taxonomy-dup-3-2026-12-10.md`. No file, symlink,
  script, test, config or dependency change; the artefact tree is untouched.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R`
  exits 0 at 43/43 uniform, each label 43/43;
  `testthat::test_file('tests/testthat/test-roadmap-fields.R')` passes. Git:
  `git show --numstat --format='' 65647fc` gives 146/0 on the new path and 1/146
  on the old one, `git show --summary 65647fc` gives create + mode change, and
  `git diff --name-status 65647fc^ 65647fc` gives `A` + `T`, unchanged under
  `-M`. The blob is one object: `65647fc^:docs/metrics/roadmap-field-taxonomy-2026-12-10.md`
  and `65647fc:docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md` are both
  `33a237d`, 146 lines, 0 differing lines. `readlink` gives
  `f-roadmap-field-taxonomy-2026-12-10.md`; both names share inode 1721323 and
  md5 `266c5999…`. `docs/metrics`: 52 paths, 51 distinct contents, 1 content
  behind 2 names. Evidence:
  `docs/metrics/f-roadmap-field-taxonomy-dup-3-2026-12-10.md`.
- **Блокер.** None for the documentation property. The merged DUP row states the
  direction backwards ("the merged artefact `f-roadmap-field-taxonomy-…` is a
  symlink to `f-roadmap-field-taxonomy-…`"); the artefact records the inversion
  and does not rewrite the merged row, because merged rows are historical
  records and both references still resolve.
- **Следствие.** The 146 lines were never re-authored: `git show` inflates the
  path rename to a 146-line copy, so the DUP row's "one measurement, one
  artefact" claim needs `readlink` or a blob comparison to verify. The duplicate
  family now has 7 ROADMAP rows and 8 artefact names behind 7 files; the guard
  still holds at 43/43.

## F-ROADMAP-FIELD-TAXONOMY-DUP-1-GUARD — the field guard works but nothing calls it (2026-12-10)

**Status: done (2026-12-10).** Owner: roadmap worker.

Orchestrator finding from `F-ROADMAP-FIELD-TAXONOMY-DUP-1`: the merged DUP
run added `scripts/verify_roadmap_fields.R`, which fails on field drift, but a
grep finds no caller outside its own header, the artefacts and the ROADMAP
rows. Drift is caught only if someone remembers to run the command; the
repository gate does not enforce the four-field taxonomy. Wiring it into an
existing check is a code change beyond this docs task.

- **Правка.** Documentation only: this row plus
  `docs/metrics/f-roadmap-field-taxonomy-dup-1-guard-2026-12-10.md`. No script,
  test, config or dependency change.
- **Проверка.** `grep -rn verify_roadmap_fields --exclude-dir=.git .` returns
  only the script's own header, the two DUP artefacts and the ROADMAP rows;
  `grep -c verify_roadmap_fields` is 0 in `tests/testthat.R`, every
  `tests/testthat/*.R` and `scripts/reproduce.R`.
  `/opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R` exits 0 at 39/39
  on `origin/main` `4d21bb1`, and exits 1 at 38/39 on a copy with one `Блокер`
  renamed `Blocker`.
- **Блокер.** The repository gate `tests/testthat.R` never invokes the guard,
  and no CI workflow exists (`.github/` is absent). Proof:
  `grep -rn verify_roadmap_fields tests/testthat.R tests/testthat scripts/reproduce.R`
  returns nothing, and `grep -rn ROADMAP tests/testthat.R tests/testthat scripts/reproduce.R`
  returns nothing. Wiring it in is a code change, so this docs task records a
  named blocker instead of fixing it.
- **Следствие.** Field drift is still caught only by a manual run, and the
  gate stays green on a drifted `ROADMAP.md`. A follow-up code task must add
  the guard to `tests/testthat.R` or a CI job and keep a negative fixture.
## F-ROADMAP-FIELD-TAXONOMY-DUP-2 — the dispatch defect repeats; the guarded board holds (2026-12-10)

**Status: done (2026-12-10).** Owner: roadmap worker.

Orchestrator finding from `F-ROADMAP-FIELD-TAXONOMY-DUP`: the conductor
removed the duplicate from the queue at 01:39, yet `plan-status.json` recorded
it dispatched at 03:42:56, and the plan file rewritten at 04:48 lists it again.
This run measures that repeat and the merged property; it does not repeat the
rewrite.

- **Правка.** No rewrite and no script change: `scripts/verify_roadmap_fields.R`
  and its gate test are already on `origin/main` `80c75b3`. This section is the
  only addition from this task.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R`
  exits 0 on `80c75b3` with 41 sections, 41 uniform, each of
  Правка/Проверка/Блокер/Следствие 41, and 42/42 after this row;
  `testthat::test_file('tests/testthat/test-roadmap-fields.R')` passes. Queue:
  13 `plan-status.json` entries for the duplicate family, 12 dispatched
  (DUP and DUP-1 done, DUP-2 running as
  `ses_da25b3859ffeokCFnpfXlGovmJ` at 04:49:50, DUP-3 pending). Evidence:
  `docs/metrics/f-roadmap-field-taxonomy-dup-2-2026-12-10.md`.
- **Блокер.** None for the documentation property. The dispatch defect is
  queue tooling outside this repo; it is recorded here, not fixed here.
- **Следствие.** The guarded board still holds at 42/42; the duplicate family
  has consumed 12 dispatched sessions for one merged measurement, and DUP-3
  is still queued.

## F-ROADMAP-FIELD-TAXONOMY-DUP-1-GUARD-1 — the field guard now runs in the gate (2026-12-10)

**Status: done (2026-12-10).** Owner: roadmap worker.

Follow-up to `F-ROADMAP-FIELD-TAXONOMY-DUP-1-GUARD` (`a5ba00a`), which
measured that nothing executable called `scripts/verify_roadmap_fields.R` and
named the wiring as the blocker. This row closes it: the guard runs from the
repository gate `tests/testthat.R`, and a drifted board fails it.

- **Правка.** `tests/testthat/test-roadmap-fields.R` runs
  `scripts/verify_roadmap_fields.R` against the repo root, then reruns it on a
  temp copy of `ROADMAP.md` with the first `Блокер` renamed `Blocker` and
  asserts exit 1. The guard itself is unchanged; no dependency added.
- **Проверка.** `testthat::test_file('tests/testthat/test-roadmap-fields.R')`
  passes; the guard reports 39/39 on base `main`, 40/40 with this row, and
  38/39 with exit 1 on the drifted copy. Evidence:
  `docs/metrics/f-roadmap-field-taxonomy-dup-1-guard-1-2026-12-10.md`.
- **Блокер.** None.
- **Следствие.** Field drift now fails the repository gate; the negative
  fixture is generated from the live board, so it follows the current labels.

## F-ROADMAP-FIELD-TAXONOMY-DUP-1 — the re-dispatch is measured; the merged taxonomy holds (2026-12-10)

**Status: done (2026-12-10).** Owner: roadmap worker.

Orchestrator finding from `F-ROADMAP-FIELD-TAXONOMY-DUP`: the architect
deleted that task as a duplicate of the merged `F-ROADMAP-FIELD-TAXONOMY`
(`646a54b`, merge `74224ea`), yet the queue dispatched it and then queued this
follow-up from its review. This run measures the merged property again
instead of repeating the rewrite.

- **Правка.** No rewrite and no script change. `scripts/verify_roadmap_fields.R`
  is already merged (`8fb0feb`); this row only records the re-dispatch and its
  measurement, so one measurement keeps one artefact.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R`
  exits 0 on `origin/main` `991e885` with 38 sections, 38 uniform, each of
  Правка/Проверка/Блокер/Следствие 38; `984a2f0` gives 27 sections, 4 uniform,
  23 non-uniform; `646a54b` 28/28; `6339394` 37/37. From `646a54b` to
  `6339394` the 9 later rows add 36 board-label bullets, remove 0 and drop 0
  sections. Evidence:
  `docs/metrics/f-roadmap-field-taxonomy-dup-1-2026-12-10.md`.
- **Блокер.** None for the documentation property. The guard is manual: no
  check script or package test calls it, and the queue keeps dispatching the
  retired duplicate; both are recorded as findings, not fixed here.
- **Следствие.** The merged taxonomy still holds at 37/37 on `6339394` and
  38/38 after the DUP row merged; this row is the only addition. The
  re-dispatch cost a worker run, not a second rewrite.

## F-ROADMAP-FIELD-TAXONOMY-DUP — the queue's second field-taxonomy task is the merged one (2026-12-10)

**Status: done (2026-12-10).** Owner: roadmap worker.

Orchestrator finding from `F-ROADMAP-FIELD-TAXONOMY`: the queue lists
`F-ROADMAP-FIELD-TAXONOMY` (order 50) with the same finding and the same
claimed fix that `646a54b` delivers and that the steward merged as `74224ea`.
Redoing the rewrite would push a second artefact for one measurement.

- **Правка.** No rewrite. The original fix stays as merged; this row adds
  `scripts/verify_roadmap_fields.R`, one command that fails when any `##`
  section stops carrying exactly the four board fields in order. The duplicate
  queue entry is closed here instead of in a second taxonomy rewrite.
- **Проверка.** Re-run of the field check on three trees: `984a2f0` (pre-fix)
  27 sections, 4 uniform, 23 non-uniform — the queue's claimed finding
  reproduces exactly; `646a54b` 28/28 uniform, each label 28/28; `origin/main`
  `6339394` 37/37 uniform, each label 37/37. The 9 rows added after the fix
  contribute 36 board-label bullets and remove 0, so the taxonomy did not
  drift. Guard: `/opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R`
  exits 0 on `main` and exits 1 on a copy with `Блокер` renamed to `Blocker`.
  Evidence: `docs/metrics/f-roadmap-field-taxonomy-dup-2026-12-10.md`.
- **Блокер.** None. The merged artefact's old path
  `docs/metrics/roadmap-field-taxonomy-2026-12-10.md` is a symlink to
  `f-roadmap-field-taxonomy-2026-12-10.md` (`65647fc`), so both cited paths
  resolve to one file; the `f-` path is the real 100644 blob.
- **Следствие.** One measurement, one artefact: the 4/27 → 27/27 result lives
  only in the merged file; this row records the duplicate closure and the
  zero-drift check over the 9 later rows, and the new guard stops a future row
  from leaving the four-field set.

## F-SF-BLUP-SOY325-03 — `fitBlupModels()$h2` is the plot-basis ratio; the shipped entry-mean H2 is 0.932035 (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

Orchestrator finding from `SF-BLUP-SOY325`: `fitBlupModels()` returns
`vg / (vg + ve)`, which is a plot-basis ratio. Ranking cultivar means across
replicates needs the entry-mean H2, `vg / (vg + ve / r_bar)`, with the harmonic
mean replicate count. On the identified model (`SF-BLUP-MODEL-IDENT-01`, no
`(1|table_no)`) the shipped value 0.820504 understates `h2_entry` 0.932035 with
`r_bar` 3 by 0.112. The pre-fix aliased-model pair 0.769 / 0.909 is superseded
by that model change; it belonged to vg 618.781, not the identified vg 851.013.

- **Правка.** Added `scripts/verify_blup_h2_basis_soy325.R` (one command:
  `/opt/R-4.6.1/bin/Rscript scripts/verify_blup_h2_basis_soy325.R`). It rebuilds
  the pre-fix aliased fit (`+ (1|table_no)`) explicitly to keep the 0.769/0.909
  lane reproducible, recomputes the plot-basis ratio from `varcomp`, computes the
  entry-mean H2 from the plant replicate counts, illustrates the harmonic vs
  arithmetic `r_bar` on an unbalanced count vector, and asserts the shipped
  `fitBlupModels()` now satisfies `h2 = vg/(vg+ve)` and
  `h2_entry = vg/(vg+ve/r_bar)`. No R source and no test changed.
- **Проверка.** Shipped identified fit (spatial off, table term dropped): vg
  851.013, ve 186.170, `h2` 0.820504, `h2_entry` 0.932035, `r_bar` 3.000000
  (325 genotypes, 975 rows, 3 plants each; harmonic = arithmetic = total/n in
  this balanced screen). Pre-fix aliased lane printed by the script: vg 618.781,
  `fit$h2` 0.768719 = `vg / (vg + ve)` exactly, entry-mean 0.908852, difference
  0.1401, reliability mean 0.824 (range 0.7926–0.8249) — superseded by
  `SF-BLUP-MODEL-IDENT-01`. The unbalanced illustration `r = 3,3,3,1` gives
  `r_bar` = 2.000 and H2 0.869 (harmonic) vs 0.893 (arithmetic). Evidence:
  `docs/metrics/f-sf-blup-soy325-03-2026-12-10.md`.
- **Блокер.** None.
- **Следствие.** The plot-basis `h2` is correct as a plot-basis ratio and the UI
  label already spells out `σ²_g / (σ²_g + σ²_e)`, but it is not the quantity
  for ranking cultivar means: use `h2_entry`. `fitBlupModels()` now returns
  `h2_entry` and `r_bar` beside `h2`, so the earlier question whether callers
  must derive them from `varcomp` is closed; on this screen `h2_entry` 0.932035
  is the value to report, not the plot-basis 0.820504.

## F-SF-BLUP-CONVERGENCE-2-B — the quoted project_NO3 df range is selection-dependent (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

Orchestrator finding from `F-SF-BLUP-CONVERGENCE-2`: the quoted
`project_NO3` Satterthwaite range `169.9961 .. 171.1799` comes from
`time_values = 1:6`, which matches only `dbscan_cluster = 4` in the merged
table. All merged clusters give `170.0203 .. 171.0796`. Both keep the
`fixed_genotype_lmer` branch, so the difference is the time selection, not a
trigger regression.

- **Правка.** Tightened the existing guards in
  `scripts/verify_blup_convergence.R`: section 5 now pins the all-cluster
  range exactly (`170.0203 .. 171.0796`) instead of only `169 < df < 173`,
  and section 6 asserts that `time_values = 1:6` intersects the table's
  clusters in exactly `dbscan_cluster = 4` before pinning
  `169.9961 .. 171.1799`. No R source and no test changed.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript scripts/verify_blup_convergence.R`
  ends `ALL CHECKS PASSED`. All merged clusters (18 clusters, 4..34):
  `fixed_genotype_lmer`, 0 warnings, `dunnett_message NULL`, 34 rows,
  `df 170.0203 .. 171.0796`. `time_values = 1:6`, matched clusters `4`:
  `fixed_genotype_lmer`, 0 warnings, `dunnett_message NULL`, 34 rows,
  `df 169.9961 .. 171.1799`. On both selections `isSingular() == TRUE`,
  repeat variance `0`, residual variance `201.3043` / `220.9902`, and
  `.sf_blup_boundary_fit() == FALSE`.
- **Блокер.** None.
- **Следствие.** The two quoted ranges are now guarded as two selections of
  the same table, so the orchestrator's figure cannot be mistaken for a
  trigger change. Evidence:
  `docs/metrics/f-sf-blup-convergence-2-b-2026-12-10.md`.

## F-SF-BLUP-CONVERGENCE-2-A — the singular-RE guard is a permanent test, not only a probe (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

`F-SF-BLUP-CONVERGENCE-2` measured the narrowing of
`.sf_blup_boundary_fit()` with `scripts/verify_blup_convergence.R` and left the
R source and the tests untouched. That probe needs the real `project_NO3`
table, so the "zero random-effect variance alone must not fire" half of the
trigger had no fast regression guard.

- **Правка.** Added two `test_that()` blocks to
  `tests/testthat/test-blup-ranking.R` (no R source changed). They build a
  deterministic 72-row frame of four identical replicate blocks: the
  `(1|.rep)` variance is unidentified, so `lmerTest` pins it at 0 while the
  residual variance stays at `0.6482`. Assertions: `isSingular() == TRUE`,
  RE variance `0`, residual/total `> 0.99`,
  `.sf_blup_boundary_fit() == FALSE`, and `.sf_blup_dunnett()` keeps
  `fixed_genotype_lmer` with `dunnett_note NULL`, 5 contrast rows and finite
  Satterthwaite `df = 66`. The second block pins the fire conditions: a
  synthetic residual variance of `2.2843e-13` of total (RE variance `1.8948`)
  gives `TRUE`, a tampered `optinfo$conv$opt = 1L` gives `TRUE`, and an `lm`
  fit gives `FALSE`.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript -e
  'testthat::test_file("tests/testthat/test-blup-ranking.R")'`:
  `FAIL 0 | WARN 0 | SKIP 0 | PASS 29` before → `PASS 42` after (13 new
  assertions). `/opt/R-4.6.1/bin/Rscript scripts/verify_blup_convergence.R`
  still ends `ALL CHECKS PASSED`: `project_NO3` keeps
  `fixed_genotype_lmer`, 0 warnings, `dunnett_message NULL`, 34 rows,
  `df 169.9961 .. 171.1799` (`time_values = 1:6`) / `170.0203 .. 171.0796`
  (all clusters), repeat variance 0, min Hessian eigenvalue `+3.0745` /
  `+3.3752`, `.sf_blup_boundary_fit() FALSE`; the draft `isSingular()` trigger
  is still `TRUE` (it would give `lm df = 173`). Mini fixture still
  `fixed_genotype_lm`, `df = 8`, `SE = 0.2357023`.
- **Блокер.** None.
- **Следствие.** The narrow trigger is now guarded by a test that runs in the
  normal targeted file, so a future edit back to `isSingular()` fails fast
  instead of only on a machine holding the `project_NO3` RDS. Evidence:
  `docs/metrics/f-sf-blup-convergence-2-a-2026-12-10.md`.

## F-SF-BLUP-CONVERGENCE-2 — the boundary trigger ignores a harmless singular RE (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

Orchestrator finding from `SF-BLUP-CONVERGENCE`: `project_NO3` has `(1|repeat)`
variance exactly 0 (`isSingular() == TRUE`), yet `lmerTest`'s
variance-parameter Hessian is positive, so Satterthwaite df is finite and no
convergence warning is emitted. An earlier draft keyed the fallback on
`isSingular()` and wrongly moved that probe from the lmer branch
(df 169.9961–171.1799) to `lm` (df 173). This row verifies that the shipped
trigger fires only on a zero-boundary residual variance (or `opt != 0`) and
leaves the real-data lmer path alone.

- **Правка.** Extended `scripts/verify_blup_convergence.R` (no R source and no
  test changed): it now prints the `lmerTest` variance-parameter Hessian
  eigenvalues, the hypothetical `isSingular()` trigger, and the
  `time_values = 1:6` selection that reproduces the quoted df range.
- **Проверка.** One command:
  `/opt/R-4.6.1/bin/Rscript scripts/verify_blup_convergence.R` → 
  `ALL CHECKS PASSED`. On the exact `project_NO3` fit (clusters 1–6,
  `time_values = 1:6` selects `dbscan_cluster` 4 only): `isSingular TRUE`,
  repeat variance 0, residual variance 220.9902 of total (`ratio 8.932e-01`),
  `.sf_blup_boundary_fit() FALSE`, Hessian eigenvalues
  `7.1394e+01 5.4680e+01 3.0745e+00` (all positive), shipped path
  `fixed_genotype_lmer`, 0 warnings, `dunnett_message NULL`, 34 rows,
  `df 169.9961 .. 171.1799`. All merged clusters: `fixed_genotype_lmer`,
  0 warnings, message `NULL`, 34 rows, `df 170.0203 .. 171.0796`, residual
  201.3043, Hessian eigenvalues `1.9643e+02 6.5436e+01 3.3752e+00`. The
  hypothetical `isSingular()` draft trigger is `TRUE` and the fixed-effects
  `lm` gives `df = 173`, so the narrowing is what preserves the lmer branch.
  Mini fixture still returns `fixed_genotype_lm`, 0 warnings, `df = 8`.
  Targeted file: `FAIL 0 | WARN 0 | SKIP 0 | PASS 29`. Evidence:
  `docs/metrics/f-sf-blup-convergence-2-2026-12-10.md`.
- **Блокер.** None.
- **Следствие.** A zero random-effect variance alone is not a failure: it is
  harmless while the residual variance is away from zero and the Hessian is
  positive. The real 326-cultivar screen keeps the Satterthwaite lmer branch;
  the `lm` fallback stays reserved for residual-variance collapse and optimizer
  failure. Evidence figures in `SF-BLUP-CONVERGENCE` were selection-dependent
  (`time_values = 1:6` vs all merged clusters), not a trigger regression.

## SF-BLUP-CONVERGENCE — the checks path no longer fits a non-converged lmer (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

`test-blup-ranking.R:92` (`checks non-NULL yields Dunnett contrast data.frame`)
emitted three `Model failed to converge with 1 negative eigenvalue: -1.4e-05`
warnings from the `lme4::lmer` Dunnett fit inside `.sf_blup_dunnett()`. The
test passed because the warnings were unasserted: the mini fixture's residual
variance is `5.998858e-15`, `lmerTest`'s Satterthwaite df collapsed to 0, and
`meta$dunnett_message` was `NULL`, so the contrast looked trustworthy.

- **Правка.** Added `.sf_blup_boundary_fit()` and a fixed-effects fallback in
  `shiny/common/blup_ranking.R`: when the Dunnett fit's residual variance is
  `<= 1e-6` of the total (or `optinfo$conv$opt != 0`), refit the same fixed
  part as `lm` with the RE terms dropped, and record it in
  `meta$dunnett_model` (`fixed_genotype_lmer` / `fixed_genotype_lm`) and
  `meta$dunnett_message`. The BLUP ranking fit is untouched. The checks test
  now asserts `expect_no_warning()`, the `fixed_genotype_lm` fallback and the
  populated message instead of `expect_null(dunnett_message)`.
- **Проверка.** `test_file("tests/testthat/test-blup-ranking.R")`:
  `FAIL 0 | WARN 3 | SKIP 0 | PASS 27` before →
  `FAIL 0 | WARN 0 | SKIP 0 | PASS 29` after. `Rscript tests/testthat.R`:
  `FAIL 0 | WARN 4 | SKIP 1 | PASS 443` (3 `Model failed to converge` lines,
  EXIT=0) before → `FAIL 0 | WARN 1 | SKIP 1 | PASS 445` (0 such lines, EXIT=0)
  after; the remaining warning is the pre-existing X11 one in
  `test-sf-qc-report.R`. Mini fixture now returns `fixed_genotype_lm`,
  `df = 8`, `SE = 0.2357`, `p < .0001` and a populated message; the BLUP table
  is bit-identical (`max(abs(blup − expected RDS)) = 0`). `project_NO3` keeps
  the lmer branch (`df 169.9961–171.1799`, 0 warnings, message `NULL`) despite
  its zero `(1|repeat)` variance, so the fallback does not fire on real data.
  Evidence: `docs/metrics/sf-blup-convergence-2026-12-10.md`.
- **Блокер.** None.
- **Следствие.** The 326-cultivar screen keeps Satterthwaite inference on the
  LMM branch; if a screen ever hits a zero-boundary residual variance or an
  optimizer failure, the Dunnett table now carries an explicit message instead
  of a `df = 0` frame. On the degenerate mini fixture the fallback drops the
  repeat block, so two Dunnett estimates move by 0.167; the ranking table does
  not move.

## F-SF-BLUP-CONVERGENCE-1 — the convergence fix reproduces; the quoted boundary variance is the no-table variant (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

Orchestrator finding from `SF-BLUP-CONVERGENCE`: the checks path returned
Satterthwaite `df = 0` from a non-converged Dunnett lmer, and `fitBlupModels()`
now falls back to `lm` and reports it in `meta$dunnett_message`. This row
re-measures every behavioural claim on the branch and makes the probe a
committed command.

- **Правка.** Added `scripts/verify_blup_convergence.R` (one command:
  `/opt/R-4.6.1/bin/Rscript scripts/verify_blup_convergence.R`). It rebuilds
  the mini-fixture Dunnett lmer, reproduces the pre-fix `lmerTest` warning and
  `df ≈ 0` frame, runs the shipped `fitBlupModels(checks = "cvA")`, compares the
  BLUP table with the committed RDS, and probes `project_NO3` for the
  too-broad-trigger guard. No R source and no test changed.
- **Проверка.** Mini fixture: the boundary Dunnett fit
  `.y ~ .g + (1|.rep) + (1|.tab)` has residual variance `6.532584e-15` of total
  `1.562643e-02` (ratio `4.18e-13`), optimizer code 0, and
  `.sf_blup_boundary_fit()` is `TRUE`. The quoted `5.998858e-15` is the
  `.y ~ .g + (1|.rep)` variant (without the table RE), which is not the shipped
  formula. On that lmer the old path still yields three `Model failed to
  converge ... -1.4e-05` warnings and `df = 0.001986` (prints 0),
  `p = 0.9591`; the shipped path yields 0 warnings, `fixed_genotype_lm`,
  `df = 8`, `SE = 0.2357023`, `p` in `2.85e-05 .. 1.47e-08` and a populated
  message; `max(abs(BLUP − expected RDS)) = 0` with identical levels/ranks.
  `project_NO3` keeps `fixed_genotype_lmer`, 0 warnings, message `NULL`,
  singular `TRUE`, converged `TRUE`, 34 contrast rows,
  `df 170.0203 .. 171.0796`; repeat variance is 0 but residual variance is
  `201.30`, so `.sf_blup_boundary_fit()` is `FALSE`. The parent row's
  `169.9961 .. 171.1799` did not come from a committed probe and is
  selection-dependent (all merged clusters here). Targeted file:
  `FAIL 0 | WARN 0 | SKIP 0 | PASS 29`. Evidence:
  `docs/metrics/f-sf-blup-convergence-1-2026-12-10.md`.
- **Блокер.** None.
- **Следствие.** The fix's behaviour is confirmed: no `df = 0` frame, a
  populated message, untouched BLUPs, and no false fallback on a singular but
  non-boundary real fit. Two evidence figures in `SF-BLUP-CONVERGENCE` are
  imprecise (the boundary variance belongs to the no-table model; the
  `project_NO3` df range had no committed command). The new script is the
  reproducible source of truth.

## F-SF-BLUP-SOY325-02 — the 6/20 top-cultivar change is the confounded table term, not BLUP shrinkage (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

Orchestrator finding from `SF-BLUP-SOY325`: overall rho 0.888 hides a 14/20
top-20 overlap, rho 0.716 on the BLUP top-20 and 0.439 on the 26-cultivar union,
attributed to BLUP shrinking extreme BLUEs toward the mean at the selection
edge. This row reproduces every number and measures where the change comes
from.

- **Правка.** Added `scripts/verify_blup_edge_shrinkage_soy325.R` (one command:
  `/opt/R-4.6.1/bin/Rscript scripts/verify_blup_edge_shrinkage_soy325.R`). It
  reproduces the `SF-BLUP-SOY325` rank numbers through `fitBlupModels()` and a
  genotype-fixed BLUE, then compares the shipped
  `mean ~ (1|cultivar) + (1|repeat) + (1|table_no)` model with the same model
  without `(1|table_no)` and with the nested
  `(1|table_no) + (1|table_no:cultivar)` parameterisation. No R source and no
  test changed.
- **Проверка.** All source numbers reproduce: rho 0.888 (325), 0.716 (BLUP
  top-20), 0.439 (26-cultivar union), overlap 14/20, `var(BLUP)/var(BLUE)` =
  0.560. The design is 325 cultivars × 3 plants × 1 table each on 41 tables
  (15–24 cultivars per table): genotype is nested in table, and the fixed
  design `~ cultivar + table` is rank deficient by 40 = tables − 1. The two
  variance components are not separable: shipped vg 618.781 + vt 240.454 =
  859.236 versus vg 851.013 when the table term is dropped (0.97% apart); the
  nested parameterisation returns the identical split (618.782 / 240.454), and
  the table ranef is the table mean deviation (r = 0.9993). Without the table
  term BLUP and BLUE ranks are identical (rho 1.0000, 20/20, var ratio 0.869).
  Within all 41 tables the BLUP/BLUE rho is exactly 1.0000;
  `cor(BLUP − BLUE, table ranef)` = −0.9866. The six cultivars that leave the
  top-20 sit on tables with ranef +15.5 … +40.2; the six entrants sit on tables
  with ranef −2.0 … +2.4. Evidence:
  `docs/metrics/f-sf-blup-soy325-02-2026-12-10.md`.
- **Блокер.** None.
- **Следствие.** The 14/20 overlap and the 0.716/0.439 rho are real as numbers
  but are not edge shrinkage: with 3 plants per cultivar the reliability is
  nearly constant (0.793–0.825), so shrinkage is uniform and would preserve
  ranks (measured: rho 1.0000 without the table term). The change is the
  non-identifiable `(1|table_no)` term: it removes each table's mean from its
  cultivars, and because no cultivar appears on two tables that "batch effect"
  is the mean of the cultivars themselves. `SF-BLUP-MODEL-IDENT-01` settled the
  nested-design question: the shipped model omits `(1|table_no)` when every
  genotype occurs on one table (`d120147`), so the ranking table no longer
  penalises cultivars by table. On that identified no-table model vg is 851.013,
  `h2` 0.820504, `h2_entry` 0.932035 with `r_bar` 3, rho 1.0000 and 20/20
  top-20 overlap.

## F-SF-BLUP-SOY325-01 — the soy-325 table has 325 named cultivars; the 326th value is `NA` (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

Orchestrator finding from `SF-BLUP-SOY325`. The merged table has 326 distinct
`cultivar` values only because 27 empty-well rows (9 plants, `91:6:1`–`91:8:3`)
carry `NA` cultivar/`repeat`/`table_no` and height 0. A genotype table that keeps
all named cultivars must have 325 rows, not 326.

- **Правка.** Added `scripts/verify_soy325_cultivar_count.R` (one command:
  `/opt/R-4.6.1/bin/Rscript scripts/verify_soy325_cultivar_count.R`). It loads
  `data/digital-gwas-2025-07-14/project_2025-07-14_b51-91_soy/project_2025-07-14_b51-91_soy_merged_table.rds`,
  counts the empty wells, collapses plant × time with
  `collapsePlantsBySelectedTimes()` and fits
  `mean ~ (1|cultivar) + (1|repeat) + (1|table_no)` via `fitBlupModels()` with
  `apply_spatial = FALSE`, `top_k = 0`. No R source and no test changed.
- **Проверка.** 2976 merged rows, 27 with `NA` cultivar = the 27 empty wells
  (9 plants × 3 time points, height 0); 984 plant rows, 9 with `NA` cultivar and
  mean 0; 326 distinct `cultivar` values incl `NA`, 325 named, 0 blank names;
  975 complete-case rows; `nrow(genotype_table)` = 325 = named cultivars and the
  table has no `NA` level. Evidence:
  `docs/metrics/f-sf-blup-soy325-01-2026-12-10.md`.
- **Блокер.** None.
- **Следствие.** The four count statements in `SF-BLUP-SOY325` are reproduced
  from the raw merged table; 325 is the correct genotype count for this screen
  and the 326th value is the empty-well `NA`, not a cultivar.

## SF-BLUP-SOY325 — BLUP ranking validated on the real 325-cultivar soybean screen (2026-12-10)

**Status: done (2026-12-10).** Owner: stats worker.

`fitBlupModels()` was covered on the mini fixture only; this row validates it on
the real merged soybean screen and replaces the optional probe as the evidence.

- **Правка.** Added `scripts/validate_blup_soy325.R` (one command:
  `/opt/R-4.6.1/bin/Rscript scripts/validate_blup_soy325.R`). It loads
  `data/digital-gwas-2025-07-14/project_2025-07-14_b51-91_soy/project_2025-07-14_b51-91_soy_merged_table.rds`,
  collapses plant × time with `collapsePlantsBySelectedTimes()`
  (mean/auc/peak), fits the pre-fix
  `mean ~ (1|cultivar) + (1|repeat) + (1|table_no)` model explicitly
  (`apply_spatial = FALSE`, X:Y ignored), and writes
  `docs/metrics/sf-blup-soy325-2026-12-10.md`.
- **Проверка.** 2976 merged rows → 984 plant rows; 325 named cultivars
  (`cultivar` has 326 distinct values counting `NA`; the 9 `91:6:1`–`91:8:3`
  wells are empty and drop); 975 model rows; `nrow(genotype_table)` = 325 =
  named cultivars. The script rebuilds the pre-fix aliased fit
  `mean ~ (1|cultivar) + (1|repeat) + (1|table_no)` explicitly, so it reports
  entry-mean H² 0.909 (plot-basis `fit$h2` 0.769), reliability mean 0.824,
  `var(BLUP)/var(BLUE)` 0.560, Spearman ρ vs BLUE 0.888 all 325, 0.716 on the
  BLUP top-20, 0.439 on the 26-cultivar union and top-20 overlap 14/20 —
  superseded by `SF-BLUP-MODEL-IDENT-01`, which shows that term is the aliased
  table share. On the shipped no-table model vg is 851.013, `h2` 0.820504,
  `h2_entry` 0.932035 with `r_bar` 3, rho 1.0000 and 20/20 top-20 overlap,
  `var(BLUP)/var(BLUE)` 0.8687. Runtime 2.20 s. `Rscript tests/testthat.R`
  exits 0 (`FAIL 0 | WARN 4 | SKIP 1 | PASS 443`). Evidence:
  `docs/metrics/sf-blup-soy325-2026-12-10.md`.
- **Блокер.** None. No marker/pedigree matrix in the merged table, so this is
  design-BLUP, not marker-based GBLUP; `reduceTraitsPCA()` is out of scope for
  this row.
- **Следствие.** The real screen reproduces the SOTA single-environment workflow
  (entry-mean H², reliability/shrinkage, Spearman BLUP-vs-BLUE rank stability;
  Escamilla et al. 2025, Bernardo 2020, Holland & Piepho 2024) and replaces the
  mini-fixture-only evidence for `fitBlupModels()`. The 0.909/0.560/0.888 lane
  belongs to the aliased pre-fix model; the shipped identified model
  (`SF-BLUP-MODEL-IDENT-01`) reports `h2_entry` 0.932035, rho 1.0000 and 20/20.

## ROADMAP-FIELD-TAXONOMY — every roadmap section uses the board's four fields (2026-12-10)

**Status: done (2026-12-10).** Owner: roadmap worker.

The board parses one field set per roadmap row: правка, проверка, блокер and
следствие. `SF-BLUP-DR-ROW` used those labels, but the older rows carried
English or one-off labels (`Change`, `Test`, `Evidence`, `Result`, `Code`,
`Estimator`, …) and only 5/27 had an explicit blocker, so a uniform parser
could not read the file.

- **Правка.** Every `##` section now has exactly one `**Правка.**`,
  `**Проверка.**`, `**Блокер.**` and `**Следствие.**` top-level bullet, in that
  order. Former sub-labels stay as nested bullets or continuation lines inside
  the matching board field; no prose, code, hash or acceptance text was
  dropped.
- **Проверка.** The section-field check on the old and new file: uniform
  sections 4/27 → 27/27, non-uniform 23 → 0, each of the four labels 27/27; the
  old file's 22 `Evidence`, 14 `Change`, 13 `Result` and 11 `Test` top-level
  labels are gone. Evidence:
  `docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md`.
- **Блокер.** None.
- **Следствие.** The board can parse every row with one field set; new rows
  inherit the same four labels from this section and the two most recent
  examples.

## F-ENV-EMMEANS-MISSING-02 — lmerTest pinned so Satterthwaite df is computed (2026-12-10)

**Status: done (2026-12-10).** Owner: environment worker.

`shiny/common/blup_ranking.R` asks `emmeans(..., lmer.df = "satterthwaite")`
on the BLUP and Dunnett paths. With `lmerTest` absent, `emmeans` printed
`Cannot use mode = "satterthwaite" because *lmerTest* package is not installed`
and returned asymptotic `df = Inf`, so the requested small-sample inference
silently degraded.

- **Правка.** `lmerTest` 3.2-1 installed into `/opt/R-4.6.1/lib/R/library`
  from CRAN and recorded in `renv.lock` (`Source: Repository`,
  `Repository: CRAN`; `emmeans` 1.11.2-8 lists `lmerTest (>= 2.0.32)` in its
  `Suggests`). No R source and no test changed in this row.
- **Проверка.** `test_file("tests/testthat/test-blup-ranking.R")` →
  `FAIL 0 | WARN 3 | SKIP 0 | PASS 27`; the fallback message is gone and the
  frame reports `Degrees-of-freedom method: satterthwaite`. On
  `data/project_NO3` (`height_mm`, clusters 1–6, 34 Dunnett rows) `df` is
  170.00–171.18 with 0 warnings; on the degenerate 4-cultivar
  `plant_curve_mini` fixture `df` collapses to 0 with 3 lmerTest
  negative-eigenvalue warnings (its residual variance is ~6.6e-08).
- **Блокер.** None. `requireNamespace("lmerTest")` is TRUE.
- **Следствие.** The requested Satterthwaite df is honoured on real data. The
  contrast frame's ratio column is `t.ratio` instead of `z.ratio` on the lmer
  branch; no app code reads either name. The singular mini fixture now warns
  and reports `df ≈ 0`; that is lmerTest's convergence check on a degenerate
  fit, not a change in the pipeline's code path.

Acceptance: measured artefact
`docs/metrics/f-env-emmeans-missing-02-2026-12-10.md` records the before/after
probe, the `renv.lock` pin, the project_NO3 and mini-fixture df measurements
and the targeted test counts.

## ENV-EMMEANS-MISSING-01 — verification row for the emmeans/Dunnett gap (2026-12-10)

**Status: done (2026-12-10).** Owner: environment worker.

Verification row for `ENV-EMMEANS-MISSING` (merged to `main` as `5b59a35`).
Re-measured on a checkout cut from that merge, so the finding is confirmed
from the merged state, not only from the branch that fixed it.

- **Правка.** None. `emmeans` 1.11.2-8 with `estimability` 1.5.1,
  `mvtnorm` 1.3-3 and `numDeriv` 2016.8-1.1 are present in
  `/opt/R-4.6.1/lib/R/library` and match `renv.lock` (`Source: Repository`);
  no R source, test or lockfile change in this row.
- **Проверка.** `test_file("tests/testthat/test-blup-ranking.R")` →
  `FAIL 0 | WARN 0 | SKIP 0 | PASS 27`; the `checks` test contributes 5 passing
  assertions. The `checks = "cvA"` probe returns `success = TRUE`,
  `meta$dunnett_message` NULL and a 3-row `summary_emm` frame
  (`contrast, estimate, SE, df, z.ratio, p.value`, `cvB - cvA` … `cvD - cvA`,
  all `p.value < .0001`, FDR over 3 tests).
- **Блокер.** None. `requireNamespace("emmeans")` is TRUE.
- **Следствие.** The `checks` branch keeps executed coverage on `main`.
  `lmerTest` is still absent, so the requested `satterthwaite` df silently
  falls back to asymptotic `df = Inf`; the contrast still runs.

Acceptance: measured artefact `docs/metrics/f-env-emmeans-missing-01-2026-12-10.md`
reports the probe, the pinned versions and the targeted test counts; the
`checks` test reports 5 pass and the file `0 skip`.

## ENV-EMMEANS-MISSING — Dunnett-vs-checks assertions actually run (2026-12-10)

**Status: done (2026-12-10).** Owner: environment worker.

`fitBlupModels(checks = ...)` builds its Dunnett contrast through
`emmeans::emmeans()` / `emmeans::contrast(method = "dunnett")` in
`shiny/common/blup_ranking.R`. `emmeans` was absent from
`/opt/R-4.6.1/lib/R/library`, so `test-blup-ranking.R:90` skipped on
`skip_if_not_installed("emmeans")` and the checks branch stayed unverified
while the suite still reported green.

- **Правка.** `emmeans` 1.11.2-8 and its imports `estimability` 1.5.1,
  `mvtnorm` 1.3-3 and `numDeriv` 2016.8-1.1 are installed into the pinned
  interpreter `/opt/R-4.6.1`. Those are exactly the versions `renv.lock`
  already records (`Source: Repository`), so the lockfile needed no edit and a
  fresh `renv::restore()` installs the same set. No R source changed.
- **Проверка.** `test_file("tests/testthat/test-blup-ranking.R")` gives
  `27 pass, 0 fail, 0 skip, 3 warn`; the checks test contributes 5 passing
  assertions instead of a skip. The three warnings are the lme4 `Model failed
  to converge with 1 negative eigenvalue: -1.4e-05` messages raised from the
  Dunnett contrast at `test-blup-ranking.R:92`; the contrast still returns a
  valid frame. The probe in
  `docs/metrics/env-emmeans-missing-2026-12-10.md` fits `checks = "cvA"` and
  returns `success = TRUE`, `meta$dunnett_message` NULL and a 3-row
  `summary_emm` data frame with `contrast, estimate, SE, df, z.ratio, p.value`
  (`cvB - cvA` … `cvD - cvA`, all `p.value < .0001`, FDR over 3 tests).
- **Блокер.** None. `requireNamespace("emmeans")` is TRUE and the Dunnett
  assertion executes.
- **Следствие.** The `checks` branch of `fitBlupModels()` now has executed
  coverage. `lmerTest` 3.2-1 is installed in `/opt/R-4.6.1` and pinned in
  `renv.lock`, so `emmeans` computes the requested `satterthwaite` df instead
  of reporting asymptotic `df = Inf`. The `SF-BLUP-DR-ROW` row is re-quoted
  against the current tree, so this section leaves no stale caveat behind.

Acceptance: the checks path runs and asserts a non-empty Dunnett frame with a
p-value column and no `dunnett_message`; `test-blup-ranking.R` reports
`0 skip`.

## ENV-PSYCH-MISSING-03 — suite entrypoint exits non-zero on a red suite (2026-12-10)

**Status: done (2026-12-10).** Owner: environment worker.

`tests/testthat.R` called `test_dir(..., stop_on_failure = FALSE)` and never
inspected the result, so a red suite printed its failures and still exited 0.
The `ENV-PSYCH-MISSING` run recorded `[ FAIL 7 | WARN 1 | SKIP 2 | PASS 431 ]`
yet returned status 0, so an exit-code-only CI gate accepted it.

- **Правка.** `tests/testthat.R` keeps `stop_on_failure = FALSE` so every file
  still runs, then reads `as.data.frame(results)` and calls
  `quit(status = 1)` when any `failed` count is positive or any `error` is
  `TRUE`. Warnings and skips do not fail the process.
- **Проверка.** `docs/metrics/f-env-psych-missing-03-2026-12-10.md` runs the
  real entrypoint against controlled test directories: failing and erroring
  suites go from exit 0 to exit 1, while warning-only, skip-only and green
  suites stay at exit 0.
- **Блокер.** None.
- **Следствие.** The gate now signals a red suite with a non-zero status, so
  the `ENV-PSYCH-MISSING` replay would exit 1 with `FAIL 7` instead of 0.
  - **Not changed.** No test expectation, no package version, no `renv.lock`
    entry; the suite's own pass/fail decision is untouched.

Acceptance: a test directory with one failed or one errored test makes
`Rscript tests/testthat.R` exit 1 while still printing the full `[ FAIL n ]`
summary; a green, warning-only or skip-only directory still exits 0.

## ENV-PSYCH-MISSING — psych available to the S2 repeatability suite (2026-12-10)

**Status: done (2026-12-10).** Owner: environment worker.

`SF-BLUP-DR-ROW` left 7 failures in `test-sf-repeatability.R`: `psych` was
not installed in `/opt/R-4.6.1`, so `psych::ICC()` was unavailable and
`sf_repeatability()` returned `NA` ICC and bounds. `S-ICC-UNBALANCED` and
`SF-S2-REPEATABILITY` quote results that depend on that package.

- **Правка.** `psych` 2.6.9 is installed in the pinned interpreter
  (`/opt/R-4.6.1/lib/R/library/psych`) and recorded in `renv.lock` as
  `Repository`/CRAN (`commit 74d0aad`, merged to `main` as `0d7ca6e`), so a
  fresh `renv::restore()` installs the same version. No R source changed.
- **Проверка.** `/opt/R-4.6.1/bin/Rscript -e
  'requireNamespace("psych", quietly=TRUE)'` → `TRUE`;
  `test_file("tests/testthat/test-sf-repeatability.R")` → `[ FAIL 0 | WARN 0
  | SKIP 0 | PASS 30 ]`; full `Rscript tests/testthat.R` exits 0 with
  `[ FAIL 0 | WARN 4 | SKIP 1 | PASS 443 ]`. The one skip is the optional
  `tmp/probe_blup_soy325.rds` probe; the warnings are 3× `Model failed to
  converge with 1 negative eigenvalue: -1.4e-05` at `test-blup-ranking.R:92`
  and 1× `unable to open connection to X11 display` at `test-sf-qc-report.R:7`.
- **Блокер.** None. The previous finding is closed; no command now returns
  `FALSE` for the `psych` probe.
- **Следствие.** The S2 suite is green and reproducible from the lockfile, so
  `S-ICC-UNBALANCED` / `SF-S2-REPEATABILITY` acceptance records no longer ride
  on an environment gap. Evidence: `docs/metrics/f-env-psych-missing-01-2026-12-10.md`
  (detailed measurements: `docs/metrics/env-psych-missing-2026-12-10.md`).

Acceptance: `requireNamespace("psych", quietly=TRUE)` is `TRUE` and reports
2.6.9; `renv.lock` carries `psych` 2.6.9; `test-sf-repeatability.R` passes
30/30; the full suite final line is `[ FAIL 0 | WARN 4 | SKIP 1 | PASS 443 ]`.

## SF-BLUP-DR-ROW — BLUP ranking and trait reduction on the board (2026-12-09)

**Status: done (2026-12-09).** Owner: worker SF-BLUP-DR-ROW.

`shiny/common/blup_ranking.R` and `shiny/common/trait_reduction.R` were
implemented and covered by tests, but `ROADMAP.md` had no row for them; the
only nearby row was `S-ICC-UNBALANCED`. Backfill one section so the board sees
both files, their tests and the gate result. No code change.

- **Правка.** Record the shipped callables. `fitBlupModels(data, trait,
  genotype_var = "cultivar", treatment_var = "treatment",
  repeat_var = "repeat", table_var = "table_no", apply_spatial = TRUE,
  checks = NULL, top_k = 20)` in `shiny/common/blup_ranking.R` fits
  `lme4::lmer` with `(1|genotype)`, treatment FE when there are at least two
  levels, `(1|repeat)` and `(1|table_no)`; it blocks multi-time uncollapsed
  plant × time panels, optionally residualizes spatial trends first, returns
  `genotype_table`, `treatment_table`, `varcomp`, `formula`, `meta`, `h2`
  (plus `success`/`reason` on failure) and ranks genotypes by BLUP, with
  optional Dunnett-vs-checks contrasts. `reduceTraitsPCA(plant_df,
  trait_cols = NULL, n_comp = NULL, scale = TRUE)` in
  `shiny/common/trait_reduction.R` runs a plant × trait `stats::prcomp`,
  strips design IDs and prior PCs, drops zero-variance traits after the
  complete-case filter and binds `PC1..PCn` onto the same plant rows; a plant
  fingerprint rejects a stale PC frame after Growth Summaries refresh.
  Consumers: `shiny/app/module_blup_ranking.R`,
  `shiny/app/module_trait_reduction.R`.
- **Проверка.** `tests/testthat/test-blup-ranking.R` (27 pass, 0 skip),
  `tests/testthat/test-trait-reduction.R` (20 pass) and
  `tests/testthat/test-interface-blup-dr.R` (58 pass, one skip: optional
  `tmp/probe_blup_soy325.rds` absent) — 105 pass, 0 fail from
  `testthat::test_file()`; the interface file freezes both public signatures
  and the return shapes against
  `tests/testthat/fixtures/interface_contract.expected.rds`. Full
  `Rscript tests/testthat.R` exits 0 and prints
  `[ FAIL 0 | WARN 4 | SKIP 1 | PASS 443 ]`; the one skip is the absent
  optional probe, and the four warnings are 3× `Model failed to converge with
  1 negative eigenvalue: -1.4e-05` at `test-blup-ranking.R:92` plus 1×
  `unable to open connection to X11 display` at `test-sf-qc-report.R:7`.
- **Блокер.** None. `lme4`, `emmeans` 1.11.2-8, `lmerTest` 3.2-1 and `psych`
  2.6.9 are installed in `/opt/R-4.6.1` and pinned in `renv.lock`, so the BLUP
  path, the Dunnett assertion and the repeatability suite all execute.
- **Следствие.** The board now has one row joining the two shipped helpers,
  their consumer modules and their tests, so a later worker does not
  re-discover them. No API, dependency or behaviour change.
  Evidence: `docs/metrics/sf-blup-dr-roadmap-2026-12-09.md`.

Acceptance: on this row's base tree `91b5bd5`, `grep -c '^## ' ROADMAP.md` = 28;
the count is tree-relative, not an invariant — `origin/main` `859509f` carries
47. This section carries all four field labels; the full-suite run exits 0 and
its final line is quoted here and in the evidence file.

## ENV-PSYCH-MISSING-02 — lockfile declares the pinned interpreter's R series (2026-12-10)

**Status: done (2026-12-10).** Owner: environment worker.

`ENV-PSYCH-MISSING` closed the `psych` gap, but left `renv.lock` declaring
`R$Version = "4.5.1"` while every metric and test ran on `R version 4.6.1
(2026-06-24)` from `/opt/R-4.6.1`. renv's own version gate compared the two and
reported a mismatch, so a fresh `renv::restore()` on the pinned interpreter was
not certified to reproduce the measured environment.

- **Правка.** `renv.lock` `R.Version` is raised from `4.5.1` to `4.6.1` by
  renv's lockfile writer (`renv:::renv_lockfile_write`), so the field keeps
  renv's own encoding of `R.version` major.minor. The 187 package records are
  unchanged byte for byte; the diff is one line.
- **Проверка.** `docs/metrics/f-env-psych-missing-02-2026-12-10.md` records the
  before/after gate (`FALSE` → `TRUE`), the `renv_load_r()` messages and the
  package-set equality check against `main`.
- **Блокер.** None.
- **Следствие.** `renv_status_check_version()` returns `TRUE` (was `FALSE`) and
  `renv_load_r()` no longer prints `lockfile was generated with R 4.5.1`. A
  scratch restore with `packages = character(0)` completes, but that path does
  not run the gate itself, so the gate functions are the evidence.
  - **Not changed.** No `.Rprofile`; tests keep running against the pinned
    interpreter's system library, as before. Rationale and risk in the
    artefact.

Acceptance: `jsonlite::fromJSON("renv.lock")$R$Version` equals the interpreter's
major.minor (`4.6.1`); `renv:::renv_status_check_version()` is `TRUE`;
`renv:::renv_load_r()` emits no mismatch line; the 187 package records are
identical to `main`.

## SF-I2-MARKER-CHECKS — marker bundle vs the panel tiers, checks and power it cites (2026-12-09)

**Status: done (2026-12-09).** Owner: roadmap worker.

The marker bundle records the validation panel's `sha256` and repeats its four
design tiers, 15 validation checks and five power values, but the verifier only
compared `assay_id`, `panel_locus`, `index_snp` and the five sequences. A bundle
that upgraded a rejected design or a failing check to a passing one, with every
stage hash re-recorded, verified cleanly. The bundle's `locus.trait`, `chr` and
`bp` were also never read although the cited GWAS row carries them.

- **Правка.** `R/sf_run.R` extends `gwas_locus` with `trait`, `chr`, `bp` and
  `marker_locus_identity` to five fields; the marker block adds one
  `marker_panel_check` row per copied panel field (4 tiers + 15 checks + 5
  power = 24), with the same 1e-9 relative tolerance as the GWAS identity
  rows. `norm()`/`same_value()` now live at function scope for all blocks.
- **Проверка.** `tests/testthat/test-sf-run.R` fixture panel gains the copied columns;
  `.sf_run_chain()` writes the bundle's locus position, tiers, checks and power
  and accepts one-field overrides. The matched test pins 5 identity and 24
  panel-check rows; a new test pins 8 single-field forgeries.
  Evidence: `docs/metrics/roadmap-2026-12-09-marker-checks.md`; `signal.json`.
- **Блокер.** None.
- **Следствие.** single-field bundle forgeries detected 0/8 → 8/8; the real
  `sf-i2-2026-12-08` chain verifies 114/114 checks (was 87), all 27 new rows
  `ok`; full suite 443 pass.

Acceptance: a bundle whose cited tier, check, power or locus position
disagrees with the panel/GWAS row fails with the field and both values named;
the matched real chain still verifies; full `Rscript tests/testthat.R` green.

## SF-I2-SOURCE-IDENTITY — GWAS row vs the locus/annotation rows it cites (2026-12-09)

**Status: done (2026-12-09).** Owner: roadmap worker.

The run-scoped `gwas-locus.tsv` copies 15 columns from GWASILIY
`gwas-loci.tsv`, four facts from `locus-annotation-v2.tsv`, and records
`source_sha256` / `annotation_sha256`, but the verifier never re-read those
rows. A copied `genes`, `effect` or annotation value edited with every stage
hash re-recorded verified cleanly.

- **Правка.** `R/sf_run.R` adds `sf_run_locus_fields` and
  `sf_run_annotation_fields`; `sf_run_verify()` reads the row's `source_table`
  and `annotation_source`, selects the row whose `locus_id` matches, and adds
  one `gwas_source_identity` / `gwas_annotation_identity` row per copied field
  plus one `gwas_source_hash` / `gwas_annotation_hash` row per recorded digest.
  A missing table, row or column fails. Numeric fields compare with a 1e-9
  relative tolerance.
- **Проверка.** `tests/testthat/test-sf-run.R` writes a real two-row locus and
  annotation table and builds the GWAS row from them; the matched test pins 15
  source identity rows, 4 annotation identity rows and both hash rows; a new
  test pins the changed-gene, changed-annotation and changed-source-hash cases
  with the rest of the chain green.
  Evidence: `docs/metrics/roadmap-2026-12-09-source-identity.md`;
  `signal.json`.
- **Блокер.** None.
- **Следствие.** mismatched copied cases detected 0/3 → 3/3; the real
  `sf-i2-2026-12-08` chain verifies 86/86 checks (was 66), all 20 new checks
  `ok`; full suite 417 pass.

Acceptance: a run row whose copied locus or annotation value, or recorded
source hash, disagrees with the cited table fails with the field and both
values named; the matched real chain still verifies; full
`Rscript tests/testthat.R` green.

## SF-I2-EVIDENCE-IDENTITY — GWAS row vs the locus-evidence row it cites (2026-12-09)

**Status: done (2026-12-09).** Owner: roadmap worker.

The run-scoped `gwas-locus.tsv` carries eight cited locus-evidence fields plus
`evidence_source` and `evidence_sha256`, and the source table is hashed as a
stage input. The verifier never re-read the cited row, so an edited `h2_locus`
or any other cited value with every stage hash re-recorded verified cleanly.

- **Правка.** `R/sf_run.R` resolves the row's `evidence_source` in
  `sf_run_verify()`, selects the row whose `locus_id` matches, and adds one
  `gwas_evidence_identity` row per cited field plus one `gwas_evidence_hash` row
  for the recorded digest. Missing source, row or column fails; a row without
  any evidence field is skipped. Numeric fields compare with a 1e-9 relative
  tolerance because `write.table()` keeps 15 significant digits.
- **Проверка.** `tests/testthat/test-sf-run.R` writes a real two-row evidence table and
  builds the GWAS row from the row it cites; the matched test pins 8 identity
  rows and the hash row; a new test pins the changed-field and changed-hash
  cases with the rest of the chain green.
  Evidence: `docs/metrics/roadmap-2026-12-09-evidence-identity.md`;
  `signal.json`.
- **Блокер.** None.
- **Следствие.** mismatched cited evidence detected 0/2 → 2/2; the real
  `sf-i2-2026-12-08` chain verifies 66/66 checks, including 8 identity rows and
  the evidence hash `2ccfa121…`; full suite 399 pass.

Acceptance: a run row whose cited evidence value or recorded source hash
disagrees with the named `locus-evidence.tsv` fails with the field and both
values named; the matched real chain still verifies; full
`Rscript tests/testthat.R` green.

## SF-I2-MARKER-PANEL — marker bundle vs the validation panel row it cites (2026-12-09)

**Status: done (2026-12-09).** Owner: roadmap worker.

The marker bundle copies its assay id and five primer sequences from the
tidymarkers validation panel row and records that row's path and `sha256`, but
the verifier only hashed the panel and compared the bundle locus with the GWAS
row. A bundle that named another assay, or carried another row's primers, with
every hash re-recorded verified cleanly.

- **Правка.** `R/sf_run.R` re-reads the bundle's `source.path` panel CSV in
  `sf_run_verify()`, selects the row whose `locus` equals
  `source.panel_locus`, and adds one `marker_panel_identity` row per copied
  identity field (`assay_id`, `panel_locus`, `index_snp`) plus one
  `marker_panel_sequence` row per sequence. A missing row or field fails.
- **Проверка.** `tests/testthat/test-sf-run.R` writes a real panel row and marker
  bundle; the matched test pins 3 identity and 5 sequence rows; a new test pins
  the wrong-assay and wrong-sequence cases with the rest of the chain green.
  Evidence: `docs/metrics/roadmap-2026-12-09-marker-panel.md`; `signal.json`.
- **Блокер.** None.
- **Следствие.** mismatched marker panel fields detected 0/2 → 2/2; the real
  `sf-i2-2026-12-08` chain verifies with all 8 panel checks `ok`; full suite
  388 pass.

Acceptance: a bundle whose assay id or sequence disagrees with the cited panel
row fails with the stage, bundle, field and both values named; the matched real
chain still verifies; full `Rscript tests/testthat.R` green.

## SF-I2-ROW-RUN-ID — run_id column in tabular stage outputs (2026-12-09)

**Status: done (2026-12-09).** Owner: roadmap worker.

The I2 verifier compared the registry with the stage JSON files and hash-pinned
every artifact, but the row-level `run_id` inside the tabular outputs was never
read. The phenotype export's `phenotypes.csv` and the GWAS stage's
`gwas-locus.tsv` both repeat `run_id` as their first column and are the join
key downstream, so a row copied from another run with every hash re-recorded
verified cleanly.

- **Правка.** `R/sf_run.R` reads each run-scoped `.tsv`/`.csv` output in
  `sf_run_verify()` and adds one `row_run_id` check per file when a `run_id`
  column is present: every value must equal the registry's `run_id`. A foreign,
  blank or `NA` value fails; a table without the column is skipped.
- **Проверка.** `tests/testthat/test-sf-run.R` fixture writes a real phenotype row and
  accepts `phenotype_run_id`/`gwas_run_id`; the matched test pins two
  `row_run_id` rows; a new test pins the two foreign-id cases with the rest of
  the chain green.
  Evidence: `docs/metrics/roadmap-2026-12-09-row-run-id.md`; `signal.json`.
- **Блокер.** None.
- **Следствие.** foreign run_id rows detected 0/2 → 2/2; the real
  `sf-i2-2026-12-08` chain verifies with both `row_run_id` checks `ok`; full
  suite 376 pass.

Acceptance: a tabular stage output with a foreign `run_id` fails with the stage
and file named; the matched real chain still verifies; full
`Rscript tests/testthat.R` green.

## SF-I2-MARKER-IDENTITY — marker↔GWAS locus equality in the run verifier (2026-12-09)

**Status: done (2026-12-09).** Owner: roadmap worker.

The I2 dossier check compares the dossier sidecar with the GWAS row, but the
final `marker-bundle.json` repeats the locus (`locus.locus_id`,
`locus.index_snp`) and was never compared. A marker for another target verified
cleanly: every hash matched, only the subject differed.

- **Правка.** `R/sf_run.R` reads each run-scoped `marker-bundle.json` in
  `sf_run_verify()` and adds one `marker_locus_identity` row per repeated field
  (`locus_id`, `index_snp`). A missing field or a GWAS row without the columns
  fails; there is no fallback.
- **Проверка.** `tests/testthat/test-sf-run.R` fixture writes a real marker bundle;
  `.sf_run_chain()` accepts `marker_locus`, `marker_snp`, `gwas_locus` and
  `gwas_snp`; two new tests pin the two mismatch cases and the matched case.
  Evidence: `docs/metrics/roadmap-2026-12-09-marker-locus.md`; `signal.json`.
- **Блокер.** None.
- **Следствие.** mismatched marker identity cases detected 0/2 → 2/2; every existing
  real run keeps both marker identity rows `ok`; full suite 364 pass.

Acceptance: a marker bundle for another locus fails with the stage, bundle and
both values named; the matched real chains still verify; full
`Rscript tests/testthat.R` green.

## SF-I2-LOCUS-IDENTITY — dossier↔GWAS locus equality in the run verifier (2026-12-09)

**Status: done (2026-12-09).** Owner: roadmap worker.

The I2 chain hash-pins the dossier copy and proves the dossier stage consumed
the GWAS output, but the sidecar's `locus_id`/`index_snp` were never compared
with the GWAS row. A dossier for another locus verified cleanly: every hash
matched, only the subject differed.

- **Правка.** `R/sf_run.R` reads the first run-scoped GWAS `.tsv` in
  `sf_run_verify()` and adds one `dossier_locus_identity` row per sidecar field
  (`locus_id`, `index_snp`). A missing field or a GWAS row without the columns
  fails; there is no fallback.
- **Проверка.** `tests/testthat/test-sf-run.R` fixture carries both fields; chain
  builder accepts `gwas_locus`, `dossier_locus`, `gwas_snp`, `dossier_snp`; two
  new tests pin the two mismatch cases and the matched case.
  Evidence: `docs/metrics/roadmap-2026-12-09-dossier-locus.md`; `signal.json`.
- **Блокер.** None.
- **Следствие.** mismatched identity cases detected 0/2 → 2/2; on the real chain,
  `--locus L03` with the L01 dossier now stops with two failed
  `dossier_locus_identity` checks, while the matched run verifies in 44 checks;
  full suite 352 pass.

Acceptance: a dossier for another locus fails with the stage, sidecar and both
values named; the matched real chain still verifies; full
`Rscript tests/testthat.R` green.

## SF-I2-EVIDENCE — run carries the published locus evidence (2026-12-09)

**Status: done (2026-12-09).** Owner: roadmap worker.

G1 (`GWASILIY::locus_evidence_table()`) publishes `locus-evidence.tsv`, but the
I2 four-stage run still projected only `gwas-loci.tsv` plus the annotation, so
the dossier and case study cited evidence the registry never carried.

- **Правка.** `R/sf_run.R` adds `sf_run_locus_evidence()`; `scripts/reproduce.R`
  joins eight cited fields (`h2_locus`, `cs_source`, `cs_size`, `cs_pip`,
  `replication_status`, `validate_scan`, `validate_n_years`, `loo_status`) into
  the run-scoped `gwas-locus.tsv` and records `evidence_source` plus
  `evidence_sha256`. The table is a stage input, so verification hashes it.
- **Проверка.** `tests/testthat/test-sf-run.R` pins the join, the field set, and the
  missing-locus and missing-table errors.
  Evidence: `docs/metrics/roadmap-2026-12-09-i2-evidence.md`; `signal.json`.
- **Блокер.** None.
- **Следствие.** cited evidence fields in the run's GWAS stage 0/8 → 8/8; columns
  27 → 37; chain verifies with the upstream evidence hash `2ccfa121…`; same
  `run_id` rerun gives the same `gwas-locus.tsv` sha256; full suite 340 pass.

Acceptance: the run's GWAS stage carries the eight cited evidence fields with
the source hash; a missing or changed evidence table fails verification;
`./scripts/reproduce.sh` still verifies all four stages; full
`Rscript tests/testthat.R` green.

## SF-S4-LOCALE — locale-independent project manifest (2026-12-09)

**Status: done (2026-12-09).** Owner: roadmap worker.

S4 promises byte-identical manifests on unchanged inputs, but the file list was
ordered with `sort()` under the session's `LC_COLLATE`; the S1-locale evidence
recorded that residual risk without a measured case. A project whose file names
differ only by case (`Zeta.csv` vs `alpha.csv`) produced two different JSON
bytes and `sha256` under `C` and `en_US.UTF-8`.

- **Правка.** `R/sf_project_manifest.R` sorts the file list with
  `method = "radix"` (C collation), the same rule S1 uses for export rows.
- **Проверка.** `tests/testthat/test-sf-project-manifest.R` pins the C-locale file order
  and writes the manifest under `C` and `en_US.UTF-8` with one `run_id`,
  asserting equal `sha256`.
  Evidence: `docs/metrics/roadmap-2026-12-09.md`; `signal.json`.
- **Блокер.** None.
- **Следствие.** locale-invariant manifests 0/1 → 1/1 on the collation-sensitive
  fixture; both real projects produce the same manifest bytes as before the
  change, so no published hash moves.

Acceptance: both locales produce the same manifest bytes and `sha256`; file
order equals `sort(..., method = "radix")`; real-project manifests unchanged;
full `Rscript tests/testthat.R` green.

## SF-I2-FULL — four-stage provenance crate (2026-12-08)

**Status: done (2026-12-08).** Owner: worker C-I2-FULL.

Extend `SF-I2-RUN-ID` from three stages to four so the same `run_id` reaches
the Merovingen dossier and the tidymarkers marker record, not only the primer
design:

    phenotype -> gwas -> dossier -> marker

- **Правка.** `R/sf_run.R` grows the default stage order to four and keeps the
  old three-stage order available through `sf_run_verify(expected = ...)`.
  - **GWAS stage.** Read `GWASILIY/results/tables/gwas-loci.tsv` plus
    `locus-annotation-v2.tsv` for the selected locus instead of the fine-map
    table only; write one run-scoped `gwas-locus.tsv` with the shared `run_id`.
  - **Dossier stage.** Copy the published Merovingen dossier unchanged into
    `results/runs/<run_id>/dossier/` and add a sidecar with the source path,
    source `sha256`, upstream dossier `run_id` and the shared `run_id`. No
    write into Merovingen.
  - **Marker stage.** Build `marker-bundle.json` from the real T4
    validation-panel row (assay id, sequences, checks, source path and
    `sha256`); do not invent a PDF or ST.26 file while T5 code is absent.
  - **Envelope.** `results/runs/<run_id>/ro-crate-metadata.json`, RO-Crate 1.1
    with the W3C PROV-O prefix, one typed entity per stage artifact plus
    `prov:Activity`, `prov:used`, `prov:wasGeneratedBy`, `prov:wasDerivedFrom`,
    `prov:wasInformedBy`, `prov:wasAssociatedWith`, agent and tool version.
- **Проверка.** `sf_rocrate_checks()` proves every crate `sha256` equals the
  plain `run.json` record, and `scripts/reproduce.sh` regenerates and verifies
  all four stages. Evidence: `docs/metrics/i2-full-2026-12-08.md`.
- **Блокер.** None.
- **Следствие.** One `run_id` now reaches the phenotype export, GWAS locus row,
  dossier sidecar and marker bundle; the plain registry stays the comparison
  baseline and the three-stage order still works.

Acceptance: one `run_id` in the phenotype export, GWAS locus row, dossier
sidecar and marker bundle; every crate hash equals the plain manifest hash;
`./scripts/reproduce.sh` regenerates byte-identically; a mutated dossier hash
and a missing marker input each fail with stage and file named; full
`Rscript tests/testthat.R` green.

## S-ICC-UNBALANCED — REML/bootstrap ICC on unbalanced scans (2026-12-08)

**Status: done (2026-12-08).** Owner: worker S-ICC-UNBALANCED.

S2 drops every plant that misses one of the selected scans and has no committed
unbalanced fixture. Add a REML mixed-model ICC that keeps single-scan plants and
a parametric-bootstrap interval, then compare it with `psych::ICC()` on the same
trait × date rows.

- **Правка.**
  - **Code.** `R/sf_repeatability_reml.R`; call
    `sf_repeatability_reml(project_dir, traits = NULL, out = NULL,
    scans = NULL, boot = 100L, seed = 1L)`.
  - **Estimator.** `lme4::lmer(value ~ 1 + (1 | unit) + (1 | scan))` per
    trait × date; `ICC = var_unit / (var_unit + var_scan + var_resid)`;
    `scans = NULL` uses every available scan.
- **Проверка.**
  - **Interval.** Percentile parametric bootstrap through `lme4::bootMer()`
    with a fixed seed. A singular or non-converged fit, or `boot = 0`, yields
    `NA` bounds, never a fabricated finite interval.
  - **Contract.** Same six columns as `sf_repeatability()`:
    `trait, date, ICC, lower, upper, n`; `n` counts distinct units with at
    least one non-missing observation, so single-scan units are not silently
    dropped.
  - **Fixture.** `tests/testthat/fixtures/icc-unbalanced/` — 8 units × 2 dates
    with 3-, 2- and 1-scan units, one committed test.
  - **Evidence.** `docs/metrics/s-icc-unbalanced-2026-12-08.md` — NO3
    comparison on keys estimable by both estimators, the 56 not-estimable S2
    keys, maximum and median disagreement, a known-ICC simulation for CI
    coverage, and exact commands.
- **Блокер.** None.
- **Следствие.** 560/560 NO3 keys estimable by both estimators;
  `|REML - psych|` median 0, maximum 0.0541, 21 keys above 0.01 and one above
  0.05; 308 rows gain incomplete units under REML; fixture date 2 is `NA` for
  psych (`n = 2`) and finite with `n = 8` under REML. Bootstrap coverage was
  0.87 on 76 finite intervals in a 100-replicate known-ICC simulation. Full
  suite 322 pass, 1 skip, 3 warnings.

Acceptance: `sf_repeatability()` output is unchanged; REML counts all units with
any scan; the fixture proves psych drops incomplete units while REML does not;
bootstrap bounds are finite only when the fit supports them; CI coverage is
reported; full `Rscript tests/testthat.R` green.

## S-CHORE — untracked results and clean tree (2026-12-08)

**Status: done (2026-12-08).** Owner: worker S-CHORE.

`git status` showed an untracked `results/` tree (13 files, 16 MB) on `main`.
`results/` is the documented runtime output directory for S1–S4 and I2
(`results/exports`, `results/manifests`, `results/reports`, `results/runs`,
`results/tables`); every file there is regenerable from `data/` with a fixed
`run_id`, and the S1 evidence already called it "gitignored `results/`" while
`.gitignore` was missing the rule.

- **Правка.** One `.gitignore` block `results/` under a new "Generated analysis
  outputs" heading.
  - **Decision.** Ignore `results/` as a whole; do not move artifacts to
    `inst/extdata` or `docs`, because they are outputs, not inputs or evidence.
- **Проверка.** `docs/metrics/s-chore-2026-12-08.md` — `git status`
  before/after, tracked-file count under `results/` (0), and the gate run.
- **Блокер.** None.
- **Следствие.** `results/` disappears from `git status --porcelain` and no
  file under it is tracked; the regenerable outputs stay out of the tree.

Acceptance: `git status --porcelain` empty after the change; full
`Rscript tests/testthat.R` green; no tracked file under `results/`.

## SF-I2-RUN-ID — one run_id from phenotype to primer (2026-12-08)

**Status: done (2026-12-08).** Owner: worker I2.

Propagate one `run_id` and one run manifest through the chain
StatFaRmer export → GWAS locus → tidymarkers primer, so the plant-to-primer
report joins its stages on an identifier instead of file names.

- **Правка.** `R/sf_run.R` — `sf_run_start()`, `sf_run_add_stage()`,
  `sf_run_verify()`; a run JSON plus one stage JSON per stage.
  - Each stage records `run_id`, tool, tool version, date, input files and
    output files with `sha256`, so a changed or missing link fails verification.
  - **Chain.** `scripts/reproduce.sh` runs export (`sf_export_gwas()`), the S4
    project manifest (`sf_project_manifest()`), the GWAS locus stage and the
    tidymarkers KASP stage; no manual assembly.
  - **Stage artifacts.** Export `manifest.json`,
    `results/runs/<run_id>/gwas-locus.tsv`,
    `results/runs/<run_id>/marker-bundle.json`; all carry the same `run_id`.
- **Проверка.** `docs/metrics/i2-run-id-2026-12-08.md` — the plant-to-primer
  report, the three artifacts, hashes and a deliberately broken link.
- **Блокер.** None.
- **Следствие.** StatFaRmer owns the contract and the run registry. GWASILIY
  and tidymarkers are read at their published artifacts; no pipeline change is
  required in either repo for this lane.

Acceptance: one `run_id` in the three artifacts; `scripts/reproduce.sh`
regenerates the export and the chain; `sf_run_verify()` reports a broken hash
or a missing stage link; full `Rscript tests/testthat.R` green.

## SF-DIGITAL-MOVE — digital phenotype layer (2026-12-08)

**Status: done (2026-12-08).** Owner: worker SF-DIGITAL-MOVE.

Move the soybean digital-phenotype analysis out of GWASILIY (`R/digital_*.R`)
into StatFaRmer as a reproducible, non-Shiny layer: ingest → QC → aggregation by
cultivar and date → reaction norms (BLUP/lm) → growth ILR. StatFaRmer owns the
source of truth and publishes the S1 export consumed by GWASILIY.

- **Правка.**
  - **Data.** `data/digital-gwas-2025-07-14/` (copied from GWASILIY
    `data/interim/digital/project_2025-07-14_b51-91_soy`, gitignored).
  - **Code.** `R/digital_phenotype.R`; CLI `scripts/sf_export_digital.R`.
  - **Contract.** `sf_export_digital()` writes tidy
    `unit × trait × time × value`, the cultivar curves, trait units and a
    checksummed manifest with `run_id` and schema version.
  - **Deleted from GWASILIY.** `read_digital_phenotype()`,
    `digital_trait_table()`, `digital_value_rules()`, `digital_curves_lmer()`,
    `digital_curves_lm()`, `digital_growth_ilr()`, `bind_digital_curves()`,
    `read_digital_config()` and their private curve helpers.
- **Проверка.** `docs/metrics/sf-digital-move-2026-12-08.md` — row counts,
  parity against the cached GWASILIY targets, 153-locus statement.
- **Блокер.** None.
- **Следствие.** GWASILIY reads the export through `R/sf_digital_export.R`;
  the moved ingest, value-rule and curve functions were deleted from GWASILIY.
  Its `extract_digital_phenotype()` and `read_digital_cultivar_map()` stay
  because the flowering and stack branches read the same register workbook;
  that boundary is documented in the GWASILIY ROADMAP.

Acceptance: export reads in GWASILIY; counts match the current digital targets;
old branch deleted; CI/check green.

## SF-S1-GWAS-EXPORT — tidy GWAS phenotype contract (2026-12-08)

**Status: done (2026-12-08).** Owner: worker S1.

Publish the general (non-digital) phenotype contract consumed by GWASILIY:
one call turns a processed StatFaRmer project into a tidy CSV plus a
checksummed manifest, with no Shiny and no manual reassembly on the consumer
side.

- **Правка.**
  - **Code.** `R/sf_export_gwas.R`; contract documented in
    `docs/phenotype-export.md`.
  - **Call.** `sf_export_gwas(project_dir, out_dir, run_id = NULL,
    version = "1.0.0", traits = NULL)`.
  - **Output.** `<out_dir>/phenotypes.csv` with exactly
    `run_id, schema_version, unit, trait, time, value`, one row per plant
    unit × trait × measurement time, sorted by `unit`, `trait`, `time`; `time`
    is ISO-8601 UTC from `timestamp_group` (fallback `timestamp`, then
    `dbscan_cluster`).
  - **Manifest.** `<out_dir>/manifest.json` with `run_id`, `version`, contract
    and producer labels, `filters` (trait source, trait count, time column,
    config processing/outlier settings), `units` (trait → measurement unit),
    `counts` and `files` (`path`, `rows`, `bytes`, `sha256` of
    `phenotypes.csv`).
  - **Determinism.** No timestamp field; the same inputs and `run_id` produce
    the same CSV bytes, the same manifest bytes and the same hash.
- **Проверка.** Round-trip and byte-stability tests pass; the manifest
  `sha256` matches the CSV; a real `data/project_NO3` export reads through the
  GWASILIY reader. Evidence: `docs/metrics/s1-export-2026-12-08.md`.
- **Блокер.** None.
- **Следствие.** GWASILIY `R/sf_phenotype_export.R`
  (`sf_read_phenotype_export()`) reads the CSV as written and only validates
  the six contract columns.

Acceptance: exact six-column contract; row count equals the unit × trait × time
keys present (a full grid on the mini fixture); manifest `sha256` matches the
CSV; units cover every exported trait; round-trip and byte-stability tests pass;
a real `data/project_NO3` export reads through the GWASILIY reader; full
`Rscript tests/testthat.R` green. Evidence:
`docs/metrics/s1-export-2026-12-08.md`.

## SF-S2-REPEATABILITY — trait × date ICC with CI (2026-12-08)

**Status: done (2026-12-08).** Owner: worker S2.

Repeatability of every trait on every measurement date: ICC(2,1) over repeated
technical scans with a 95% confidence interval.

- **Правка.**
  - **Code.** `R/sf_repeatability.R`; call
    `sf_repeatability(project_dir, traits = NULL, out = NULL, scans = 2L)`.
  - **Estimator.** ICC(2,1) — two-way random effects, absolute agreement,
    single rater — via `psych::ICC()`; the interval is psych's F-based ICC2
    bound. Raters are the first `scans` technical scans of each plant on that
    date.
  - **Scope and filters.** Trait list from `config.json`
    (`outlier_detection$outlier_detection_variables`); raw scans restricted to
    the unit × date keys retained in `<project>_merged_table.rds`; units
    missing a scan are dropped; an estimable trait × date needs at least three
    complete units and positive variance. Every other configured trait × date
    stays in the table with `NA` ICC/bounds and its complete-unit count.
  - **Output.** Exactly `trait, date, ICC, lower, upper, n`; one row per trait
    × date, `n` = complete units; optional TSV through `out`.
- **Проверка.**
  - **Tests.** `tests/testthat/test-sf-repeatability.R` (balanced synthetic
    fixture, exact columns, finite CI, real `data/project_NO3`). The unbalanced
    path (incomplete units dropped, dates with fewer than three complete units
    omitted) is checked by the ad-hoc command recorded in the evidence file.
  - **Evidence.** `docs/metrics/s2-repeatability-2026-12-08.md`.
- **Блокер.** None.
- **Следствие.** NO3 produces 616 rows (44 traits × 14 dates: 560 estimable,
  56 not estimable); all ICC and bounds are finite on estimable rows, with no
  CI violations.

Acceptance: exact six-column contract; unique trait × date keys; every
estimable ICC and both bounds finite with `lower <= ICC <= upper`; not
estimable keys are present with `NA` bounds; NO3 produces a non-empty table;
full `Rscript tests/testthat.R` green.

## SF-S2-ESTIMABILITY — explicit not-estimable rows (2026-12-08)

**Status: done (2026-12-08).** Owner: roadmap worker.

S2 omitted every trait × date it could not estimate, so a downstream join could
not tell "not measured" from "zero variance". The queue acceptance asks for
zero-variance traits to be listed as not estimable.

- **Правка.** `R/sf_repeatability.R` keeps one row per configured trait × date in
  the filtered data. An unestimable key has `NA` ICC/lower/upper and `n` =
  complete units; the six-column contract is unchanged.
- **Проверка.** `tests/testthat/test-sf-repeatability.R` pins the NO3 grid (616 keys,
  560 estimable, 56 NA) and a synthetic constant trait (2 dates, `n = 6`, `NA`
  bounds).
  Evidence: `docs/metrics/roadmap-2026-12-08.md`; `signal.json`.
- **Блокер.** None.
- **Следствие.** NO3 verdict coverage 560/616 keys (90.9%) → 616/616 (100%); the 560
  estimable ICC values are unchanged.

Acceptance: 616 unique trait × date rows on NO3; 56 not-estimable rows with
`NA` bounds and a complete-unit count; full suite green.

## SF-S3-QC-REPORT — QC report per project (2026-12-08)

**Status: done (2026-12-08).** Owner: worker S3.

Render one HTML quality-control report per project from the processed merged
table: missingness, outliers, method drift and the filters used.

- **Правка.**
  - **Code.** `R/sf_qc_report.R`; call
    `sf_qc_report(project_dir, out_file = NULL, title = NULL)`.
  - **Default output.** `results/reports/qc-<project>.html`; generated Rmd
    rendered with `rmarkdown::render()`.
  - **Missingness.** Per trait — rows, missing values, percent; per date —
    rows, missing trait cells, percent.
  - **Outliers.** Robust z score `|z| > 3` from the trait median and MAD, with
    counts and percent per trait.
  - **Method drift.** Per trait × date missing-value share and outlier share; a
    date is flagged when either share moves more than 25 percentage points
    from that trait's median share across dates. The config's declared method
    switches are listed as filters.
  - **Filters.** Project, trait source, `outlier_method`, `use_iqr`,
    `use_logit`, `tech_agg`, `iqr_factors`, outlier threshold, drift threshold.
  - **Reuse.** Reads the wizard-produced `<project>_merged_table.rds` and
    `config.json`; no new UI, parser, Shiny module or package conversion.
- **Проверка.** `docs/metrics/s3-qc-2026-12-08.md` — rendered reports on
  `data/project_NO3` (3,915 rows, 234 units, 14 dates, 44 traits) and
  `data/project_soy_2024-05` (1,020 rows, 204 units, 5 dates, 62 traits),
  table counts recomputed from the merged tables, and the full test suite.
- **Блокер.** None.
- **Следствие.** Both project reports render; each names missingness,
  outliers, method drift and the filters, and table numbers match the
  merged-table diagnostics.

Acceptance: both project reports render; each names missingness, outliers, method
drift and the filters; table numbers match the merged-table diagnostics; full
`Rscript tests/testthat.R` green.

## SF-S4-MANIFEST — reproducible project manifest (2026-12-08)

**Status: done (2026-12-08).** Owner: worker S4.

One JSON per processed project that pins the filtering settings, the package
versions and the sha256 of every input file, so a rerun can prove it consumed
the same inputs.

- **Правка.**
  - **Code.** `R/sf_project_manifest.R`; call
    `sf_project_manifest(project_dir, out = NULL, run_id = NULL)`.
  - **Default output.** `results/manifests/<project>-phenotype-manifest.json`.
  - **Fields.** `run_id`, `schema_version`, `project`, `generated_by`;
    `filters` (config processing parameters and outlier settings, trait
    source, trait count, unit/date keys); `packages` (versions of `digest`,
    `jsonlite`, `psych`, `lme4`, `emmeans`, `ggplot2`, `rmarkdown`, `knitr`,
    `openxlsx`, `readxl`, plus R); `files` (`path`, `bytes`, `sha256`) for
    every file directly inside the project directory, sorted by path.
  - **Determinism.** No timestamp field. With the same inputs and the same
    `run_id` the JSON bytes and the file hashes are identical; without
    `run_id` the default `sf-<project>-<UTC timestamp>` makes the bytes differ
    by design.
- **Проверка.** `docs/metrics/s4-manifest-2026-12-08.md` — two manifests per
  project on `data/project_NO3` and `data/project_soy_2024-05`, byte-identical
  reruns (sha256 `53a5528…` and `e521e73…`), 9 hashed files each, and the full
  test suite.
- **Блокер.** None.
- **Следствие.** Two runs on unchanged inputs produce the same manifest bytes
  and hashes; `filters`, `packages` and the file hashes are present.

Acceptance: two runs on unchanged inputs produce the same manifest bytes and
hashes; `filters`, `packages` and the file hashes are present; full
`Rscript tests/testthat.R` green.

## SF-S1-LOCALE-DETERMINISM — locale-independent export bytes (2026-12-08)

**Status: done (2026-12-08).** Owner: roadmap worker.

S1 promises that the same inputs and `run_id` give the same CSV and manifest
bytes, but rows were sorted with `order()` under the session's `LC_COLLATE`.
Two exports of `data/project_NO3` with the same `run_id` under `C` and
`en_US.UTF-8` produced different bytes although the rows were identical as a
multiset, so the manifest `sha256` and the I2 registry hashes did not travel
across machines.

- **Правка.** `R/sf_export_gwas.R` sorts rows with `order(..., method = "radix")`,
  which sorts in the C locale. One ordering rule, no new field.
- **Проверка.** `tests/testthat/test-sf-export-gwas.R` pins the C-locale row order and
  exports under `C` and `en_US.UTF-8` with the same `run_id`, asserting equal
  `sha256` for `phenotypes.csv` and `manifest.json`.
  Evidence: `docs/metrics/roadmap-2026-12-08.md`; `signal.json`.
- **Блокер.** None.
- **Следствие.** locale-invariant exports 0/2 → 2/2; 122,232 lines reordered, none
  changed; `scripts/reproduce.sh` re-verifies export → gwas → marker.

Acceptance: both locales produce byte-identical CSV and manifest; row order

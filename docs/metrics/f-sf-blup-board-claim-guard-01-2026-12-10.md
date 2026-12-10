# F-SF-BLUP-BOARD-CLAIM-GUARD-01 — the board BLUP claims hold under executable checks

Date: 2026-12-10 (rework). Branch: `docs/f-sf-blup-board-claim-guard-01-rework`
(from `origin/main` `69772a2`). Task: `F-SF-BLUP-BOARD-CLAIM-GUARD-01`. Owner:
documentation worker.

## Finding

Before `SF-BLUP-BOARD-CLAIM-GUARD`, the only thing stopping a later board row
from re-quoting the superseded 0.909 entry-mean H2 or reopening the BLUP model
decision was prose in `ROADMAP.md`. The guard landed in `a02fb09`
(`scripts/verify_blup_board_claims.R` plus `tests/testthat/test-blup-board-claims.R`)
and was wired into the gate after the ADR guard. This row re-verifies that the
merged board is guarded and that every drift fails, instead of trusting the
merge message. No code changed.

The design was already recorded in
`docs/metrics/sf-blup-board-claim-guard-2026-12-10.md`; this record is the
follow-up measurement on the merged tree and does not duplicate it.

## Rework (review verdict 2026-12-10)

The first version of this record quoted a one-off `/tmp` probe table that
targeted the first `^## .*SF-BLUP-MODEL-IDENT` heading. Commit `db01903`
(`F-SF-BLUP-MODEL-IDENT-ROW-02`, merged after the first record) added a
`SF-BLUP-MODEL-IDENT-ROW-02` reconciliation section above the definition
section and narrowed the guard to exclude `-ROW-*` headers. On the merged tree
the probe therefore mutated a section the guard ignores: four of its six
"exit 1" rows replayed as exit 0 with the positive counts, and the recorded
table was stale.

Two changes answer the review:

- The negative evidence is now the committed test file, not a `/tmp` script.
  Every drift fixture in `tests/testthat/test-blup-board-claims.R` targets
  `^## .*SF-BLUP-MODEL-IDENT-01 ` explicitly and asserts `res$status == 1L`,
  so it cannot rot the same way.
- The `-ROW-*` exclusion is recorded as an accepted residual hole in
  *Residual risk* below, with its reason.

## Guard on the live board

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_board_claims.R
file: /root/development/StatFaRmer/ROADMAP.md
blup model sections: 1
model decision lines: 0
stale 0.909 sections: 0
model quotes: 2 of 2
lane B quotes: 3 of 3
lane B app default: present
$ echo $?
0
```

`stopifnot()` follows the print, so a non-zero count or a missing quote exits
1. The single model section is `F-SF-BLUP-MODEL-IDENT-01` at `ROADMAP.md:349`;
`blup model sections: 1` counts it after the `-ROW-*` exclusion at
`scripts/verify_blup_board_claims.R:29-34`. The lane-B lines come from
`SF-BLUP-DEFAULT-LANE-CLAIM-GUARD`; the four rules named by this task are
`blup model sections`, `model decision lines`, `stale 0.909 sections` and
`model quotes`.

## Drift fixtures exit 1

`tests/testthat/test-blup-board-claims.R` copies the live `ROADMAP.md` into a
temp directory, introduces one drift, runs the guard on the copy and asserts a
non-zero exit status:

| fixture | mutation | asserted drift |
|---|---|---|
| missing heading | rename `SF-BLUP-MODEL-IDENT-01` heading to `SF-BLUP-MODEL` | `blup model sections: 0`, status 1 |
| reopened decision | append `A model decision is needed before the next fit.` | `model decision lines: 1`, status 1 |
| unlabelled 0.909 | append a section that quotes 0.909 without `superseded` | `stale 0.909 sections: 1`, status 1 |
| missing 851.013 | replace `851.013` in the model section | `model quotes: 1 of 2`, status 1 |
| missing lane-B H2 | replace `0.814319` in the model section | `lane B quotes: 2 of 3`, status 1 |
| missing app default | replace `app default` in the model section | `lane B app default: missing`, status 1 |

The first four are the drifts named by this task; the last two are the
`SF-BLUP-DEFAULT-LANE-CLAIM-GUARD` increment. Each case ends with
`expect_equal(res$status, 1L)`, so the test file is the reproducible statement
that every drift exits 1.

```console
$ /opt/R-4.6.1/bin/Rscript tests/testthat/test-blup-board-claims.R
Test passed with 7 successes 🎉.
Test passed with 3 successes 🥳.
Test passed with 2 successes 🎉.
Test passed with 2 successes 🥳.
Test passed with 2 successes 🥇.
Test passed with 4 successes 🎉.
Test passed with 4 successes 🎊.
$ echo $?
0
```

Seven cases (one positive, six drifts) and 24 assertions.

## Gate wiring

```console
$ grep -c verify_blup_board_claims tests/testthat.R
1
```

`tests/testthat.R` runs the guard with `system2()` before `test_dir()` and
quits 1 on a non-zero status, so a drift fails the gate even if no test file
mentions it.

The full gate (`tests/testthat.R`) was already measured on the guard branch at
`FAIL 0 | WARN 1 | SKIP 0 | PASS 510` and is not re-run here: this row touches
documentation only and the project's check budget runs the full gate on the
merge, not per documentation row.

## Environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` (R 4.6.1), matching `renv.lock` and
  the pin in the repo check scripts.
- Packages: `testthat` 3.3.2, already in `renv.lock`; nothing added.
- Model lane: deterministic statistics; no LLM and no LAYA service.

## Files

- `ROADMAP.md` — the `F-SF-BLUP-BOARD-CLAIM-GUARD-01` section (reworked
  `Проверка` and `Следствие`).
- `docs/metrics/f-sf-blup-board-claim-guard-01-2026-12-10.md` (this record).
- No code change: the guard, the test file and the `tests/testthat.R` wiring
  are unchanged at `origin/main` `69772a2`.

## Residual risk

- **Accepted hole (`-ROW-*` sections).** Since `db01903`, the guard excludes
  `SF-BLUP-MODEL-IDENT-ROW-*` headings from `blup model sections` and applies
  the `851.013` / `0.932035` / `243.138` / `0.593803` / `0.814319` /
  `app default` quote rules to the one definition section only
  (`scripts/verify_blup_board_claims.R:29-34,47-52,58-64`). A reconciliation
  row can therefore quote a wrong model number, or drop the lane-B H2, and the
  gate stays green. **Decision: accept.** A `-ROW-*` section is a
  reconciliation row that must be free to quote historical and pre-fix
  numbers; the canonical numbers belong to the single definition section,
  which stays pinned. The residual is a documentation error in a redundant
  citation, not a lost guard on the definition. If it ever needs closing, the
  rule is to forbid model numbers in `-ROW-*` sections entirely, or to require
  a `-ROW-*` section that quotes `h2` to repeat the definition's pair; neither
  is implemented here.
- The guard is a board check. It reads only `ROADMAP.md`; it cannot see
  `shiny/app/module_blup_ranking.R`, so a flipped `apply_spatial` default
  stays green. That limit is recorded in
  `F-SF-BLUP-DEFAULT-LANE-CLAIM-GUARD-01-LIMIT`.
- The `stale 0.909` rule is section-scoped with `superseded` as the escape
  hatch, so a bare 0.909 can still hide in a section that says `superseded`
  elsewhere. That is the historical-row allowance, not a claim of full
  protection.

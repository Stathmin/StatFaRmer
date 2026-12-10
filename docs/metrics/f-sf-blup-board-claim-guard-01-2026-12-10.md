# F-SF-BLUP-BOARD-CLAIM-GUARD-01 — the board BLUP claims hold under executable checks

Date: 2026-12-10. Branch: `docs/f-sf-blup-board-claim-guard-01` (from
`origin/main` `6eaae32`). Task: `F-SF-BLUP-BOARD-CLAIM-GUARD-01`. Owner:
documentation worker.

## Finding

Before `SF-BLUP-BOARD-CLAIM-GUARD`, the only thing stopping a later board row
from re-quoting the superseded 0.909 entry-mean H2 or reopening the BLUP model
decision was prose in `ROADMAP.md`. The guard landed in `a02fb09`
(`scripts/verify_blup_board_claims.R` plus `tests/testthat/test-blup-board-claims.R`)
and was wired into the gate after the ADR guard. This row re-verifies that the
merged board is guarded and that every drift exits 1, instead of trusting the
merge message. No code changed.

The design was already recorded in
`docs/metrics/sf-blup-board-claim-guard-2026-12-10.md`; this record is the
follow-up measurement on the merged tree and does not duplicate it.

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
1. The lane-B lines come from `SF-BLUP-DEFAULT-LANE-CLAIM-GUARD`; the four
rules named by this task are `blup model sections`, `model decision lines`,
`stale 0.909 sections` and `model quotes`.

## Each named drift exits 1

A probe (`/tmp/opencode/blupguard/cases.R`) copies the live `ROADMAP.md`, adds
one drift, and runs the guard with the copy as its root:

```console
$ /opt/R-4.6.1/bin/Rscript cases.R
live board             exit=0 | blup model sections: 1 | model decision lines: 0 | stale 0.909 sections: 0 | model quotes: 2 of 2 | lane B quotes: 3 of 3 | lane B app default: present
missing heading        exit=1 | blup model sections: 0 | model decision lines: 0 | stale 0.909 sections: 0 | model quotes: 0 of 2 | lane B quotes: 0 of 3 | lane B app default: missing
reopened decision      exit=1 | blup model sections: 1 | model decision lines: 1 | stale 0.909 sections: 0 | model quotes: 2 of 2 | lane B quotes: 3 of 3 | lane B app default: present
unlabelled 0.909       exit=1 | blup model sections: 1 | model decision lines: 0 | stale 0.909 sections: 1 | model quotes: 2 of 2 | lane B quotes: 3 of 3 | lane B app default: present | Error: n_stale == 0L is not TRUE
missing 851.013        exit=1 | blup model sections: 1 | model decision lines: 0 | stale 0.909 sections: 0 | model quotes: 1 of 2 | lane B quotes: 3 of 3 | lane B app default: present | Error: missing token(s) in the BLUP model section: 851.013
missing lane-B H2      exit=1 | blup model sections: 1 | model decision lines: 0 | stale 0.909 sections: 0 | model quotes: 2 of 2 | lane B quotes: 2 of 3 | lane B app default: present | Error: missing token(s) in the BLUP model section: 0.814319
missing app default    exit=1 | blup model sections: 1 | model decision lines: 0 | stale 0.909 sections: 0 | model quotes: 2 of 2 | lane B quotes: 3 of 3 | lane B app default: missing | Error: missing token(s) in the BLUP model section: app default
```

The four drifts named by the finding are `missing heading`, `reopened
decision`, `unlabelled 0.909` and `missing 851.013`; each exits 1 with the
counted rule visible. The two lane-B drifts are the increment from
`SF-BLUP-DEFAULT-LANE-CLAIM-GUARD` and also exit 1.

## Test file and gate wiring

```console
$ /opt/R-4.6.1/bin/Rscript tests/testthat/test-blup-board-claims.R
Test passed with 7 successes 😸.
Test passed with 3 successes 😀.
Test passed with 2 successes 🥳.
Test passed with 2 successes 😀.
Test passed with 2 successes 🎊.
Test passed with 4 successes 😀.
Test passed with 4 successes 😸.
$ echo $?
0
$ grep -c verify_blup_board_claims tests/testthat.R
1
```

That is seven cases — one positive plus six drift fixtures — and 24
assertions. `tests/testthat.R` runs the guard with `system2()` before
`test_dir()` and quits 1 on a non-zero status, so a drift fails the gate even
if no test file mentions it.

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

- `ROADMAP.md` — the `F-SF-BLUP-BOARD-CLAIM-GUARD-01` section.
- `docs/metrics/f-sf-blup-board-claim-guard-01-2026-12-10.md` (this record).
- No code change: the guard, the test file and the `tests/testthat.R` wiring
  are unchanged at `origin/main` `6eaae32`.

## Residual risk

- The guard is a board check. It reads only `ROADMAP.md`; it cannot see
  `shiny/app/module_blup_ranking.R`, so a flipped `apply_spatial` default
  stays green. That limit is the next row,
  `F-SF-BLUP-DEFAULT-LANE-CLAIM-GUARD-01-LIMIT`.
- The `stale 0.909` rule is section-scoped with `superseded` as the escape
  hatch, so a bare 0.909 can still hide in a section that says `superseded`
  elsewhere. That is the historical-row allowance, not a claim of full
  protection.

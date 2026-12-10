# SF-BLUP-BOARD-CLAIM-GUARD — the board can no longer re-quote the superseded BLUP H2

Date: 2026-12-10. Branch: `chore/blup-board-claim-guard` (from `origin/main`
`54ce4d8`, `merge: docs/f-sf-blup-model-ident-01 into main (steward)`). Task:
`SF-BLUP-BOARD-CLAIM-GUARD`. Owner: documentation worker.

## Finding

`SF-BLUP-MODEL-IDENT-ROW` left the board with one BLUP model section and the
identified numbers `851.013` and `0.932035`. Nothing executable stopped the
next row from re-quoting the superseded `0.909` entry-mean H2 or reopening the
model decision. This run adds the missing guard, in the same plain-`Rscript`
pattern as `scripts/verify_roadmap_fields.R` and
`scripts/verify_adr_register.R`.

The live board already meets the four rules, so `ROADMAP.md` is unchanged.

## What the guard checks

`scripts/verify_blup_board_claims.R` reads `ROADMAP.md` (optional first
argument: a directory holding a mutated copy) and prints four counts:

1. `blup model sections` — `## ` headings matching `SF-BLUP-MODEL-IDENT` must
   be exactly 1.
2. `model decision lines` — no line may contain `model decision is needed`.
3. `stale 0.909 sections` — a `## ` section containing `0.909` must also
   contain `superseded` (case-insensitive).
4. `model quotes` — the single model section must quote both `851.013` and
   `0.932035` (`2 of 2`).

`stopifnot()` follows the print, so any drift exits 1.

Live board:

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_board_claims.R
file: /root/development/StatFaRmer/ROADMAP.md
blup model sections: 1
model decision lines: 0
stale 0.909 sections: 0
model quotes: 2 of 2
$ echo $?
0
```

## Negative fixture

`tests/testthat/test-blup-board-claims.R` copies the live `ROADMAP.md` into a
temp directory and introduces one drift per case, asserting exit 1:

- rename the model heading, so the section count is 0;
- append `A model decision is needed before the next fit.`;
- append a synthetic section with an unlabelled `0.909`;
- strip `851.013` from the model section, so the quote count is `1 of 2`.

The live board is the positive case (exit 0 and all four counts). The fixture
also runs standalone:

```console
$ /opt/R-4.6.1/bin/Rscript tests/testthat/test-blup-board-claims.R
Test passed with 5 successes
Test passed with 3 successes
Test passed with 2 successes
Test passed with 2 successes
Test passed with 2 successes
$ echo $?
0
```

That is 14 assertions: 5 in the positive case and 9 across the four negative
cases.

## Gate wiring

`tests/testthat.R` runs the guard before `test_dir()`, like the ADR guard, and
quits 1 when it drifts. The guard is also exercised as a test file.

```console
$ grep -c verify_blup_board_claims tests/testthat.R
1
$ /opt/R-4.6.1/bin/Rscript tests/testthat.R
...
[ FAIL 0 | WARN 1 | SKIP 0 | PASS 510 ]
$ echo $?
0
```

The single warning is pre-existing and unrelated to this row; no test failed.

## Environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1
  (2026-06-24)`, matching `renv.lock` `R.Version` 4.6.1 and the pin in the repo
  check scripts.
- Packages: `testthat` 3.3.2 — already in `renv.lock`; no package added or
  changed for this row.
- Model lane: deterministic statistics; no LLM and no LAYA service.

## Files

- `scripts/verify_blup_board_claims.R` (new) — the guard.
- `tests/testthat/test-blup-board-claims.R` (new) — positive case plus four
  drift fixtures.
- `tests/testthat.R` — gate wiring.
- `docs/metrics/sf-blup-board-claim-guard-2026-12-10.md` (this record).

`ROADMAP.md` is not touched: the live board passes all four rules.

## Residual risk

The `0.909` rule is section-scoped, so a future section can still quote the
number if it also says `superseded` anywhere in the same section. That is the
intended escape hatch for the historical rows; it does not protect a bare
`0.909` inside a field body of a section that mentions `superseded` elsewhere.

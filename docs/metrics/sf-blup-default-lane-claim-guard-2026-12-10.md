# SF-BLUP-DEFAULT-LANE-CLAIM-GUARD — the guard now pins the shipped spatial-on lane B

Date: 2026-12-10. Branch: `chore/blup-default-lane-claim-guard` (from
`a02fb09`, `docs(blup): guard the board BLUP claims (SF-BLUP-BOARD-CLAIM-GUARD)`).
Task: `SF-BLUP-DEFAULT-LANE-CLAIM-GUARD`. Owner: documentation worker.

## Finding

The board section `## F-SF-BLUP-MODEL-IDENT-01` quotes both identified-term
lanes. Lane B (`mean_spat_resid ~ (1|cultivar) + (1|repeat)`, cultivar+batch
`243.138`, `h2` `0.593803`, `h2_entry` `0.814319`) is the shipped app default:
`shiny/app/module_blup_ranking.R:65` sets
`checkboxInput(ns("apply_spatial"), ..., value = TRUE)`.

`SF-BLUP-BOARD-CLAIM-GUARD` created `scripts/verify_blup_board_claims.R`, but
its quote rule pinned only lane A (`851.013`, `0.932035`). A later row could
delete lane B, or delete the `app default` label that marks it as the shipped
model, and the guard would still exit 0. That reopens redteam point (a): a
spatial-off lane read as the shipped model.

The guard already existed on this base, so this task extended that same script
with two rules and did not create a second script. `ROADMAP.md` already carried
lane B on `origin/main`, so the board is unchanged.

## What the guard checks now

`scripts/verify_blup_board_claims.R` keeps rules (a)–(d) and adds (e), with (f)
being the existing two-number quote rule kept intact:

1. `blup model sections` — `## ` headings matching `SF-BLUP-MODEL-IDENT` must
   be exactly 1.
2. `model decision lines` — no line may contain `model decision is needed`.
3. `stale 0.909 sections` — a `## ` section containing `0.909` must also
   contain `superseded` (case-insensitive).
4. `model quotes` — **(f)** the single model section must quote both `851.013`
   and `0.932035` (`2 of 2`).
5. `lane B quotes` — **(e)** the same section must quote `243.138`,
   `0.593803`, `0.814319` (`3 of 3`).
6. `lane B app default` — **(e)** the same section must contain the phrase
   `app default`, case-insensitive (`present`).

Counts print first; then the drift check stops with the missing tokens named,
so the process exits 1 and the error names each absent token.

### Live board: lane B is inside the model section

```console
$ grep -n '^## ' ROADMAP.md | sed -n '1,2p'
6:## F-SF-BLUP-MODEL-IDENT-01 — the shipped BLUP model no longer aliases genotype with table (2026-12-10)
67:## F-SF-BLUP-DR-ROW-STALE-1 — the "28 sections" acceptance is base-relative, measured on three trees (2026-12-10)
$ grep -n '0.814319' ROADMAP.md
46:  `h2_entry` 0.814319. Both lanes omit `(1|table_no)`; the plot-basis `h2` is
```

Line 46 lies between heading lines 6 and 67, and `0.814319` occurs exactly once
in the file. The section also contains `243.138`, `0.593803` and
`the app default (lane B)`.

### Live board and guard output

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

## Negative fixtures

`tests/testthat/test-blup-board-claims.R` keeps the existing positive case and
four drift fixtures, and adds two lane-B drift fixtures (a copy of the live
`ROADMAP.md` in a temp directory plus one mutation):

- remove `0.814319` from the model section (`lane B quotes: 2 of 3`);
- remove the phrase `app default` from the model section
  (`lane B app default: missing`).

Both fixture cases assert exit 1 and that the missing token is named. The same
mutations run directly against the guard:

```console
$ d=$(mktemp -d); cp ROADMAP.md "$d/ROADMAP.md"
$ sed -i 's/0\.814319/the entry-mean H2/' "$d/ROADMAP.md"
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_board_claims.R "$d"
file: /tmp/tmp.pVG0IjNaGs/ROADMAP.md
blup model sections: 1
model decision lines: 0
stale 0.909 sections: 0
model quotes: 2 of 2
lane B quotes: 2 of 3
lane B app default: present
Error: missing token(s) in the BLUP model section: 0.814319
Execution halted
$ echo $?
1
```

```console
$ d=$(mktemp -d); cp ROADMAP.md "$d/ROADMAP.md"
$ sed -i 's/app default/spatial lane/' "$d/ROADMAP.md"
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_board_claims.R "$d"
file: /tmp/tmp.SXYvFxxhfa/ROADMAP.md
blup model sections: 1
model decision lines: 0
stale 0.909 sections: 0
model quotes: 2 of 2
lane B quotes: 3 of 3
lane B app default: missing
Error: missing token(s) in the BLUP model section: app default
Execution halted
$ echo $?
1
```

The test file run is green:

```console
$ /opt/R-4.6.1/bin/Rscript tests/testthat/test-blup-board-claims.R
Test passed with 7 successes
Test passed with 3 successes
Test passed with 2 successes
Test passed with 2 successes
Test passed with 2 successes
Test passed with 4 successes
Test passed with 4 successes
$ echo $?
0
```

That is 24 assertions: 7 in the positive case, 4 in the lane-B number drift,
4 in the lane-B label drift, and 9 in the four pre-existing negative cases.

## Gate

`tests/testthat.R` already runs the guard before `test_dir()`; only the
comment changed to name the lane-B rule, so the wiring is unchanged.

```console
$ /opt/R-4.6.1/bin/Rscript tests/testthat.R
...
[ FAIL 0 | WARN 1 | SKIP 0 | PASS 520 ]
$ echo $?
0
```

The single warning is pre-existing and unrelated to this row.

## Files and scope

```console
$ git diff --stat
 scripts/verify_blup_board_claims.R      | 31 +++++++++++++++++++++++++++---
 tests/testthat.R                        |  3 ++-
 tests/testthat/test-blup-board-claims.R | 34 +++++++++++++++++++++++++++++++++
 3 files changed, 64 insertions(+), 4 deletions(-)
```

Plus this artefact, which is untracked until the commit:

- `scripts/verify_blup_board_claims.R` — rules (e) and (f), named-token error.
- `tests/testthat/test-blup-board-claims.R` — two lane-B negative fixtures.
- `tests/testthat.R` — comment only; the guard was already wired.
- `docs/metrics/sf-blup-default-lane-claim-guard-2026-12-10.md` (this record).

`ROADMAP.md` is untouched. `grep -c '^## ' ROADMAP.md` is `49`, the same as the
base commit `a02fb09`; no heading was added.

## Environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1
  (2026-06-24)`, matching `renv.lock` `R.Version` 4.6.1 and the repo check-script
  pin.
- Packages: `testthat` 3.3.2 — already declared in `renv.lock`; no package was
  added or changed.
- Model lane: deterministic statistics; no LLM and no LAYA service.

## Limit

The guard is a documentation check only. It does not read R source, so it
cannot and does not verify that
`shiny/app/module_blup_ranking.R` still defaults `apply_spatial` to `TRUE`.
Keeping that code default is outside this board guard; a separate source check
would be needed if that coupling is wanted.

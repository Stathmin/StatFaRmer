# F-SF-BLUP-DEFAULT-LANE-CLAIM-GUARD-01-LIMIT — the guard cannot see the `apply_spatial` default

Date: 2026-12-10. Branch:
`docs/f-sf-blup-default-lane-claim-guard-01-limit` (from `origin/main`
`6eaae32`). Task: `F-SF-BLUP-DEFAULT-LANE-CLAIM-GUARD-01-LIMIT`. Owner:
documentation worker.

## Finding

`scripts/verify_blup_board_claims.R` guards `ROADMAP.md`: it keeps one BLUP
model section, no reopened model decision, no unlabelled superseded H2, and
both lanes quoted with the spatial-on lane labelled `app default`. It never
reads source code. So a change to
`shiny/app/module_blup_ranking.R:65` that flips the shipped default away from
`value = TRUE` leaves the board green while the app stops matching the lane the
board calls the default. This row records that limit and measures it; no code
changed.

## The default the guard does not read

```console
$ sed -n 65p shiny/app/module_blup_ranking.R
          checkboxInput(ns("apply_spatial"), "Spatial residualize (per-table X/Y)", value = TRUE)
$ for p in module_blup_ranking apply_spatial "value = TRUE"; do printf '%s: ' "$p"; grep -c "$p" scripts/verify_blup_board_claims.R || true; done
module_blup_ranking: 0
apply_spatial: 0
value = TRUE: 0
```

The guard's only file read is `ROADMAP.md` (`readLines(file.path(root,
"ROADMAP.md"))`). It accepts a root directory, but that directory only has to
hold the board.

Per `F-SF-BLUP-MODEL-IDENT-01`, the two lanes are:

| `apply_spatial` | lane | cultivar+batch | plot `h2` | entry-mean `h2_entry` |
|---|---|---|---|---|
| `TRUE` (line 65, app default) | B | 243.138 | 0.593803 | 0.814319 |
| `FALSE` | A | 851.013 | 0.820504 | 0.932035 |

A flip moves the shipped numbers from lane B to lane A. Nothing in the guard
connects the two.

## Measured blind spot

The probe copies the board, the guard and the module into `/tmp`, runs the
guard, flips line 65, and runs it again:

```console
$ mkdir -p /tmp/opencode/blup-limit/repo/{scripts,shiny/app}
$ cp ROADMAP.md /tmp/opencode/blup-limit/repo/
$ cp scripts/verify_blup_board_claims.R /tmp/opencode/blup-limit/repo/scripts/
$ cp shiny/app/module_blup_ranking.R /tmp/opencode/blup-limit/repo/shiny/app/
$ cd /tmp/opencode/blup-limit/repo
$ sed -n 65p shiny/app/module_blup_ranking.R
          checkboxInput(ns("apply_spatial"), "Spatial residualize (per-table X/Y)", value = TRUE)
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_board_claims.R
file: /tmp/opencode/blup-limit/repo/ROADMAP.md
blup model sections: 1
model decision lines: 0
stale 0.909 sections: 0
model quotes: 2 of 2
lane B quotes: 3 of 3
lane B app default: present
$ echo $?
0
$ sed -i '65s/value = TRUE/value = FALSE/' shiny/app/module_blup_ranking.R
$ sed -n 65p shiny/app/module_blup_ranking.R
          checkboxInput(ns("apply_spatial"), "Spatial residualize (per-table X/Y)", value = FALSE)
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_board_claims.R
file: /tmp/opencode/blup-limit/repo/ROADMAP.md
blup model sections: 1
model decision lines: 0
stale 0.909 sections: 0
model quotes: 2 of 2
lane B quotes: 3 of 3
lane B app default: present
$ echo $?
0
```

Identical output and exit 0 before and after the flip. The guard cannot tell
the difference, because the source file is not one of its inputs.

## Scope of the limit

- This is not a guard defect. `SF-BLUP-BOARD-CLAIM-GUARD` and
  `SF-BLUP-DEFAULT-LANE-CLAIM-GUARD` scoped the check to the board on purpose:
  they stop prose drift, so a later row cannot delete the lane-B quote or its
  `app default` label.
- A source flip is a different failure mode. It preserves every board token
  and changes the meaning of them, so a text check cannot see it.
- A direct regression test at the module level would also not catch it: a test
  that reads the same default it asserts on passes on both values. The check
  has to compare two independent facts — the module default and the board's
  `app default` lane — or fail.
- The minimal follow-up is one source check: parse `apply_spatial`'s default
  from `shiny/app/module_blup_ranking.R` and require `TRUE` while the board
  section labelled `app default` quotes lane B. `test-blup-board-claims.R`
  could then add a flipped-default fixture that must exit 1. That is a
  separate row and is not implemented here.

## Environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` (R 4.6.1), the repo pin.
- Packages: base R and `testthat` 3.3.2 already in `renv.lock`; nothing added.
- Model lane: deterministic statistics; no LLM and no LAYA service.

## Files

- `ROADMAP.md` — the `F-SF-BLUP-DEFAULT-LANE-CLAIM-GUARD-01-LIMIT` section.
- `docs/metrics/f-sf-blup-default-lane-claim-guard-01-limit-2026-12-10.md`
  (this record).
- No code change: the guard, the test file and the module are unchanged.

## Residual risk

- Until a source check exists, the guard's `lane B app default: present` line
  means "the board says so", not "the app does so". A report must not restate
  it as a code fact.
- The flip also changes which entry-mean H2 the app reports (0.814319 to
  0.932035 for this screen), so the board's lane-B numbers silently become the
  wrong lane in a shipped app. No gate step detects that.

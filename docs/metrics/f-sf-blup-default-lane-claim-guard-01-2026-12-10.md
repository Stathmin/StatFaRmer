# F-SF-BLUP-DEFAULT-LANE-CLAIM-GUARD-01 — the board guard pins the shipped spatial-on lane B, not only lane A

Date: 2026-12-10. Branch: `docs/f-sf-blup-default-lane-claim-guard-01` (from
`origin/main` `ced6aac`, the merge of `chore/blup-default-lane-claim-guard` into
`main`). Task: `F-SF-BLUP-DEFAULT-LANE-CLAIM-GUARD-01`. Owner: documentation
worker.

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

The guard extension landed at `569a6e3`
(`docs(blup): pin the shipped spatial-on lane in the board guard`), merged into
`main` as `ced6aac`. This row adds the board section and this record; it does
not duplicate the script.

## What the guard checks

`scripts/verify_blup_board_claims.R` keeps rules (a)–(d) and adds rule (e),
with (f) being the existing two-number quote rule kept intact:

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

## Live board and guard output

The new `F-SF-BLUP-DEFAULT-LANE-CLAIM-GUARD-01` section is section 1; the model
section is section 2. Lane B stays inside the model section:

```console
$ grep -n '^## ' ROADMAP.md | sed -n '1,3p'
6:## F-SF-BLUP-DEFAULT-LANE-CLAIM-GUARD-01 — the board guard pins the shipped spatial-on lane B, not only lane A (2026-12-10)
46:## F-SF-BLUP-MODEL-IDENT-01 — the shipped BLUP model no longer aliases genotype with table (2026-12-10)
107:## F-SF-BLUP-DR-ROW-STALE-1 — the "28 sections" acceptance is base-relative, measured on three trees (2026-12-10)
$ sed -n '46,106p' ROADMAP.md | grep -c '0.814319'
1
```

Line 86 (`0.814319`, `h2_entry`) lies between heading lines 46 and 107 and is
the only occurrence inside the model section (the new guard section above it
also quotes the number, which the rule does not read). The model section also
contains `243.138`, `0.593803` and `the app default (lane B)`.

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

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
file: /root/development/StatFaRmer/ROADMAP.md
sections: 50
uniform: 50
nonuniform: 0
Правка : 50
Проверка : 50
Блокер : 50
Следствие : 50
$ echo $?
0
```

## Negative fixtures

`tests/testthat/test-blup-board-claims.R` keeps the existing positive case and
four drift fixtures, and adds two lane-B drift fixtures (a copy of the live
`ROADMAP.md` in a temp directory plus one mutation). The same mutations run
directly against the guard:

```console
$ d=/tmp/opencode/laneB-num; cp ROADMAP.md "$d/ROADMAP.md"
$ sed -i 's/0\.814319/the entry-mean H2/' "$d/ROADMAP.md"
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_board_claims.R "$d"
file: /tmp/opencode/laneB-num/ROADMAP.md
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
$ d=/tmp/opencode/laneB-label; cp ROADMAP.md "$d/ROADMAP.md"
$ sed -i 's/app default/spatial lane/' "$d/ROADMAP.md"
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_board_claims.R "$d"
file: /tmp/opencode/laneB-label/ROADMAP.md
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

Targeted tests (only the files this change touches):

```console
$ /opt/R-4.6.1/bin/Rscript -e 'library(testthat); test_file("tests/testthat/test-blup-board-claims.R"); test_file("tests/testthat/test-roadmap-fields.R")'
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 24 ]
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 5 ]
$ echo $?
0
```

That is 24 assertions in the board-claim test (7 positive, 4 lane-B number
drift, 4 lane-B label drift, 9 in the four pre-existing negative cases) and 5
in the roadmap-field test.

## Files and scope

- `ROADMAP.md` — one new section, `##` count `49 → 50`; four-field taxonomy
  intact (`nonuniform: 0`).
- `scripts/verify_blup_board_claims.R` — rules (e) and (f), named-token error
  (already on `main` at `569a6e3`; unchanged here).
- `tests/testthat/test-blup-board-claims.R` — two lane-B negative fixtures
  (already on `main` at `569a6e3`; unchanged here).
- `docs/metrics/f-sf-blup-default-lane-claim-guard-01-2026-12-10.md` (this
  record).

```console
$ git diff --stat
 ROADMAP.md | 40 ++++++++++++++++++++++++++++++++++++++++
 1 file changed, 40 insertions(+)
```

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

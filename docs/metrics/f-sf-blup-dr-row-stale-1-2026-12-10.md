# F-SF-BLUP-DR-ROW-STALE-1 — the "28 sections" acceptance against the current main (2026-12-10)

## Finding

`SF-BLUP-DR-ROW`'s acceptance read
`grep -c '^## ' ROADMAP.md` = 28. That was true when the row was written and
true on the tree it was measured on, `91b5bd5` (`merge:
chore/roadmap-field-taxonomy into main (steward)`). It stopped being true as
soon as the merge train towards `60bc3a2` (`merge: docs/f-adr-backfill-2 into
main (steward)`) landed, because that train added 19 more rows. On
`origin/main` at this task (`859509f`) the same command returns 47, so a reader
of the row on `main` reads a false number.

The count is tree-relative. It can only be quoted against a named commit, or
replaced by a shape check. This record measures the count on every tree in the
merge chain and anchors the row's sentence to its base commit.

Branch: `docs/f-sf-blup-dr-row-stale-1`, forked from `origin/main` at
`859509f`. Task: `F-SF-BLUP-DR-ROW-STALE-1`. Owner: documentation worker.

## Trees measured

Command, run in `/root/development/StatFaRmer` for each commit:

```
git show <commit>:ROADMAP.md | grep -c '^## '
```

| Tree | Commit | Sections |
|---|---|---|
| `SF-BLUP-DR-ROW`'s base (local main when that row was measured) | `91b5bd5` | 28 |
| last tree before `docs/f-adr-backfill-2` merged | `60bc3a2` | 47 |
| `origin/main` at this task | `859509f` | 47 |
| this branch before the new row | `f1bc38c^` (= `859509f`) | 47 |
| this branch after the new row | `f1bc38c` | 48 |

The +19 sections between `91b5bd5` and `60bc3a2` came from the 23 first-parent
merges in that range, in this order: 9 BLUP/soy/convergence rows (28 → 37),
7 `F-ROADMAP-FIELD-TAXONOMY-DUP*` rows (37 → 44), then the exit-code and
ADR-backfill rows (44 → 47). `grep -c '^## ' ROADMAP.md` on each merge tip in
`git rev-list --first-parent --reverse 91b5bd5..60bc3a2` moves 29, 30, 31, …,
47 with no gap and no decrease.

## Merge-order decision

The steward question the finding raised — merge the stale-row fix before or
after the ADR-backfill rows — is already answered by history: `859509f` has
parents `60bc3a2` and `3c8f0c6`, so `docs/sf-blup-dr-row-stale` was merged
**after** the ADR-backfill rows. The branch content therefore sits on `main`
on top of 47 pre-existing sections, and the 28 in the row cannot be recovered
by reordering. The row text is the thing to fix, not the merge order.

## Change

`ROADMAP.md` only, in two edits:

1. `SF-BLUP-DR-ROW`'s trailing acceptance now reads: on the row's base tree
   `91b5bd5`, `grep -c '^## ' ROADMAP.md` = 28; the count is tree-relative,
   not an invariant — `origin/main` `859509f` carries 47. The rest of the
   sentence (four field labels; full-suite final line quoted) is unchanged.
2. New section `F-SF-BLUP-DR-ROW-STALE-1` at the top of the board, with the
   four board fields and its own acceptance paragraph and this artifact path.

No R source, test, fixture, dependency or lockfile changed. The row's
historical 28 stays quoted; only its scope is named.

## Environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` →
  `Rscript (R) version 4.6.1 (2026-06-24)`, matching the repo pin:
  `renv.lock` `R.Version` = `4.6.1` (line 3) and the check scripts use
  `/opt/R-4.6.1/bin/Rscript`.
- No package was added or changed; `renv.lock` is untouched, so there is no
  new version to pin.
- Deterministic documentation check only; no LLM and no LAYA service.

## Run record

Guard over the edited board:

```
cd /root/development/StatFaRmer
/opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
```

Exit `0`, verbatim:

```
file: /root/development/StatFaRmer/ROADMAP.md
sections: 48
uniform: 48
nonuniform: 0
Правка : 48
Проверка : 48
Блокер : 48
Следствие : 48
```

Targeted test for the touched surface (the board-field guard and its negative
fixture):

```
/opt/R-4.6.1/bin/Rscript -e 'suppressMessages(library(testthat));
r <- as.data.frame(test_file("tests/testthat/test-roadmap-fields.R",
                             reporter = "silent"));
cat("pass", sum(r$passed), "fail", sum(r$failed),
    "skip", sum(r$skipped), "warn", sum(r$warning), "\n")'
```

Result: `pass 5 fail 0 skip 0 warn 0`.

Full gate / `R CMD check` / `ci_gate` were not run: out of scope for a
documentation-only diff, and not this worker's step.

## Acceptance checks

| Check | Result |
|---|---|
| `git show 91b5bd5:ROADMAP.md \| grep -c '^## '` | 28 |
| `git show 60bc3a2:ROADMAP.md \| grep -c '^## '` | 47 |
| `git show 859509f:ROADMAP.md \| grep -c '^## '` | 47 |
| `grep -c '^## ' ROADMAP.md` on this branch | 48 (47 + this row) |
| `grep -c '= 28' ROADMAP.md` | 3, all naming `91b5bd5` as the base |
| `grep -c '= 28'` in `SF-BLUP-DR-ROW` without a base commit | 0 |
| `scripts/verify_roadmap_fields.R` | `sections: 48`, `nonuniform: 0`, exit 0 |
| `test_file("tests/testthat/test-roadmap-fields.R")` | 5 pass, 0 fail |

## Diff

`git diff --stat 859509f..HEAD` touches `ROADMAP.md` and this file only.

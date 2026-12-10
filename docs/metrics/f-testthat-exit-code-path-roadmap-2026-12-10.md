# F-TESTTHAT-EXIT-CODE-PATH-ROADMAP — the roadmap section rule contradicts the pinned 45/45 guard

Date: 2026-12-10. Branch: `chore/f-testthat-exit-code-path-roadmap` (from
`origin/main`, `652032a`). Task: `F-TESTTHAT-EXIT-CODE-PATH-ROADMAP`. Owner:
roadmap worker.

## Finding

The dispatch rule says "Add the roadmap section first, then the artefact." For
this finding the roadmap section already exists on `main`: `ROADMAP.md:6`
`## TESTTHAT-EXIT-CODE — ...`, added by `578fe30` and reworded by `192fb93`.
That row already names both measurement paths, so a new `## ` section would add
no fact and would move the board from 45 to 46 sections — the exact guard value
the acceptance pins at 45/45.

This artefact records the measurement and the decision: no new section was
added. The deliverable is this record only; `ROADMAP.md` is not edited.

## Run environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1
  (2026-06-24)`. Matches the repo pin (`renv.lock` `R.Version.Version` =
  `4.6.1`; the check scripts call the same absolute path). Bare `Rscript` was
  not used.
- No package was installed, added or pinned; `renv.lock` and `DESCRIPTION` are
  untouched. Every check below uses base R, `testthat` from the pinned library,
  and git.
- Model lane: deterministic docs and git inspection only; no LLM, no LAYA.

## Measurement

### 1. The board is at 45 sections on main

```console
$ git show 4b064d5:ROADMAP.md | grep -c '^## '
45
$ git show 1e05390:ROADMAP.md | grep -c '^## '
45
$ git show 652032a:ROADMAP.md | grep -c '^## '
45
$ grep -c '^## ' ROADMAP.md
45
```

`4b064d5` is the merge named by the finding, `1e05390` its next merge and
`652032a` the current `origin/main` this branch starts from. The count is 45 at
every point.

### 2. The section and both paths already exist

```console
$ grep -n '^## TESTTHAT-EXIT-CODE ' ROADMAP.md
6:## TESTTHAT-EXIT-CODE — the red-suite exit code is already fixed; measured per case (2026-12-10)

$ grep -n 'docs/metrics/testthat-exit-code\|docs/metrics/f-testthat-exit-code' ROADMAP.md
20:  `docs/metrics/testthat-exit-code-2026-12-10.md`, which is a symlink to the
21:  `f-` name `docs/metrics/f-testthat-exit-code-2026-12-10.md` (one measurement,
33:  `testthat-exit-code-2026-12-10.md` is the 120000 symlink and
34:  `f-testthat-exit-code-2026-12-10.md` its target.
```

The row's `Правка` (lines 19-24) names the task path
`docs/metrics/testthat-exit-code-2026-12-10.md` and its `f-` target; its
`Проверка` (lines 31-34) repeats both names as the measured evidence. A new
section would duplicate these facts.

### 3. Counterfactual: a new section moves the guard to 46/46

A synthetic fourth row was appended to a temp copy of the current `ROADMAP.md`
(`/tmp/opencode/ftestthat-roadmap/ROADMAP.md`) with the four required labels:

```console
$ cd /tmp/opencode/ftestthat-roadmap
$ /opt/R-4.6.1/bin/Rscript /root/development/StatFaRmer/scripts/verify_roadmap_fields.R
sections: 46
uniform: 46
nonuniform: 0
Правка : 46
Проверка : 46
Блокер : 46
Следствие : 46
exit 0
```

The guard itself is count-agnostic: it checks the four-field taxonomy, not the
number 45. The 45 value is the acceptance pin, so 46/46 would break the stated
acceptance even while `verify_roadmap_fields.R` exits 0. This is why no section
was added.

### 4. Guard on the branch tree

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
file: /root/development/StatFaRmer/ROADMAP.md
sections: 45
uniform: 45
nonuniform: 0
Правка : 45
Проверка : 45
Блокер : 45
Следствие : 45
exit 0
```

### 5. Targeted test

```console
$ /opt/R-4.6.1/bin/Rscript -e "testthat::test_file('tests/testthat/test-roadmap-fields.R')"
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 5 ]
exit 0
```

Only the affected guard test was run; the full gate / `R CMD check` is the
steward's step.

### 6. The deliverable is the only change

```console
$ git cat-file -e origin/main:docs/metrics/f-testthat-exit-code-path-roadmap-2026-12-10.md
fatal: path 'docs/metrics/f-testthat-exit-code-path-roadmap-2026-12-10.md' does not exist in 'origin/main'
exit 128
$ git diff --name-status origin/main
A	docs/metrics/f-testthat-exit-code-path-roadmap-2026-12-10.md
```

Before this branch the artefact did not exist; after it, the branch adds one
new file and leaves `ROADMAP.md`, the guard, the tests and every other path
untouched.

## Decision

- No `## ` section was added for `F-TESTTHAT-EXIT-CODE-PATH-ROADMAP`: the
  merged `TESTTHAT-EXIT-CODE` row at `ROADMAP.md:6` is that section and already
  carries both cited paths.
- The 45/45 pin is preserved; the counterfactual in section 3 shows why the
  dispatch rule could not be followed literally.
- This artefact is the deliverable of record for the task.

## Blocker

None.

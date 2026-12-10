# F-ROADMAP-FIELD-TAXONOMY-DUP-1-GUARD-1 — the field guard now runs in the gate

Date: 2026-12-10. Branch: `chore/f-roadmap-field-taxonomy-dup-1-guard-1`
(from `origin/main` `4d21bb1`). Task:
`F-ROADMAP-FIELD-TAXONOMY-DUP-1-GUARD-1`. Owner: roadmap worker.

## Finding

`F-ROADMAP-FIELD-TAXONOMY-DUP-1-GUARD` (`a5ba00a`) measured that
`scripts/verify_roadmap_fields.R` correctly exits 1 on a drifted `ROADMAP.md`,
but that no executable path called it: the gate `tests/testthat.R` runs
`test_dir("tests/testthat")`, and neither it, the 14 test files nor
`scripts/reproduce.R` referenced the guard. That run closed as a named blocker
and named the follow-up: add the check to the gate and keep a negative fixture.

This run closes the follow-up. The guard is unchanged; the wiring is a test in
the directory the gate already runs, so `tests/testthat.R` now fails when a
section drops or renames one of the four field labels.

## Run environment

```console
$ /opt/R-4.6.1/bin/Rscript --version
Rscript (R) version 4.6.1 (2026-06-24)
```

`renv.lock` pins the same R 4.6.1, so the interpreter matches. The test uses
base R only (`system2`, `tempfile`, `writeLines`); no package was added or
changed and `renv.lock` is untouched. Model lane: deterministic statistics, no
LLM and no LAYA service.

## Change

`tests/testthat/test-roadmap-fields.R` adds two tests, and
`tests/testthat.R` already runs every file in that directory:

1. Run `scripts/verify_roadmap_fields.R` with the repo root as the working
   directory; expect exit 0 and `nonuniform: 0`.
2. Build a negative fixture from the live `ROADMAP.md`: rename the first
   top-level `Блокер` bullet to `Blocker` in a temp directory, run the guard
   there, and expect exit 1 and `nonuniform: 1`.

The fixture is generated from the current board rather than committed as a
stale copy, so it follows the live labels. The guard is invoked through
`file.path(R.home("bin"), "Rscript")`, so the test uses the interpreter that
runs the suite instead of a hard-coded path.

## Measurement 1 — the gate now calls the guard

`tests/testthat.R` is unchanged and still runs `test_dir("tests/testthat")`;
the new file lives in that directory, so the gate includes it. Targeted run of
the gate's own path, filtered to the new file:

```console
$ /opt/R-4.6.1/bin/Rscript -e \
    'r <- testthat::test_dir("tests/testthat", filter = "roadmap-fields", reporter = "progress");
     o <- as.data.frame(r); cat("failed=", sum(o$failed), "error=", any(o$error), "\n")'
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 5 ]
failed= 0 error= FALSE
# exit 0
```

Direct test-file run:

```console
$ /opt/R-4.6.1/bin/Rscript -e \
    "testthat::test_file('tests/testthat/test-roadmap-fields.R')"
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 5 ]
# exit 0
```

The reference is now inside an executable path:

```console
$ grep -rn verify_roadmap_fields tests/testthat.R tests/testthat scripts/reproduce.R
tests/testthat/test-roadmap-fields.R:7:  script <- file.path(sf_repo_root(), "scripts", "verify_roadmap_fields.R")
```

## Measurement 2 — the guard still detects drift

Guard on base `origin/main` `4d21bb1`, run in a temp directory holding that
commit's `ROADMAP.md`:

```console
$ /opt/R-4.6.1/bin/Rscript /root/development/StatFaRmer/scripts/verify_roadmap_fields.R
file: /tmp/opencode/dup1guard1/base/ROADMAP.md
sections: 39
uniform: 39
nonuniform: 0
Правка : 39
Проверка : 39
Блокер : 39
Следствие : 39
# exit 0
```

Guard on this branch, after the new ROADMAP row:

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
file: /root/development/StatFaRmer/ROADMAP.md
sections: 40
uniform: 40
nonuniform: 0
Правка : 40
Проверка : 40
Блокер : 40
Следствие : 40
# exit 0
```

Negative copy of this branch's board with the first `Блокер` renamed
`Blocker`:

```console
$ sed '0,/^- \*\*Блокер\.\*\*/s//- **Blocker.**/' ROADMAP.md \
    > /tmp/opencode/dup1guard1/drift/ROADMAP.md
$ cd /tmp/opencode/dup1guard1/drift && /opt/R-4.6.1/bin/Rscript \
    /root/development/StatFaRmer/scripts/verify_roadmap_fields.R
file: /tmp/opencode/dup1guard1/drift/ROADMAP.md
sections: 40
uniform: 39
nonuniform: 1
Правка : 40
Проверка : 40
Блокер : 39
Следствие : 40
                                section                            labels
 F-ROADMAP-FIELD-TAXONOMY-DUP-1-GUARD-1 Правка,Проверка,Blocker,Следствие
Error: all(uniform) is not TRUE
Execution halted
# exit 1
```

## Measurement 3 — the gate fails on the drifted board

Sandbox holding the drifted `ROADMAP.md`, the real `scripts/` and the real
`tests/testthat/` helper and test file, run the way `tests/testthat.R` runs the
gate:

```console
$ cd /tmp/opencode/dup1guard1/sandbox && /opt/R-4.6.1/bin/Rscript -e \
    'r <- testthat::test_dir("tests/testthat", reporter = "progress");
     o <- as.data.frame(r); if (sum(o$failed) > 0 || any(o$error)) quit(save = "no", status = 1)'
Failure ('test-roadmap-fields.R:18:3'): ROADMAP.md keeps the four-field taxonomy
Expected `any(trimws(res$output) == "nonuniform: 0")` to be TRUE.
[ FAIL 3 | WARN 0 | SKIP 0 | PASS 2 ]
Error:
! Test failures.
Execution halted
# gate-like exit 1
```

The positive assertion fails against the drifted board, so the gate stops. The
sandbox also fails the negative assertion because its board already has one
drift; the fixture then renames the next `Блокер` and the guard reports two.
On an intact board both tests pass, as Measurement 1 shows.

## Not changed

- `scripts/verify_roadmap_fields.R` is untouched; it already fails on drift.
- No R source, CI workflow, config or dependency. `renv.lock` untouched.
- This branch adds one ROADMAP row, one test file and this artefact.

## Risk

- The gate check spawns one `Rscript` per suite run; it is a few hundred
  milliseconds and needs no network.
- The test asserts an exact `nonuniform: 1` on the generated fixture. If a
  future board contains no `Блокер` bullet at all, the test fails on
  `expect_false(is.na(i))` instead of passing silently, which is the intended
  loud failure.

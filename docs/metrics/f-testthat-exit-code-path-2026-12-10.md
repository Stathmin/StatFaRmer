# F-TESTTHAT-EXIT-CODE-PATH — the task-named exit-code artefact was missing on main

Date: 2026-12-10. Branch: `chore/f-testthat-exit-code-path` (from `origin/main`,
`1e05390`). Task: `F-TESTTHAT-EXIT-CODE-PATH`. Owner: environment worker.

## Finding

Orchestrator finding from `TESTTHAT-EXIT-CODE`: `c4d6e76` renamed
`docs/metrics/testthat-exit-code-2026-12-10.md` to
`docs/metrics/f-testthat-exit-code-2026-12-10.md` for naming consistency, but
the task names the non-`f-` path as the artefact. A reviewer opening the task
path found nothing, and `ROADMAP.md` cited only the `f-` name.

The fix is already merged on `main` as `192fb93`
(`docs(metrics): restore the task-named exit-code artefact path`): the task path
is a 120000 symlink whose target is the real 100644 measurement file, so both
names resolve to one measurement. This task records the before/after state and
the commands that prove it; it changes no path.

## Run environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1
  (2026-06-24)`; matches the repo pin (`renv.lock` `R.Version.Version` =
  `4.6.1`, check scripts call the same absolute path).
- No package was added, changed or pinned; the checks use git and base R.
- Model lane: deterministic docs and git inspection only; no LLM, no LAYA.

## Measurement

### Before: the task path did not exist on main

```console
$ git cat-file -e 4b064d5:docs/metrics/testthat-exit-code-2026-12-10.md; echo $?
fatal: path 'docs/metrics/testthat-exit-code-2026-12-10.md' exists on disk, but not in '4b064d5'
128

$ git ls-tree 4b064d5 docs/metrics/ | grep -i testthat
100644 blob 15c4d45ec996132c02634f2f760100751cedffb5	docs/metrics/f-testthat-exit-code-2026-12-10.md
```

`4b064d5` is the merge immediately before the fix. Only the `f-` name was
tracked, so `open docs/metrics/testthat-exit-code-2026-12-10.md` failed on
`main` even though the task named that path.

### After: both names, one 100644 file

```console
$ git ls-tree 192fb93 docs/metrics/ | grep -i testthat
100644 blob ba4ae90f9447d98f0dbe6ef98cc5d9ba99d54561	docs/metrics/f-testthat-exit-code-2026-12-10.md
120000 blob 0e0c5e8cfa98f626cbc4e8fbb6e9fddda9e41e55	docs/metrics/testthat-exit-code-2026-12-10.md

$ git cat-file -p 0e0c5e8cfa98f626cbc4e8fbb6e9fddda9e41e55
f-testthat-exit-code-2026-12-10.md

$ readlink docs/metrics/testthat-exit-code-2026-12-10.md
f-testthat-exit-code-2026-12-10.md

$ head -1 docs/metrics/testthat-exit-code-2026-12-10.md
# TESTTHAT-EXIT-CODE — the suite entrypoint fails a red suite (measured 2026-12-10)
$ head -1 docs/metrics/f-testthat-exit-code-2026-12-10.md
# TESTTHAT-EXIT-CODE — the suite entrypoint fails a red suite (measured 2026-12-10)

$ md5sum docs/metrics/testthat-exit-code-2026-12-10.md \
         docs/metrics/f-testthat-exit-code-2026-12-10.md
b2d73f201366a6dbf9d70d240aa164bf  docs/metrics/testthat-exit-code-2026-12-10.md
b2d73f201366a6dbf9d70d240aa164bf  docs/metrics/f-testthat-exit-code-2026-12-10.md
```

The symlink blob's content is the target name itself; the target is the 100644
measurement file, so the task path is an alias and not a second copy. Both names
share head line and md5, so they resolve to one measurement.

### What the fix commit changed

```console
$ git diff --name-status 4b064d5 192fb93
M	ROADMAP.md
M	docs/metrics/f-testthat-exit-code-2026-12-10.md
A	docs/metrics/testthat-exit-code-2026-12-10.md
```

One added 120000 symlink plus the ROADMAP wording that now names both paths
(`ROADMAP.md` §`TESTTHAT-EXIT-CODE`, `Правка` and `Проверка`). The measurement
itself (`fail` / `error` / `green` exits 1 / 1 / 0) is unchanged; only the
citation path was restored.

## Roadmap

The roadmap section for this finding already exists on `main`:
`ROADMAP.md` line 6, `## TESTTHAT-EXIT-CODE — the red-suite exit code is
already fixed; measured per case (2026-12-10)`, and it already names both paths
(`docs/metrics/testthat-exit-code-2026-12-10.md` as the 120000 symlink,
`f-testthat-exit-code-2026-12-10.md` as its 100644 target). No new section was
added: the acceptance pins the field guard at 45/45, and a new `## ` section
would make it 46/46. This artefact is the only new file.

## Guard

On `origin/main` `1e05390` and again on this branch after the artefact was added
(the artefact is docs-only and does not touch `ROADMAP.md`):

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

$ /opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-roadmap-fields.R")'
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 5 ]
```

## Acceptance

- The task path exists and resolves to the real file: measured, `git cat-file
  -e` fails on `4b064d5` and `readlink` on `main` prints
  `f-testthat-exit-code-2026-12-10.md`.
- Both names resolve to one measurement: equal head line and md5
  `b2d73f201366a6dbf9d70d240aa164bf`.
- `ROADMAP.md` names both: measured, §`TESTTHAT-EXIT-CODE` `Правка` cites the
  symlink and `Проверка` cites the target.
- Field guard 45/45 exit 0 and `test-roadmap-fields.R` 5/5, unchanged from
  `main`.

## Not changed

- No rename, no symlink retarget, no path edit: the fix's 120000 link and its
  100644 target stay exactly as merged in `192fb93`.
- No R source, test, script, config or `renv.lock` change.
- No `ROADMAP.md` edit: adding a section would break the 45/45 acceptance, and
  the existing row already carries the two-name statement.

## Risk

The `f-`/non-`f-` duplication is deliberate: one measurement, two names. A
reader who only trusts `git ls-tree` sees two entries and may think there are
two files; `git cat-file -p` on the 120000 blob and the equal md5 settle it.

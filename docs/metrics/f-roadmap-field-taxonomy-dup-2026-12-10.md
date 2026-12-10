# F-ROADMAP-FIELD-TAXONOMY-DUP — the queue's second taxonomy task is the merged one

Date: 2026-12-10. Branch: `chore/f-roadmap-field-taxonomy-dup` (from
`origin/main` `6339394`). Task: `F-ROADMAP-FIELD-TAXONOMY-DUP`. Owner: roadmap
worker.

## Finding

The queue lists `F-ROADMAP-FIELD-TAXONOMY` with the same finding and the same
claimed fix that `646a54b` already ships and that the steward merged as
`74224ea`. The merged run is closed as `done` / acceptance met, and the review
of it already flags the duplicate at P2. A second run of the rewrite would add
a second artefact for one measurement, so this task does not repeat it.

What *was* missing is a check that the merged taxonomy still holds after the
rows added since. That is what this run measures.

Duplicate evidence, reproduced on `origin/main` `6339394`:

```console
$ git log --oneline origin/main -3
6339394 merge: f-sf-blup-soy325-03 into main (steward)
d86b12e docs(metrics): measure the plot-basis vs entry-mean H2 on soy-325
d980fcc docs(roadmap): add F-SF-BLUP-SOY325-03 h2-basis row + check script

$ git merge-base --is-ancestor 646a54b origin/main && echo ancestor: exit 0
ancestor: exit 0

$ git show --stat --format='%h %s' 74224ea | head -6
74224ea merge: chore/roadmap-field-taxonomy into main (steward)

 ROADMAP.md                                        | 483 +++++++++++++---------
 docs/metrics/roadmap-field-taxonomy-2026-12-10.md | 146 +++++++
 2 files changed, 424 insertions(+), 205 deletions(-)
```

The only commit that touched the merged artefact after the merge is the path
rename, and it changes no measurement:

```console
$ git show --numstat --format='' 65647fc
1       1       ROADMAP.md
146     0       docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md
1       146     docs/metrics/roadmap-field-taxonomy-2026-12-10.md
```

`65647fc` copies the 146 artefact lines to an `f-` prefixed name and replaces
the old path with a symlink to it:

```console
$ ls -l docs/metrics/roadmap-field-taxonomy-2026-12-10.md
... docs/metrics/roadmap-field-taxonomy-2026-12-10.md -> f-roadmap-field-taxonomy-2026-12-10.md
```

So both cited paths resolve to one file, and the file content is the same
measurement (`4/27 -> 27/27`, `28/28`) that the merged task recorded.

## Run environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1
  (2026-06-24)`. Matches the repo pin (`renv.lock` `R.Version` = `4.6.1`; the
  check scripts use the same absolute path).
- No package was added or changed; `renv.lock` is untouched. The check is base
  R, no package.

## Measurement

Field check: split `ROADMAP.md` on `^## `, collect the top-level bullet labels
of each section, compare with the four board labels in order. The same script
now ships as `scripts/verify_roadmap_fields.R`, so the numbers are one command:

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
```

Three trees, same check:

| Tree | Commit | Sections | Uniform | Non-uniform | Each label |
|---|---|---|---|---|---|
| pre-fix baseline | `984a2f0` | 27 | 4 | 23 | 5/27 |
| fix commit | `646a54b` | 28 | 28 | 0 | 28/28 |
| `origin/main` | `6339394` | 37 | 37 | 0 | 37/37 |

The baseline reproduces the finding the queue copied: 4/27 uniform, 23/27
non-uniform, 5/27 with an explicit `Блокер`. The fix commit and today's `main`
are fully uniform.

Drift check over the 9 rows added after the fix (`F-SF-BLUP-CONVERGENCE-1`,
`-2`, `-2-A`, `-2-B`, `F-SF-BLUP-SOY325-01`, `-02`, `-03`,
`SF-BLUP-CONVERGENCE`, `SF-BLUP-SOY325`):

```console
$ git diff --stat 646a54b..origin/main -- ROADMAP.md
 ROADMAP.md | 329 ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++-
 1 file changed, 328 insertions(+), 1 deletion(-)

$ git diff 646a54b..origin/main -- ROADMAP.md | grep -cE '^\+- \*\*(Правка|Проверка|Блокер|Следствие)'
36
$ git diff 646a54b..origin/main -- ROADMAP.md | grep -cE '^-+ \*\*(Правка|Проверка|Блокер|Следствие)'
0
$ comm -23 <(git show 646a54b:ROADMAP.md | grep '^## ' | sed 's/ —.*//' | sort) \
           <(git show origin/main:ROADMAP.md | grep '^## ' | sed 's/ —.*//' | sort)
(no output: no section removed)
```

9 new rows × 4 fields = 36 board-label bullets added, 0 removed, 0 section
dropped. Section count 28 → 37, uniform 28/28 → 37/37: zero drift, so a second
rewrite has nothing to change.

Guard self-check (the script must fail on drift, not only pass on `main`):

```console
$ sed '0,/^- \*\*Блокер\.\*\*/s//- **Blocker.**/' ROADMAP.md > /tmp/opencode/rmtest/ROADMAP.md
$ cd /tmp/opencode/rmtest && /opt/R-4.6.1/bin/Rscript /root/development/StatFaRmer/scripts/verify_roadmap_fields.R
sections: 37
uniform: 36
nonuniform: 1
             section                            labels
 F-SF-BLUP-SOY325-03 Правка,Проверка,Blocker,Следствие
Error: all(uniform) is not TRUE
Execution halted
# exit 1
```

On the repo tree, after this row was added:

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
file: .../ROADMAP.md
sections: 38
uniform: 38
nonuniform: 0
Правка : 38
Проверка : 38
Блокер : 38
Следствие : 38
# exit 0
```

## Not changed

- No second taxonomy rewrite: section bodies, labels and statuses of the 37
  existing rows are untouched.
- No R source, test, config or dependency. `renv.lock` untouched.
- No deletion of the merged artefact or its symlink alias.
- The new row is the only `ROADMAP.md` addition from this task (plus the guard
  script).

## Risk

The queue already removed this task: the architect inbox report
`/root/night/inbox/StatFaRmer/013656.json` says `F-ROADMAP-FIELD-TAXONOMY-DUP`
was deleted as a duplicate, yet `plan-status.json` recorded it as `running`
(`sent_at` 2026-12-10T03:42:56) and the dispatcher sent it. Bookkeeping, not
code: a retired task should not be dispatched again. The guard script covers the
documentation property from now on; it does not cover the queue.

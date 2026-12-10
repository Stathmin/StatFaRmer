# F-ROADMAP-FIELD-TAXONOMY-DUP-1 — the re-dispatch measured, the merged taxonomy holds

Date: 2026-12-10. Branch: `chore/f-roadmap-field-taxonomy-dup-1` (from
`origin/main` `991e885`). Task: `F-ROADMAP-FIELD-TAXONOMY-DUP-1`. Owner:
roadmap worker.

## Finding

`F-ROADMAP-FIELD-TAXONOMY-DUP` was already the duplicate-closure task: the
architect deleted `F-ROADMAP-FIELD-TAXONOMY` as a duplicate of the merged fix
`646a54b` (merge `74224ea`), and the DUP run measured the zero drift over the
9 rows added since. The queue nonetheless dispatched DUP, then queued this
follow-up from its review. The review itself (`review-f-roadmap-field-taxonomy-dup.json`)
already names the pattern: three clones of one closed duplicate, each asking
for its own metric artefact.

This run therefore does not repeat the rewrite. It re-measures the merged
property on today's `main`, which now contains the DUP row and its guard
(`8fb0feb`, merged as `991e885`), and records the result. One measurement
still has one artefact: the original `docs/metrics/f-roadmap-field-taxonomy-2026-12-10.md`.

Queue evidence for the re-dispatch (bookkeeping defect, not this deliverable):

```console
$ grep -n 'F-ROADMAP-FIELD-TAXONOMY-DUP' /root/night/plan-status.json
2803:  "F-ROADMAP-FIELD-TAXONOMY-DUP": {
3402:  "F-ROADMAP-FIELD-TAXONOMY-DUP-1": {
3407:  "F-ROADMAP-FIELD-TAXONOMY-DUP-2": {
3410:  "F-ROADMAP-FIELD-TAXONOMY-DUP-3": {

$ sed -n '2803,2807p;3402,3412p' /root/night/plan-status.json
  "F-ROADMAP-FIELD-TAXONOMY-DUP": {
    "status": "done",
    "sent_at": "2026-12-10T03:42:56.372206+03:00",
    "worker_session": "ses_da2987a96ffePxABul6X0XWxG4"
  },
  "F-ROADMAP-FIELD-TAXONOMY-DUP-1": {
    "status": "running",
    "sent_at": "2026-12-10T03:53:46.329940+03:00",
    "worker_session": "ses_da28e8f85ffemVUTPFsoaUJ2OL"
  },
  "F-ROADMAP-FIELD-TAXONOMY-DUP-2": {
    "status": "pending"
  },
  "F-ROADMAP-FIELD-TAXONOMY-DUP-3": {
    "status": "pending"
  },
```

`/root/night/inbox/StatFaRmer/013656.json` item 2 removes
`F-ROADMAP-FIELD-TAXONOMY-DUP` from the queue; the status file records it as
dispatched anyway.

## Run environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1
  (2026-06-24)`. Matches `renv.lock` `R.Version` = `4.6.1`. The check scripts
  use the same absolute path.
- No package was added or changed; `renv.lock` is untouched. The check is base
  R, no package.

## Measurement

The same deterministic check as the merged run
(`scripts/verify_roadmap_fields.R`): split `ROADMAP.md` on `^## `, collect the
top-level bullet labels of each section, compare with the four board labels in
order. No LLM, no LAYA.

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
```

Four clean worktrees plus the branch tree, same check:

| Tree | Commit | Sections | Uniform | Non-uniform | Each label |
|---|---|---|---|---|---|
| pre-fix baseline | `984a2f0` | 27 | 4 | 23 | 5/27 |
| fix commit | `646a54b` | 28 | 28 | 0 | 28/28 |
| the 37-row `main` named in the task | `6339394` | 37 | 37 | 0 | 37/37 |
| today's `main` (DUP row merged) | `991e885` | 38 | 38 | 0 | 38/38 |
| this branch after the DUP-1 row | worktree | 39 | 39 | 0 | 39/39 |

The baseline reproduces the original finding exactly: 27 sections, 4 uniform,
23 non-uniform, each of the four labels present in only 5 sections. The fix
commit, the 37-row main, today's 38-row main and this 39-row branch are fully
uniform.

`984a2f0` output (excerpt, the rest is the 23 non-uniform sections):

```console
sections: 27
uniform: 4
nonuniform: 23
Правка : 5 | Проверка : 5 | Блокер : 5 | Следствие : 5
Error: all(uniform) is not TRUE
Execution halted
# exit 1
```

Today's `main` and this branch:

```console
$ ( cd /tmp/opencode/dup1-991e885 && /opt/R-4.6.1/bin/Rscript \
    /root/development/StatFaRmer/scripts/verify_roadmap_fields.R )
sections: 38
uniform: 38
nonuniform: 0
Правка : 38 | Проверка : 38 | Блокер : 38 | Следствие : 38
# exit 0

$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
sections: 39
uniform: 39
nonuniform: 0
Правка : 39 | Проверка : 39 | Блокер : 39 | Следствие : 39
# exit 0
```

## Drift check

From the fix commit to the 37-row `main` named in the task:

```console
$ git diff --stat 646a54b..6339394 -- ROADMAP.md
 ROADMAP.md | 329 ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++-
 1 file changed, 328 insertions(+), 1 deletion(-)

$ git diff 646a54b..6339394 -- ROADMAP.md | grep -cE '^\+- \*\*(Правка|Проверка|Блокер|Следствие)'
36
$ git diff 646a54b..6339394 -- ROADMAP.md | grep -cE '^-+ \*\*(Правка|Проверка|Блокер|Следствие)'
0
$ comm -23 <(git show 646a54b:ROADMAP.md | grep '^## ' | sed 's/ —.*//' | sort) \
           <(git show 6339394:ROADMAP.md | grep '^## ' | sed 's/ —.*//' | sort)
# no output: 0 dropped sections
```

9 new rows × 4 fields = 36 board-label bullets added, 0 removed, 0 sections
dropped. Section count 28 → 37, uniform 28/28 → 37/37: zero drift.

From the fix commit to today's `main`, the DUP row adds the same 36 plus its
own 4 fields (40 added, 0 removed, 0 dropped):

```console
$ git diff --stat 646a54b..991e885 -- ROADMAP.md
 1 file changed, 358 insertions(+), 1 deletion(-)
$ git diff 646a54b..991e885 -- ROADMAP.md | grep -cE '^\+- \*\*(Правка|Проверка|Блокер|Следствие)'
40
$ git diff 646a54b..991e885 -- ROADMAP.md | grep -cE '^-+ \*\*(Правка|Проверка|Блокер|Следствие)'
0
# comm -23 on section titles: 0 lines
```

Ancestry on today's `main`:

```console
$ git merge-base --is-ancestor 646a54b origin/main; echo $?
0
$ git merge-base --is-ancestor 8fb0feb origin/main; echo $?
0
```

## Guard self-check

The guard must fail on drift, not only pass on `main`. On a copy of this
branch's `ROADMAP.md` with the first `Блокер` label renamed to `Blocker`:

```console
$ sed '0,/^- \*\*Блокер\.\*\*/s//- **Blocker.**/' ROADMAP.md > /tmp/opencode/dup1-neg/ROADMAP.md
$ cd /tmp/opencode/dup1-neg && /opt/R-4.6.1/bin/Rscript \
    /root/development/StatFaRmer/scripts/verify_roadmap_fields.R
sections: 39
uniform: 38
nonuniform: 1
             section                            labels
 F-ROADMAP-FIELD-TAXONOMY-DUP-1 Правка,Проверка,Blocker,Следствие
Error: all(uniform) is not TRUE
Execution halted
# exit 1
```

So the pass on 39/39 is not a pass-only no-op.

## Not changed

- No second taxonomy rewrite: section bodies, labels and statuses of the
  existing 38 rows are untouched.
- No R source, test, config or dependency. `renv.lock` untouched.
- No change to `scripts/verify_roadmap_fields.R`; it is already merged.
- The new row is the only `ROADMAP.md` addition from this task.

## Risk

- The guard is manual: `grep -rn verify_roadmap_fields` finds only its own
  header, its artefact and the ROADMAP row. No check script, package test or
  CI job calls it, so drift is caught only when someone runs the command.
- The queue re-dispatched a retired duplicate and still holds `DUP-2` and
  `DUP-3` pending, each asking for another artefact for the same measurement.
  Fixing that is queue tooling, outside this repo task; this artefact records
  the cost.

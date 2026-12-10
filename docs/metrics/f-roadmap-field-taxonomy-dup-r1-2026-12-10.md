# F-ROADMAP-FIELD-TAXONOMY-DUP-R1 — the queue's removal was not durable

Date: 2026-12-10. Branch: `chore/f-roadmap-field-taxonomy-dup-r1` (from
`origin/main` `1a6c831`). Task: `F-ROADMAP-FIELD-TAXONOMY-DUP-R1`. Owner:
roadmap worker.

## Finding

The duplicate was not re-dispatched because the dispatcher ignored
`retired`; it was re-dispatched because `taskqueue.py remove` deleted the plan
row and wrote nothing to `plan-status.json`. The finding file stayed in
`/root/night/findings/`, so the next `findings` pass queued the same id again
with no state entry, and the dispatcher treats a missing entry as dispatchable.

The defect is in the queue tooling, not in the ROADMAP or in the previous
artefact: `/root/night/taskqueue.py` lines 569-579 of the pre-fix file
(`if args.cmd == "remove": ... plan["tasks"] = [...]`, no `save_state`) and
lines 194-196 (`ingest_findings` checks the plan for the id, never the state).

## Run environment

- `/usr/bin/python3` → Python 3.13.5 (the queue tooling's interpreter).
- `/opt/R-4.6.1/bin/Rscript` → R 4.6.1, used for the JSON reads.
- No package added; `renv.lock`, `DESCRIPTION` and every R source untouched.

## Live evidence of the defect

The inbox report and its `.done` marker both predate the dispatch:

```console
$ stat -c '%y %n' /root/night/inbox/StatFaRmer/013656.json \
                   /root/night/inbox/StatFaRmer/013656.done
2026-12-10 01:36:56.494870775 +0300 /root/night/inbox/StatFaRmer/013656.json
2026-12-10 01:39:14.551683636 +0300 /root/night/inbox/StatFaRmer/013656.done

$ sed -n '5p' /root/night/inbox/StatFaRmer/013656.done
  - removed TESTTHAT-EXIT-CODE and F-ROADMAP-FIELD-TAXONOMY-DUP (report claimed removal; both were still pending; ...)
```

The same id is back in the plan and was dispatched 2 h 03 min later:

```console
$ /opt/R-4.6.1/bin/Rscript -e '
pl <- jsonlite::fromJSON("/root/night/plan-2026-11-30.json", simplifyVector = FALSE)
t <- Filter(function(x) x$id == "F-ROADMAP-FIELD-TAXONOMY-DUP", pl$tasks)
cat("plan rows:", length(t), "| order", t[[1]]$order, "\n")
st <- jsonlite::fromJSON("/root/night/plan-status.json", simplifyVector = FALSE)
e <- st[["F-ROADMAP-FIELD-TAXONOMY-DUP"]]
cat("state:", e$status, "| sent_at:", e$sent_at, "| worker:", e$worker_session, "\n")'
plan rows: 1 | order 100.021
state: done | sent_at: 2026-12-10T03:42:56.372206+03:00 | worker: ses_da2987a96ffePxABul6X0XWxG4
```

`F-ROADMAP-FIELD-TAXONOMY-DUP-1` (-2, -3) were dispatched the same way at
03:53, 04:49 and 05:00; the family now has 9 plan rows and 19 state entries
for one merged measurement.

## Reproduction on copies (before)

`taskqueue.py` hardcoded its three paths, so the pre-fix removal is what its
own `remove` branch did: drop the row, leave the state file empty. Run that on
a copy of the queue, then run the real `findings` pass over the same copy:

```sh
D=/tmp/opencode/tq-repro
/usr/bin/python3 -c 'import json,pathlib; p=pathlib.Path("'"$D"'/plan.json");
d=json.loads(p.read_text());
d["tasks"]=[t for t in d["tasks"] if t["id"]!="F-ROADMAP-FIELD-TAXONOMY-DUP"];
p.write_text(json.dumps(d,ensure_ascii=False,indent=2))'

NIGHT_PLAN=$D/plan.json NIGHT_STATE=$D/plan-status.json NIGHT_FINDINGS=$D/findings \
  /usr/bin/python3 /root/night/taskqueue.py findings
```

```
added F-ROADMAP-FIELD-TAXONOMY-DUP -> StatFaRmer @ 100.0: This task duplicates already-merged ROADMAP-FIELD-TAXONOMY
1 finding(s) added
plan: ['F-ROADMAP-FIELD-TAXONOMY-DUP']
state: {}
```

The state is empty, so the row is dispatchable again: `scheduler.py:1111` and
`:1114` exclude only `done`, `review`, `blocked` and `retired`.

## Change — `/root/night/taskqueue.py` (outside the repo)

`remove` is now `remove_task()`: the plan row still goes, and the state file
records `status: retired` with `reason: removed from the plan`. The state file
is the durable record; `retire_task()` already documented `retired` as
terminal, and the dispatcher already honours it.

Two guards close the loop:

- `ingest_findings()` skips an id whose state is `retired` or `done` before it
  looks at the plan, so a finding file left on disk cannot resurrect it.
- `add_task()` raises on a `retired`/`done` id instead of queueing a row the
  dispatcher will never pick.

The three queue paths gained `NIGHT_PLAN` / `NIGHT_STATE` / `NIGHT_FINDINGS`
overrides (defaults unchanged) so the check below runs the real CLI against a
copy instead of the live queue.

```diff
-    if args.cmd == "remove":
-        task = next((x for x in plan["tasks"] if x["id"] == args.id), None)
-        if not task:
-            print(f"no task {args.id}", file=sys.stderr)
-            return 2
-        if load_state().get(args.id, {}).get("status") == "done":
-            print(f"{args.id} is done; refusing to remove", file=sys.stderr)
-            return 2
-        plan["tasks"] = [x for x in plan["tasks"] if x["id"] != args.id]
+    if args.cmd == "remove":
+        st = load_state()
+        msg = remove_task(plan, st, args.id)
+        ...
         save(plan)
-        print(f"removed {args.id}")
+        save_state(st)
+        print(msg)
```

`md5` of the file: `f7da0aba39863c4d258f20a54fed6fd6` before,
`be031db450bf10a5536743cdbd77fc97` after. The tool is not under version
control, so the diff above and these hashes are the record.

## After the change

Same copy, the removal now goes through the tool:

```sh
NIGHT_PLAN=$D/plan.json NIGHT_STATE=$D/plan-status.json NIGHT_FINDINGS=$D/findings \
  /usr/bin/python3 /root/night/taskqueue.py remove --id F-ROADMAP-FIELD-TAXONOMY-DUP
NIGHT_PLAN=$D/plan.json NIGHT_STATE=$D/plan-status.json NIGHT_FINDINGS=$D/findings \
  /usr/bin/python3 /root/night/taskqueue.py findings
```

```
F-ROADMAP-FIELD-TAXONOMY-DUP: removed and retired (removed from the plan)
0 finding(s) added
plan: []
state: {'F-ROADMAP-FIELD-TAXONOMY-DUP': {'reason': 'removed from the plan', 'status': 'retired'}}
```

## Self-check

`taskqueue.py --self-check` runs the loop on a temp plan/state, independent of
the live queue:

```console
$ /usr/bin/python3 /root/night/taskqueue.py --self-check
case=ingest_adds_an_open_id got=True want=True
case=remove_tombstones_the_id got=True want=True
case=ingest_skips_a_removed_id got=True want=True
case=add_task_refuses_a_removed_id got=True want=True
queue_retirement=ok
# exit 0
```

The scheduler still imports the module and its own closure check passes:

```console
$ /usr/bin/python3 /root/night/scheduler.py --self-check
rework_closure=ok
...
case=done_after_closure status=done rework=False review_lane_eligible=True
```

`/usr/bin/python3 -m py_compile /root/night/taskqueue.py` exits 0.

## Invariants

- The live `plan-2026-11-30.json` and `plan-status.json` were not edited by
  this task; the reproduction ran on `NIGHT_*` copies.
- No repo R source, test, workflow or dependency changed.
- `retired` was already terminal in `scheduler.py`; only the state write was
  missing. `reset_task()` already refuses to reset a retired task, so the new
  tombstone is consistent with the exit the tool already declared.
- Existing done ids keep dispatching nothing; the `done` skip in ingestion is
  the same rule applied one step earlier.

## Not changed

- The already-dispatched rows (`F-ROADMAP-FIELD-TAXONOMY-DUP` and `-1..-3`)
  stay `done`; no backfill of a tombstone for them, and no plan row removed
  retroactively.
- `findings/F-ROADMAP-FIELD-TAXONOMY-DUP.json` is left on disk; the new skip,
  not a file deletion, is what keeps it out of the queue.
- The scheduler's dispatch filter is unchanged.

## Residual risk

- `/root/night/taskqueue.py` is outside the repository and has no history, so
  this patch is only reviewable through this artefact's diff and hashes. A
  concurrent orchestra run can rewrite the queue files while the patch is
  applied; the module is imported per run, so the next run picks the new code.
- `remove` now refuses to re-add the same id later (`add_task` raises). A
  later reader who wants the work back must queue a new id, which is the
  intended semantics of `retired` but is a behaviour change for operators.

## Acceptance

- Defect reproduced on a copy with the exact commands above: removing the row
  leaves state `{}` and `findings` re-adds the id (1 finding added).
- Defect gone with the same `findings` command after `remove` writes the
  tombstone: 0 findings added, plan `[]`, state `retired`. `--self-check`
  covers both directions and exits 0.

# F-ROADMAP-FIELD-TAXONOMY-DUP-R2 — the three clones are terminal; nothing is dispatchable

Date: 2026-12-10. Branch: `chore/f-roadmap-field-taxonomy-dup-r2` (from
`origin/main` `2d1c4f2`). Task: `F-ROADMAP-FIELD-TAXONOMY-DUP-R2`. Owner:
roadmap worker.

## Finding

The row says `F-ROADMAP-FIELD-TAXONOMY-DUP-1`, `-2` and `-3` are still
`pending` at order 100.0 and would each produce a `docs/metrics/...-dup-N-...md`.
By the time this task was dispatched that had already happened: all three were
sent and finished earlier in the night, and their three artefacts are merged.
The premise is stale by three worker runs, not by anything this row can undo.

What is left to establish is that the queue now holds no dispatchable clone,
and that a clone cannot come back through the paths fixed in
`F-ROADMAP-FIELD-TAXONOMY-DUP-R1`.

## Run environment

- `/opt/R-4.6.1/bin/Rscript` → R 4.6.1; `/usr/bin/python3` → 3.13.5.
- No package, R source or `renv.lock` change.

## Measurement — the three clones in the live queue

```console
$ /opt/R-4.6.1/bin/Rscript -e '
st <- jsonlite::fromJSON("/root/night/plan-status.json", simplifyVector = FALSE)
ids <- c("F-ROADMAP-FIELD-TAXONOMY-DUP-1", "F-ROADMAP-FIELD-TAXONOMY-DUP-2",
         "F-ROADMAP-FIELD-TAXONOMY-DUP-3")
for (i in ids) { e <- st[[i]]
  cat(i, "| status", e$status, "| sent", e$sent_at, "| worker", e$worker_session, "\n") }'
F-ROADMAP-FIELD-TAXONOMY-DUP-1 | status done | sent 2026-12-10T03:53:46.329940+03:00 | worker ses_da28e8f85ffemVUTPFsoaUJ2OL
F-ROADMAP-FIELD-TAXONOMY-DUP-2 | status done | sent 2026-12-10T04:49:50.687219+03:00 | worker ses_da25b3859ffeokCFnpfXlGovmJ
F-ROADMAP-FIELD-TAXONOMY-DUP-3 | status done | sent 2026-12-10T05:00:56.354435+03:00 | worker ses_da25111fbffeaxGeeNR6ibekZG
```

The three produced artefacts, all merged, all for the one fix `646a54b`:

```console
$ wc -l docs/metrics/f-roadmap-field-taxonomy-dup-{1,2,3}-2026-12-10.md
  199 docs/metrics/f-roadmap-field-taxonomy-dup-1-2026-12-10.md
  190 docs/metrics/f-roadmap-field-taxonomy-dup-2-2026-12-10.md
  204 docs/metrics/f-roadmap-field-taxonomy-dup-3-2026-12-10.md
  593 total
```

Each restates one facet: `-1` re-measured the taxonomy and the re-dispatch,
`-2` re-measured the dispatch after deletion, `-3` re-measured the 146-line
copy. `docs/metrics/` now holds 9 real artefacts (1604 lines) plus one symlink
for that single merged measurement; this row is the tenth file.

Dispatch selection, using `scheduler.py:1111`/`:1114` (`done`, `review`,
`blocked`, `retired` are terminal), on the live plan and state:

```console
$ /opt/R-4.6.1/bin/Rscript -e '
pl <- jsonlite::fromJSON("/root/night/plan-2026-11-30.json", simplifyVector = FALSE)
st <- jsonlite::fromJSON("/root/night/plan-status.json", simplifyVector = FALSE)
terminal <- c("done", "review", "blocked", "retired")
clone <- c("F-ROADMAP-FIELD-TAXONOMY-DUP-1", "F-ROADMAP-FIELD-TAXONOMY-DUP-2",
           "F-ROADMAP-FIELD-TAXONOMY-DUP-3")
pick <- Filter(function(t) t$id %in% clone &&
  !(if (is.null(st[[t$id]]$status)) "" else st[[t$id]]$status) %in% terminal,
  pl$tasks)
cat("dispatchable clones:", length(pick), "\n")'
dispatchable clones: 0
```

The wider family: 11 `FIELD-TAXONOMY` rows in the plan, 9 `done`, and only
this run's `DUP-R1`/`DUP-R2` are `running`. No pending clone exists to
produce a fourth artefact.

## Reproduction on a copy (before)

The defect is "three pending clones are dispatchable". Restore that state on a
copy of the two queue files and run the same predicate:

```console
$ cp /root/night/plan-2026-11-30.json /tmp/opencode/tq-r2/plan.json
$ cp /root/night/plan-status.json   /tmp/opencode/tq-r2/plan-status.json
$ /usr/bin/python3 -c '
import json, pathlib
p = pathlib.Path("/tmp/opencode/tq-r2/plan-status.json")
st = json.loads(p.read_text())
for i in (1, 2, 3):
    st[f"F-ROADMAP-FIELD-TAXONOMY-DUP-{i}"] = {"status": "pending"}
p.write_text(json.dumps(st, ensure_ascii=False, indent=2))'
# same Rscript predicate against /tmp/opencode/tq-r2
dispatchable clones before retire: 3 -> F-ROADMAP-FIELD-TAXONOMY-DUP-1, F-ROADMAP-FIELD-TAXONOMY-DUP-2, F-ROADMAP-FIELD-TAXONOMY-DUP-3
```

## Change

Nothing in the repo; the queue is closed through the tool's own API on the
copy. `retire` is the durable exit for a duplicate (`taskqueue.py`, unchanged
since R1):

```console
$ for i in 1 2 3; do
    NIGHT_PLAN=$PWD/plan.json NIGHT_STATE=$PWD/plan-status.json \
      /usr/bin/python3 /root/night/taskqueue.py retire \
      --id F-ROADMAP-FIELD-TAXONOMY-DUP-$i \
      --reason "one duplicate of the merged F-ROADMAP-FIELD-TAXONOMY; the artefact already exists"
  done
F-ROADMAP-FIELD-TAXONOMY-DUP-1: retired (one duplicate of the merged F-ROADMAP-FIELD-TAXONOMY; the artefact already exist)
...
# same Rscript predicate
dispatchable clones after retire: 0
F-ROADMAP-FIELD-TAXONOMY-DUP-1 -> retired | one duplicate of the merged F-ROADMAP-FIELD-TAXONOMY; the artefact already exists
```

On the live queue the same end state is already reached by `done`: the three
rows are terminal, so `retire` would refuse them and `remove` would refuse
them, which is the correct treatment of finished work whose artefacts are
merged. No live queue file was edited by this task.

## Why no ingestion-side duplicate detector

A guard that skipped a finding whenever its title overlaps a `done` task would
have prevented these three clones, but it would also swallow legitimate
follow-ups of closed tasks — this task itself, and `DUP-1`'s guard row before
it, restate a closed finding on purpose. `attach_or_add()` already attaches a
finding to an **open** task at similarity >= 0.6; the clones were minted by the
review lane as new ids with new titles. Splitting "follow-up" from "duplicate"
is a policy call for the orchestrator, not a library change, so this row
records it instead of guessing a threshold.

## Invariants

- `scripts/verify_roadmap_fields.R` still passes; this row adds one section
  and four field bullets.
- The three clone artefacts keep their paths and contents; no rename, no
  deletion.
- `plan-2026-11-30.json` and `plan-status.json` are untouched.
- The R1 fix (durable removal, skip on `retired`/`done` in ingestion, refusal
  to re-add a closed id) is on `origin/main` `2d1c4f2`.

## Residual risk

- The three artefacts already exist; this row cannot un-spend those three
  sessions. It can only state that no clone is left.
- A reviewer can still mint a new clone id for a closed finding; nothing in
  `taskqueue.py` decides that, by design.

## Acceptance

- Defect reproduced on a copy: three clones reset to `pending` are three
  dispatchable ids under the scheduler's own predicate.
- Defect gone: `retire` makes the same predicate return 0, and the live queue
  already reports `dispatchable clones: 0` with all three at `done`.

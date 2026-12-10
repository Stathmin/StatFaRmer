# F-ROADMAP-FIELD-TAXONOMY-DUP-2 — the dispatch after deletion is measured; the guarded board holds

Date: 2026-12-10. Branch: `chore/f-roadmap-field-taxonomy-dup-2` (from
`origin/main` `80c75b3`). Task: `F-ROADMAP-FIELD-TAXONOMY-DUP-2`. Owner:
roadmap worker.

## Finding

The queue removed `F-ROADMAP-FIELD-TAXONOMY-DUP` as a duplicate of the merged
`F-ROADMAP-FIELD-TAXONOMY` (`646a54b`, merge `74224ea`) and still dispatched
it. The removal is real and predates the dispatch: the conductor processed
inbox item `013656` at 01:39, the duplicate was sent at 03:42:56, and the plan
file rewritten at 04:48 lists it again.

Evidence, in order:

```console
$ stat -c '%y %n' /root/night/inbox/StatFaRmer/013656.json \
                   /root/night/inbox/StatFaRmer/013656.done
2026-12-10 01:36:56.494870775 +0300 /root/night/inbox/StatFaRmer/013656.json
2026-12-10 01:39:14.551683636 +0300 /root/night/inbox/StatFaRmer/013656.done

$ cat /root/night/inbox/StatFaRmer/013656.done
conductor: batch 013656 processed 2026-12-10T01:39+03:00
repo: StatFaRmer
reports: architect-StatFaRmer.md (1 of 1)
actions:
  - removed TESTTHAT-EXIT-CODE and F-ROADMAP-FIELD-TAXONOMY-DUP (report claimed removal; both were still pending; premises re-checked: quit(status=1) is live in tests/testthat.R, and the two ROADMAP-FIELD-TAXONOMY rows are done)
...
done
```

The architect report's item 2 is the same removal:

```console
$ /opt/R-4.6.1/bin/Rscript -e 'd <- jsonlite::fromJSON(
    "/root/night/inbox/StatFaRmer/013656.json", simplifyVector = FALSE);
    t <- d$reports[[1]]$text;
    i <- regexpr("2. \\*\\*Удалил", t); cat(substr(t, i, i + 215))'
2. **Удалил `F-ROADMAP-FIELD-TAXONOMY-DUP`** — дубль уже закрытых `ROADMAP-FIELD-TAXONOMY`
   и `F-ROADMAP-FIELD-TAXONOMY` (merge `74224ea`, HEAD `646a54b`). Задача сама описывала себя
   как дубль; работы в ней нет.
```

`plan-status.json` records the dispatch after that removal, and the current
run's own row:

```console
$ sed -n '2807,2811p;3416,3432p' /root/night/plan-status.json
  "F-ROADMAP-FIELD-TAXONOMY-DUP": {
    "status": "done",
    "sent_at": "2026-12-10T03:42:56.372206+03:00",
    "worker_session": "ses_da2987a96ffePxABul6X0XWxG4"
  },
  "F-ROADMAP-FIELD-TAXONOMY-DUP-1": {
    "status": "done",
    "sent_at": "2026-12-10T03:53:46.329940+03:00",
    "worker_session": "ses_da28e8f85ffemVUTPFsoaUJ2OL"
  },
  "F-ROADMAP-FIELD-TAXONOMY-DUP-2": {
    "status": "running",
    "sent_at": "2026-12-10T04:49:50.687219+03:00",
    "worker_session": "ses_da25b3859ffeokCFnpfXlGovmJ"
  },
  "F-ROADMAP-FIELD-TAXONOMY-DUP-3": {
    "status": "pending"
  },
```

The plan file is rewritten concurrently (its mtime is 04:48:19, one minute
before this run was sent) and again contains `F-ROADMAP-FIELD-TAXONOMY-DUP`
with `done: docs/metrics/f-roadmap-field-taxonomy-dup-2026-12-10.md`. A
removal from that file therefore does not survive the next rewrite unless the
rewriter knows the id is retired.

## Cost of the duplicate family

Counted from `plan-status.json` and the current plan file with the pinned
interpreter and `jsonlite`:

```console
$ /opt/R-4.6.1/bin/Rscript -e '
ps <- jsonlite::fromJSON("/root/night/plan-status.json", simplifyVector = FALSE)
n <- names(ps); fam <- n[grepl("ROADMAP-FIELD-TAXONOMY", n)]
dup <- n[grepl("FIELD-TAXONOMY-DUP", n)]
sent <- function(v) sum(vapply(ps[v], function(e) !is.null(e$sent_at), logical(1)))
cat("field-taxonomy entries:", length(fam), "| dispatched:", sent(fam), "\n")
cat("duplicate-family entries:", length(dup), "| dispatched:", sent(dup), "\n")
pl <- jsonlite::fromJSON("/root/night/plan-2026-11-30.json", simplifyVector = FALSE)
tasks <- if (!is.null(pl$tasks)) pl$tasks else pl
ids <- vapply(tasks, function(t) if (is.null(t$id)) NA_character_ else t$id, character(1))
cat("plan tasks:", sum(grepl("FIELD-TAXONOMY", ids)), "\n")'
field-taxonomy entries: 18 | dispatched: 17
duplicate-family entries: 13 | dispatched: 12
plan tasks: 8
```

So one merged measurement (`646a54b`) has produced 8 plan tasks, 13 status
entries and 12 dispatched sessions (workers plus their review and red-team
runs); `DUP-3` is still pending. `docs/metrics` holds 5 real artefacts for
that one measurement plus one symlink that resolves to the first
(`roadmap-field-taxonomy-2026-12-10.md` → `f-roadmap-field-taxonomy-2026-12-10.md`).
This row adds a sixth measurement of the same property only because the queue
kept the duplicates alive.

## Run environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1
  (2026-06-24)`. Matches `renv.lock` `R.Version` = `4.6.1`.
- No package added or changed; `renv.lock` and `DESCRIPTION` untouched. The
  checks are base R plus the already pinned `jsonlite`/`testthat`.

## Measurement 1 — the guarded board before this row

`origin/main` `80c75b3` is the base of this branch, checked out clean:

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
file: /root/development/StatFaRmer/ROADMAP.md
sections: 41
uniform: 41
nonuniform: 0
Правка : 41
Проверка : 41
Блокер : 41
Следствие : 41
# exit 0
```

## Measurement 2 — after this row

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
file: /root/development/StatFaRmer/ROADMAP.md
sections: 42
uniform: 42
nonuniform: 0
Правка : 42
Проверка : 42
Блокер : 42
Следствие : 42
# exit 0
```

The diff is one section and four board-label bullets, nothing removed:

```console
$ git diff --stat -- ROADMAP.md
 ROADMAP.md | 27 +++++++++++++++++++++++++++
 1 file changed, 27 insertions(+)

$ git diff ROADMAP.md | grep -cE '^\+- \*\*(Правка|Проверка|Блокер|Следствие)'
4
```

## Measurement 3 — the gate runs the guard

The guard is no longer manual: `tests/testthat/test-roadmap-fields.R` runs it
against the repo root and against a temp copy whose first `Блокер` is renamed
`Blocker`, expecting exit 1 there.

```console
$ /opt/R-4.6.1/bin/Rscript -e \
    'testthat::test_file("tests/testthat/test-roadmap-fields.R", reporter = "summary")'
roadmap-fields: .....

══ DONE ════════════════════════════════════════════════════════════════════════
# exit 0
```

Five passing assertions: exit 0 and `nonuniform: 0` on the live board, plus
exit 1 and `nonuniform: 1` on the drifted copy, plus the fixture's `Блокер`
anchor.

## Not changed

- No taxonomy rewrite: the 41 existing sections keep their bodies, labels and
  statuses. This branch adds one section and this artefact.
- No R source, test, config, workflow or dependency change. `renv.lock`
  untouched.
- The queue/plan/scheduler files are outside the repo and were not edited.
  The dispatch defect is recorded, not fixed.

## Risk

- The plan file now contains the retired duplicate again. Until the
  rewriter honours a retired-id list, a later rewrite can resurface any of
  these ids and spend more sessions on the same measurement.
- The guard checks labels only; it cannot see that two rows describe the same
  merged fix. Duplicate detection remains a queue-side property.

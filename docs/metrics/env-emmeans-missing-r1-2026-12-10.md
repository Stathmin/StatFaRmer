# ENV-EMMEANS-MISSING-R1 — a full `/tmp` makes Rscript exit 0 with empty stdout (2026-12-10)

- Task: `ENV-EMMEANS-MISSING-R1`, orchestrator finding from
  `ENV-EMMEANS-MISSING`.
- Repo: `StatFaRmer`; branch `env/emmeans-missing-r1-r3`, cut from
  `origin/main` (`2bd9ab8`, `merge: rework/sf-trait-reduction-k-decide into
  main (steward)`).
- Run: 2026-12-10; single writer on the checkout.
- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`.
- Model lane: deterministic statistics; no LLM, no LAYA service.

## Claim

The host `/tmp` is a 15 GB tmpfs and was filled to 100% by
`/tmp/opencode` (14 GB). R creates `tempdir()` before it evaluates any user
expression; when that directory cannot be created, `Rscript` prints nothing,
writes nothing and exits with status 0. Every literal `Rscript -e ...`
command in a metrics artefact therefore returned 0 bytes — indistinguishable
from a passing run — and a `testthat` file could "run" green with an empty
report. The repo's own gate (`scripts/verify_*`, `Rscript tests/testthat.R`)
had the same silent-zero failure mode while `/tmp` was full.

## Reproduction

The reproduction uses a scratch tmpfs, so the host `/tmp` is not touched. The
three commands below are the exact ones that were run.

```sh
mkdir -p /var/tmp/r1-full
mount -t tmpfs -o size=256k tmpfs /var/tmp/r1-full
head -c 262144 /dev/urandom > /var/tmp/r1-full/fill.bin
df -h /var/tmp/r1-full | tail -1
```

```
tmpfs           256K  256K     0 100% /var/tmp/r1-full
```

```sh
TMPDIR=/var/tmp/r1-full /opt/R-4.6.1/bin/Rscript -e 'cat("hello\n")' \
  >/var/tmp/r1-out.txt 2>/var/tmp/r1-err.txt
echo "exit=$?"
stat -c %s /var/tmp/r1-out.txt /var/tmp/r1-err.txt
```

```
exit=0
0
0
```

Exit status 0, 0 bytes on stdout, 0 bytes on stderr: the `cat("hello\n")`
never ran because `tempdir()` could not be created.

The same failure reaches a whole test file, which is the gate risk:

```sh
cd /root/development/StatFaRmer
TMPDIR=/var/tmp/r1-full /opt/R-4.6.1/bin/Rscript -e \
  'library(testthat); r <- test_file("tests/testthat/test-fixture-mini.R", reporter="summary")' \
  >/var/tmp/r1-test.txt 2>&1
echo "exit=$?"
stat -c %s /var/tmp/r1-test.txt
```

```
exit=0
0
```

A red-or-green suite is not run at all, and a caller that trusts the exit
status sees success.

## Shown gone

The fix is a `TMPDIR` on a disk-backed filesystem. Same command, same
interpreter, output present:

```sh
mkdir -p /var/tmp/r1-tmp
TMPDIR=/var/tmp/r1-tmp /opt/R-4.6.1/bin/Rscript -e \
  'cat("hello\n"); cat("tempdir:", tempdir(), "\n")'
```

```
hello
tempdir: /var/tmp/r1-tmp/RtmpOYniV2
```

(`exit=0`, 43 bytes.) The scratch tmpfs was unmounted after the measurement:
`umount /var/tmp/r1-full`.

## Host state

```
$ df -h /tmp
tmpfs            15G   14G  743M  96% /tmp
$ du -sh /tmp/opencode
14G	/tmp/opencode
```

Largest entries under `/tmp/opencode`: `rt` 5.9 G, `f0214-marker-test.db`
1.5 G, `soy_review` 501 M, `targets-pad` 279 M. With 743 M free the bare
`Rscript -e 'cat("hello\n")' | wc -c` returns `6` on `/tmp` again, so the
silent-zero state is not active at the moment of this run — it was active
while the artefact commands were being collected and it returns as soon as
the tmpfs refills.

## Fix and why `/tmp` was not emptied

`/tmp/opencode` is the approved scratch area shared by the running night
orchestration; deleting 14 G of another worker's in-flight files is
destructive and outside this repo. No file under `/tmp` was removed.

The durable remedy, verified above, is to run R with `TMPDIR` on the disk
partition (`/var/tmp/...`, 176 G free on `/`). Nothing in the repo pins
`TMPDIR`; adding a line to the gate scripts was not part of this finding and
is left as a follow-up decision.

## Blocker

None for the finding. `/tmp` remains a 15 GB tmpfs with 743 M headroom and
`/tmp/opencode` still holds 14 G; a future run can hit the same silent zero
until that is drained by its owner.

## Risk

Any gate or test run that happens while `/tmp` is full reports success with
no output. The measured failure is status 0 and empty stdout/stderr, not an
error, so a CI wrapper cannot detect it from the exit code.

## Files changed in this branch

- `ROADMAP.md`: this row.
- `docs/metrics/env-emmeans-missing-r1-2026-12-10.md`: this artefact.
- `docs/INDEX.md`: the artefact row.
- No R source, test or `renv.lock` change.

Acceptance: the artefact reproduces the defect with the exact command it names
(256 K tmpfs at 100%, `TMPDIR` on it, exit 0 with 0 stdout bytes) and shows it
gone with the same command under a disk-backed `TMPDIR` (output present).

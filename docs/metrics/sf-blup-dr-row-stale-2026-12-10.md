# SF-BLUP-DR-ROW-STALE — the stale suite line and environment caveats in three done board rows (2026-12-10)

## Scope

Three `ROADMAP.md` sections quoted a suite state and environment gaps that no
longer exist on the current tree:

- `SF-BLUP-DR-ROW` quoted `[ FAIL 7 | WARN 1 | SKIP 2 | PASS 431 ]`, claimed
  `psych` was not installed, quoted `1 skip: emmeans absent` /
  `22 pass, 1 skip`, said `emmeans` was absent so the Dunnett assertion skips,
  and its acceptance still demanded 21 roadmap sections;
- `ENV-PSYCH-MISSING` quoted `PASS 438` and claimed the two skips were
  `emmeans` and the optional probe;
- `ENV-EMMEANS-MISSING` said `lmerTest` was still absent and its Следствие
  pointed at the `SF-BLUP-DR-ROW` skip caveat while that caveat was still in
  the row.

Only the stale claims were rewritten. No code, test, dependency or lockfile
changed. The historical `FAIL 7` narrative stays in `ENV-PSYCH-MISSING-03`.

Branch: `docs/sf-blup-dr-row-stale`, forked from `main` at
`91b5bd5` (`merge: chore/roadmap-field-taxonomy into main (steward)`).
`grep -c '^## ' ROADMAP.md` = 28 before and after the edit.

Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1
(2026-06-24)`, matching the repo's pinned interpreter.

## Command and run record

```
cd /root/development/StatFaRmer
/opt/R-4.6.1/bin/Rscript tests/testthat.R > /tmp/opencode/sf-suite.log 2>&1
echo "EXIT=$?"
```

- Exit code: `0`
- Duration: `30.1 s`
- Re-run on the edited tree, `/opt/R-4.6.1/bin/Rscript tests/testthat.R >
  /tmp/opencode/sf-suite-after.log 2>&1` (documentation-only diff): exit code
  `0` and the same final line and four warnings.
- Verbatim final line copied from the run:

```
[ FAIL 0 | WARN 4 | SKIP 1 | PASS 443 ]
```

- Skipped test, verbatim from the run:

```
• tmp/probe_blup_soy325.rds not present (1): 'test-interface-blup-dr.R:268:3'
```

- The four warnings, with their test locations, verbatim from the run:

```
Warning ('test-blup-ranking.R:92:3'): checks non-NULL yields Dunnett contrast data.frame
Model failed to converge with 1 negative eigenvalue: -1.4e-05
```

(the same warning appears three times, once per Dunnett contrast at
`test-blup-ranking.R:92:3`), and

```
Warning ('test-sf-qc-report.R:7:3'): QC report renders on project_NO3 and names the filters
unable to open connection to X11 display ''
```

## Targeted tests on the touched rows

```
/opt/R-4.6.1/bin/Rscript -e 'suppressMessages(library(testthat));
for (f in c("tests/testthat/test-blup-ranking.R",
            "tests/testthat/test-trait-reduction.R",
            "tests/testthat/test-interface-blup-dr.R")) {
  r <- as.data.frame(test_file(f, reporter = "silent"));
  cat(basename(f), sum(r$passed), sum(r$failed), sum(r$skipped),
      sum(r$warning), "\n")
}'
```

Result: `test-blup-ranking.R` 27 pass / 0 fail / 0 skip / 3 warn,
`test-trait-reduction.R` 20 pass / 0 fail / 0 skip / 0 warn,
`test-interface-blup-dr.R` 58 pass / 0 fail / 1 skip / 0 warn — 105 pass,
1 skip in total.

## Environment versions

| Package | Installed (`packageVersion`) | `renv.lock` |
|---|---|---|
| `psych` | 2.6.9 | 2.6.9 |
| `emmeans` | 1.11.2-8 | 1.11.2-8 |
| `lmerTest` | 3.2-1 | 3.2-1 |

## Acceptance greps after the edit

| Check | Result |
|---|---|
| `grep -c 'PASS 431\|FAIL 7\|not installed\|1 skip'` in `SF-BLUP-DR-ROW` | 0 |
| `grep -c "ROADMAP.md. = 21"` in `SF-BLUP-DR-ROW` | 0 |
| `grep -c "ROADMAP.md. = 28"` in `SF-BLUP-DR-ROW` | 1 |
| `grep -c 'PASS 438\|2 skips\|emmeans. absent'` in `ENV-PSYCH-MISSING` | 0 |
| `grep -c 'lmerTest. is still absent'` in `ENV-EMMEANS-MISSING` | 0 |
| `grep -c '^## ' ROADMAP.md` | 28 |

`ENV-EMMEANS-MISSING`'s Следствие now states that `lmerTest` 3.2-1 is
installed and pinned, so `emmeans` computes the requested Satterthwaite df;
it no longer refers to any caveat that is still present.

## Diff

`git diff --stat` touches only `ROADMAP.md` and this file. No R source, test
or dependency change.

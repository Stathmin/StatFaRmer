# F-ENV-PSYCH-MISSING-03 — suite entrypoint exits 0 on failures

Date: 2026-12-10. Branch: `env/psych-missing-03` (from `origin/main`,
`686bf44`). Task: `F-ENV-PSYCH-MISSING-03`. Owner: environment worker.

## Finding

`tests/testthat.R` was an exit-code-only gate, but it never turned a red suite
into a non-zero status:

```r
test_dir(
  path = file.path("tests", "testthat"),
  reporter = "progress",
  stop_on_failure = FALSE
)
```

`test_dir()` returns its results; the script discarded them. Failures were
printed, `Rscript` reached normal end of file and exited 0. The
`ENV-PSYCH-MISSING` run is the evidence: its log ends with
`[ FAIL 7 | WARN 1 | SKIP 2 | PASS 431 ]` from
`/tmp/opencode/sf-blup-dr-suite.log`, and the run still exited 0. Any CI gate
that only checks the exit status accepted 7 failures.

`stop_on_failure = FALSE` is wanted: it runs every test file and prints the
complete failure list. The missing piece is an explicit status after the run.

## Run environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` →
  `Rscript (R) version 4.6.1 (2026-06-24)`, `R.home()` =
  `/opt/R-4.6.1/lib/R`, `getRversion()` = `4.6.1`. Matches the repo pin.
- `testthat` 3.3.2 from `/opt/R-4.6.1/lib/R/library`.
- No package was added or changed; `renv.lock` is untouched.

## Change

`tests/testthat.R` keeps `stop_on_failure = FALSE` and inspects the returned
results:

```r
results <- test_dir(
  path = file.path("tests", "testthat"),
  reporter = "progress",
  stop_on_failure = FALSE
)

# Keep running every file, but fail the process when any test failed or errored.
outcomes <- as.data.frame(results)
if (any(outcomes$failed > 0) || any(outcomes$error)) {
  quit(save = "no", status = 1)
}
```

`as.data.frame(testthat_results)` has one row per test with integer `failed`,
logical `error` and `skipped` columns. Failures and errors set status 1;
warnings and skips do not.

## Measurement

The real entrypoint file was copied unchanged into five temporary project
trees under `/tmp/opencode/f03-gate`, each with a controlled
`tests/testthat/test-case.R`. Every case was run from its tree root with the
pinned interpreter:

```sh
cd /tmp/opencode/f03-gate/<case>
/opt/R-4.6.1/bin/Rscript tests/testthat.R
echo $?
```

Baseline used the entrypoint from `origin/main` (`686bf44`):

| Case | Fixture | Before (HEAD) | After |
| --- | --- | --- | --- |
| failing test | 1 pass, 1 fail (`expect_equal(1, 2)`) | exit 0, `[ FAIL 1 \| WARN 0 \| SKIP 0 \| PASS 1 ]` | **exit 1**, same summary |
| erroring test | `stop("boom")` | exit 0, `[ FAIL 1 \| WARN 0 \| SKIP 0 \| PASS 0 ]` | **exit 1**, same summary |
| warning only | uncaught `warning()`, test passes | exit 0, `[ FAIL 0 \| WARN 1 \| SKIP 0 \| PASS 1 ]` | exit 0 |
| skip only | `skip("optional dependency absent")` | exit 0, `[ FAIL 0 \| WARN 0 \| SKIP 1 \| PASS 0 ]` | exit 0 |
| green | 1 pass | exit 0, `[ FAIL 0 \| WARN 0 \| SKIP 0 \| PASS 1 ]` | exit 0 |

Raw logs are `/tmp/opencode/f03-gate/<case>.log` (before) and
`/tmp/opencode/f03-gate/<case>.after.log` (after).

- baseline: red suites detected 0 / 2 (fail, error)
- after: red suites detected 2 / 2
- delta: +2
- false-positive check: warning-only, skip-only and green suites remain exit 0
- verdict: gain

The `ENV-PSYCH-MISSING` replay maps to the failing row: that entrypoint
printed `[ FAIL 7 | WARN 1 | SKIP 2 | PASS 431 ]` and exited 0; with this
change the same outcome exits 1 while the `FAIL 7` summary is still printed.

## Acceptance

- A directory whose suite has `FAIL >= 1` makes `Rscript tests/testthat.R`
  exit 1 and still prints the full `[ FAIL n | ... ]` summary (measured above:
  fail and error rows, 2/2).
- A green, warning-only or skip-only suite still exits 0 (measured above,
  3/3).
- The FAIL count from the original incident is quoted:
  `[ FAIL 7 | WARN 1 | SKIP 2 | PASS 431 ]`.

## Scope and risk

Only the entrypoint changed. No test expectation or package version moved, so
the suite's pass/fail decision is unchanged. The full gate was not re-run in
this task (targeted measurement only); the change was exercised through the
real entrypoint against controlled directories. A CI job that relied on the
old always-zero status will now turn red on real failures — that is the
intended behaviour.

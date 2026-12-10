# TESTTHAT-EXIT-CODE — the suite entrypoint fails a red suite (measured 2026-12-10)

Date: 2026-12-10. Branch: `chore/testthat-exit-code` (from `origin/main`,
`3e499e7`; merged by the steward as `292df52`/`4b064d5`). Re-measured and given
its deliverable path on `chore/testthat-exit-code-path` (from `origin/main`,
`4b064d5`). Task: `TESTTHAT-EXIT-CODE`. Owner: environment worker.

## Finding

Orchestrator finding from
`SF-BLUP-DR-ROW: Record BLUP and trait reduction in ROADMAP with acceptance`:
`tests/testthat.R` called `test_dir(..., stop_on_failure = FALSE)` and threw the
result away, so a `[ FAIL 7 | ... ]` run still exited 0 and any gate keyed on
the exit status accepted it. Evidence quoted by the finding:
`tests/testthat.R` lines 9-13, `Rscript tests/testthat.R` `EXIT=0` with
`[ FAIL 7 | ... | PASS 431 ]`.

## Already fixed before this run

The defect is real and closed in `main` by `37f4e03`
(`fix(env): exit non-zero when the test suite has failures
(F-ENV-PSYCH-MISSING-03)`), whose row is `ENV-PSYCH-MISSING-03` in `ROADMAP.md`
and whose artefact is
`docs/metrics/f-env-psych-missing-03-2026-12-10.md`. `git show
37f4e03^:tests/testthat.R` is exactly the quoted 10-line file that discards the
results; `git show 37f4e03:tests/testthat.R` adds:

```r
# Keep running every file, but fail the process when any test failed or errored.
outcomes <- as.data.frame(results)
if (any(outcomes$failed > 0) || any(outcomes$error)) {
  quit(save = "no", status = 1)
}
```

The 7 failures in the incident were the missing `psych` package, fixed by
`686bf44` (`ENV-PSYCH-MISSING`), not an assertion defect. This run therefore
does not rewrite the entrypoint; it re-measures the merged behaviour so the
re-dispatch has its own artefact.

## Run environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` →
  `Rscript (R) version 4.6.1 (2026-06-24)`. Matches the repo pin; bare
  `Rscript` was not used.
- `testthat` 3.3.2 from `/opt/R-4.6.1/lib/R/library`.
- No package installed, added or pinned; `renv.lock` untouched.
- Model lane: deterministic statistics, no LLM, no LAYA.

## Measurement

### 1. The real suite on this branch

```sh
cd /root/development/StatFaRmer
/opt/R-4.6.1/bin/Rscript tests/testthat.R
echo $?
```

Result: `[ FAIL 0 | WARN 1 | SKIP 1 | PASS 463 ]`, duration 31.2 s,
`EXIT=0`. The single skip is `tmp/probe_blup_soy325.rds not present`
(`test-interface-blup-dr.R:268:3`). Log:
`/tmp/opencode/testthat-exit-code/real-suite.log`.

The green suite proves the entrypoint does not turn a passing run red; it does
not exercise the exit-1 path. That path is measured next.

### 2. The same entrypoint on controlled trees, after vs before

Each tree is `/tmp/opencode/testthat-exit-code/cases/<case>/` with
`tests/testthat.R` copied unchanged from this branch and one
`tests/testthat/test-case.R`. `tests/testthat.R.before` is
`37f4e03^:tests/testthat.R`, the pre-fix file quoted by the finding. Every run
used the pinned interpreter from the tree root.

| Case | fixture | Before (`37f4e03^`) | After (this branch) |
| --- | --- | --- | --- |
| fail | 1 pass, 1 fail (`expect_equal(1, 2)`) | exit 0, `[ FAIL 1 \| WARN 0 \| SKIP 0 \| PASS 1 ]` | **exit 1**, same summary |
| error | `stop("boom")` | exit 0, `[ FAIL 1 \| WARN 0 \| SKIP 0 \| PASS 0 ]` | **exit 1**, same summary |
| green | 1 pass | exit 0, `[ FAIL 0 \| WARN 0 \| SKIP 0 \| PASS 1 ]` | exit 0 |

Logs: `/tmp/opencode/testthat-exit-code/cases/<case>/before.log` and
`after.log`.

- red suites detected: before 0 / 2, after 2 / 2 (delta +2)
- false positives: green stays exit 0 (1 / 1)
- full summary is still printed before the non-zero exit, so a log reader sees
  the failing assertions
- verdict: the finding's acceptance holds on current `main`; gain is in the
  gate, not in a new patch

## Deliverable path

The task names `docs/metrics/testthat-exit-code-2026-12-10.md`; an earlier
run renamed the file to the `f-<finding>` convention. Both names are kept for
one measurement: `docs/metrics/testthat-exit-code-2026-12-10.md` is a 120000
symlink whose target is this 100644 file, so either citation resolves to the
same lines.

Re-run on `chore/testthat-exit-code-path` (R 4.6.1, testthat 3.3.2) with the
same trees: real suite `[ FAIL 0 | WARN 1 | SKIP 1 | PASS 463 ]` exit 0;
fail / error / green exit 1 / 1 / 0 with the fixed entrypoint and
0 / 0 / 0 with `37f4e03^:tests/testthat.R`; logs
`/tmp/opencode/testthat-exit-code/real-suite-path.log` and
`/tmp/opencode/testthat-exit-code/cases/<case>/after2.log` / `before2.log`.

## Acceptance

- `Rscript tests/testthat.R` exits 1 while still printing
  `[ FAIL n | ... ]` for a suite with a failed assertion: measured (fail row)
  and for an erroring test (error row), 2/2.
- A green suite stays at exit 0: measured (green row and the real 463-pass
  suite).
- The original incident summary is quoted: `[ FAIL 7 | ... | PASS 431 ]`; its
  cause was the missing `psych` package (`686bf44`), not the entrypoint.

## Scope and risk

No code change in this run: the entrypoint fix is already merged. Only
`ROADMAP.md` and this artefact were added. `stop_on_failure = FALSE` is kept on
purpose, so every file runs and the complete failure list prints before the
process exits 1. Warnings and skips do not fail the process. The full
repository gate and `R CMD check` were not run here; only `Rscript
tests/testthat.R` (which is the gate entrypoint) and the field guard.

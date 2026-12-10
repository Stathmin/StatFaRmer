# F-ROADMAP-FIELD-TAXONOMY-DUP-1-GUARD — the field guard works but nothing calls it

Date: 2026-12-10. Branch: `chore/f-roadmap-field-taxonomy-dup-1-guard`
(from `origin/main` `4d21bb1`). Task:
`F-ROADMAP-FIELD-TAXONOMY-DUP-1-GUARD`. Owner: roadmap worker.

## Finding

Orchestrator finding from `F-ROADMAP-FIELD-TAXONOMY-DUP-1`:

> The merged DUP run added a guard that fails on field drift, but a grep finds
> no caller outside its own header, the artefact and the ROADMAP row. Drift is
> therefore caught only if someone remembers to run the command; the repository
> gate does not enforce the four-field taxonomy.

This run measures that claim on today's `main` and records it. It does not
wire the guard in: the task states that wiring it into an existing check is a
code change beyond a docs task. The wiring is therefore a named blocker with
the commands that prove it, not a fix in this branch.

## Run environment

```console
$ /opt/R-4.6.1/bin/Rscript --version
Rscript (R) version 4.6.1 (2026-06-24)
```

`renv.lock` records `R.Version` / `"R": { "Version": "4.6.1" }`, so the
interpreter matches the pin. The check is base R; no package was added or
changed and `renv.lock` is untouched. Model lane: deterministic statistics,
no LLM and no LAYA service.

## Measurement 1 — who references the guard on `main` `4d21bb1`

```console
$ grep -rn verify_roadmap_fields --exclude-dir=.git .
./scripts/verify_roadmap_fields.R:8:#   /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
./docs/metrics/f-roadmap-field-taxonomy-dup-1-2026-12-10.md:7 matches
./docs/metrics/f-roadmap-field-taxonomy-dup-2026-12-10.md:4 matches
./ROADMAP.md:4 matches
```

Counts per file on the base commit:

| Path | Matches | Kind |
|---|---|---|
| `scripts/verify_roadmap_fields.R` | 1 (line 8) | own usage header |
| `docs/metrics/f-roadmap-field-taxonomy-dup-2026-12-10.md` | 4 | artefact |
| `docs/metrics/f-roadmap-field-taxonomy-dup-1-2026-12-10.md` | 7 | artefact |
| `ROADMAP.md` | 4 | board rows |
| `tests/`, `.github/`, `Makefile`, `justfile`, `*.yml`, `*.yaml` | 0 | executable callers |

Base total: 16 matches, all documentation or the script's own header. The
executable-restricted search leaves only the self-reference:

```console
$ git grep -n verify_roadmap_fields origin/main -- tests scripts .github Makefile justfile "*.yml" "*.yaml"
origin/main:scripts/verify_roadmap_fields.R:8:#   /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
```

After this task's ROADMAP row the grep totals 21 matches (`ROADMAP.md` 9);
still zero in `tests/`, CI or an existing check.

## Measurement 2 — the repository gate never touches the guard

The gate is `tests/testthat.R`; it runs `test_dir("tests/testthat")` and exits
1 only when a test fails or errors. Static proof that it cannot enforce the
guard:

```console
$ grep -c verify_roadmap_fields tests/testthat.R tests/testthat/*.R \
    scripts/reproduce.R scripts/reproduce.sh
tests/testthat.R:0
tests/testthat/helper-statfarmer.R:0
tests/testthat/test-blup-ranking.R:0
tests/testthat/test-digital-export.R:0
tests/testthat/test-fixture-mini.R:0
tests/testthat/test-growth-selected-times.R:0
tests/testthat/test-interface-blup-dr.R:0
tests/testthat/test-plant-collapse.R:0
tests/testthat/test-sf-export-gwas.R:0
tests/testthat/test-sf-project-manifest.R:0
tests/testthat/test-sf-qc-report.R:0
tests/testthat/test-sf-repeatability.R:0
tests/testthat/test-sf-repeatability-reml.R:0
tests/testthat/test-sf-run.R:0
tests/testthat/test-spatial-residualize.R:0
tests/testthat/test-trait-reduction.R:0
scripts/reproduce.R:0
scripts/reproduce.sh:0

$ grep -rn "ROADMAP" tests/testthat.R tests/testthat/*.R scripts/reproduce.R
(none)
```

There is no `.github/` directory, no `Makefile` and no `justfile`, so no CI
job runs the guard either. The gate is therefore indifferent to `ROADMAP.md`:
a drifted file leaves it green.

## Measurement 3 — the guard does detect drift

The guard is a real check, only an uncalled one. On base `main`:

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
sections: 39
uniform: 39
nonuniform: 0
Правка : 39
Проверка : 39
Блокер : 39
Следствие : 39
# exit 0
```

After this task's row:

```console
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
sections: 40
uniform: 40
nonuniform: 0
Правка : 40
Проверка : 40
Блокер : 40
Следствие : 40
# exit 0
```

Negative self-check on a copy of base `main`'s `ROADMAP.md` with the first
`Блокер` renamed `Blocker`:

```console
$ sed '0,/^- \*\*Блокер\.\*\*/s//- **Blocker.**/' ROADMAP.md \
    > /tmp/opencode/dup1guard/neg/ROADMAP.md
$ cd /tmp/opencode/dup1guard/neg && /opt/R-4.6.1/bin/Rscript \
    /root/development/StatFaRmer/scripts/verify_roadmap_fields.R
sections: 39
uniform: 38
nonuniform: 1
Правка : 39
Проверка : 39
Блокер : 38
Следствие : 39
                        section                            labels
 F-ROADMAP-FIELD-TAXONOMY-DUP-1 Правка,Проверка,Blocker,Следствие
Error: all(uniform) is not TRUE
Execution halted
# exit 1
```

So the 39/39 and 40/40 passes are not pass-only no-ops; the mechanism works.

## Named blocker

The enforcement gap is outside a docs diff. Proof command, which returns
nothing:

```console
$ grep -rn verify_roadmap_fields tests/testthat.R tests/testthat \
    scripts/reproduce.R
# no output, exit 1
```

Follow-up for a code task: add the check to `tests/testthat.R` (or a CI job)
and keep a negative fixture — a `ROADMAP.md` copy with one label renamed must
make the gate fail. Until then, drift is caught only by a manual
`Rscript scripts/verify_roadmap_fields.R`.

## Not changed

- No change to `scripts/verify_roadmap_fields.R`; it already fails on drift.
- No R source, test, CI, config or dependency. `renv.lock` untouched.
- This branch adds one `ROADMAP.md` row and this artefact only.

## Risk

- The gate stays green on a drifted `ROADMAP.md`; the four-field taxonomy is
  enforced by convention plus a manual run, not by the repository gate.
- A follow-up code task must wire the guard and prove the negative fixture;
  this docs task records the gap and the command that reproduces it.

# Roadmap worker — 2026-12-09 (run_id column in tabular stage outputs)

## Scope

`docs/plans/*3day*.md` does not exist in this repo, so the worker used
`ROADMAP.md` and `CandidateProgramme/plan/p0-queue.json`. Every StatFaRmer
roadmap row and every lane-S task is `done`, so the next open item is the gap
the previous worker named in `docs/metrics/roadmap-2026-12-09-marker-locus.md`:

> the marker bundle's `assay_id` ... is not compared ... the run does not
> re-read the validation panel row ... The dossier sidecar still trusts the
> published dossier to be internally consistent ...

This step closes the seam those checks share one level lower: the run registry
was compared with the stage JSON files, but the row-level `run_id` inside the
tabular stage outputs was never read. The phenotype export and the GWAS locus
row both carry `run_id` as their first column and are the join key downstream,
so a row copied from another run with every hash re-recorded still verified.
That is the same "only the subject differs" failure the last two steps fixed
for the dossier and the marker.

## Step

- `R/sf_run.R`: `sf_run_verify()` now reads every run-scoped output with a
  `.tsv` or `.csv` suffix and a `run_id` column, and adds one `row_run_id`
  check per file: every value must equal `run$run_id`. A foreign id, a blank or
  an `NA` fails; a table with the column absent is skipped, so the rule is
  about the published contract, not the file name.
- `tests/testthat/test-sf-run.R`: `.sf_run_fixture()` accepts
  `phenotype_run_id` and writes one real row into `phenotypes.csv`;
  `.sf_run_chain()` accepts `gwas_run_id`. The matched test now pins two
  `row_run_id` rows, and a new test pins the two foreign-id cases with the rest
  of the chain still green.
- No new file, no new dependency, no change to `scripts/reproduce.R`: the real
  export and GWAS row already carry the shared id.

## Measurement

Probe `/tmp/opencode/probe-row-run-id.R` builds a fully hash-consistent
four-stage chain, then varies one `run_id` value before any hash is recorded.
Metric: foreign `run_id` rows in tabular stage outputs detected by
`sf_run_verify()`, out of two files.

| Case | before (HEAD) | after |
| --- | --- | --- |
| matched `phenotypes.csv` + `gwas-locus.tsv` | verifies (correct) | verifies (correct) |
| one `phenotypes.csv` row says `other-run` | verifies — **missed** | fails `row_run_id` (phenotype) |
| `gwas-locus.tsv` row says `other-run` | verifies — **missed** | fails `row_run_id` (gwas) |

- baseline: 0 / 2 detected
- after: 2 / 2 detected
- delta: +2
- verdict: gain

False-positive check: `./scripts/reproduce.sh` regenerates the real
`sf-i2-2026-12-08` chain and verifies it end to end; `row_run_id` is `ok` for
`results/exports/project_NO3/phenotypes.csv` and
`results/runs/sf-i2-2026-12-08/gwas-locus.tsv`, and no published hash moves.

## Verification

```sh
Rscript /tmp/opencode/probe-row-run-id.R        # 0 of 2 before, 2 of 2 after
Rscript -e "testthat::test_file('tests/testthat/test-sf-run.R')"
./scripts/reproduce.sh
Rscript tests/testthat.R
```

Targeted file: 63 pass, 0 fail. Full gate:
`[ FAIL 0 | WARN 3 | SKIP 1 | PASS 376 ]`, duration 28.5 s; the three warnings
and the skip are the pre-existing BLUP fixture items.

## Signal

`signal.json` and `docs/metrics/signal-2026-12-09-row-run-id.json`:

- task: I2 assert the run_id column in every tabular stage output
- metric: foreign run_id rows in tabular stage outputs detected (of 2 files)
- baseline: 0
- after: 2
- delta: 2
- verdict: gain

## Decision

Keep. The two tabular outputs are the only run-scoped files that repeat the id
as data rather than metadata, and they are the join key a report uses; reading
one column is cheaper than a future silent cross-run join. No published hash or
artifact byte moves.

Residual risk, not fixed here: a stage output that carries the run id under a
different column name would be skipped by the `run_id` contract; the dossier
sidecar's `source_run_id` is still not compared with the published dossier's
own `locus.run_id`, and the marker `assay_id` still lives in the tidymarkers
namespace, as recorded by the previous worker.

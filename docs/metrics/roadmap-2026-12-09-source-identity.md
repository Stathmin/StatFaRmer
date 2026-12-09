# Roadmap worker — 2026-12-09 (GWAS row vs its cited locus tables)

## Scope

`docs/plans/*3day*.md` does not exist in StatFaRmer or in any ref, so the worker
fell back to `ROADMAP.md` and `CandidateProgramme/plan/p0-queue.json`. Every
StatFaRmer roadmap row and every lane-S queue task is `done`. The next open gap
is the residual risk recorded in
`docs/metrics/roadmap-2026-12-09-evidence-identity.md`: the run-scoped
`gwas-locus.tsv` copies 15 columns from GWASILIY `gwas-loci.tsv`, four facts from
`locus-annotation-v2.tsv`, and records `source_sha256` / `annotation_sha256`,
but `sf_run_verify()` never re-read the cited rows. A copied value edited with
every stage hash re-recorded verified cleanly.

## Step

- `R/sf_run.R` gains `sf_run_locus_fields` (15 copied locus columns) and
  `sf_run_annotation_fields` (4 copied annotation facts).
- `sf_run_verify()` reads the row's `source_table` and `annotation_source`,
  selects the row by `locus_id`, and adds one `gwas_source_identity` /
  `gwas_annotation_identity` check per copied field plus one
  `gwas_source_hash` / `gwas_annotation_hash` check for each recorded digest.
  A missing table, row or column fails. Numeric fields compare with a 1e-9
  relative tolerance because `write.table()` keeps 15 significant digits.
- The `norm()` / `same_value()` helpers were hoisted out of the evidence block
  so both source checks share them.
- `tests/testthat/test-sf-run.R` fixture writes a real two-row `gwas-loci.tsv`
  and `gwas-annotation.tsv`; `.sf_run_chain()` builds the GWAS row from those
  rows. The matched test pins 15 source identity rows, 4 annotation identity
  rows and both hash rows; a new test pins the changed-gene, changed-annotation
  and changed-source-hash cases with the rest of the chain green.

## Measurement

Metric: mismatched copied GWAS source/annotation cases detected, of 3
(`genes`, `gene_test_top_gene`, `source_sha256`), with all stage hashes
re-recorded.

| Run | Detected |
| --- | --- |
| before (text at `R/sf_run.R` 90a2d48) | 0 / 3 |
| after | 3 / 3 |

Before the verifier change the targeted file failed exactly these assertions:
`nrow(source)` 0 vs 15, `nrow(annotation)` 0 vs 4, and no mismatch was detected
(`all(checks$ok)` stayed `TRUE`). After the change the targeted file is green.

Real chain `sf-i2-2026-12-08`:

- checks 66 → 86, all `ok`; the 20 new checks are 15 `gwas_source_identity`,
  4 `gwas_annotation_identity`, `gwas_source_hash`, `gwas_annotation_hash`.
- No artifact byte changes: verification only.

## Verification

```sh
Rscript -e "testthat::test_file('tests/testthat/test-sf-run.R', reporter='summary')"
Rscript -e 'source("R/sf_run.R"); sf_run_verify("results/runs/sf-i2-2026-12-08/run.json")'
Rscript tests/testthat.R
```

Targeted file: 104 assertions, 0 failures. Full gate:
`[ FAIL 0 | WARN 3 | SKIP 1 | PASS 417 ]`; the three warnings are the
pre-existing `fitBlupModels()` convergence warnings in `test-blup-ranking.R`,
the skip is the missing `tmp/probe_blup_soy325.rds`.

Older historical runs (`sf-i2-baseline-2026-12-09`,
`sf-i2-evidence-2026-12-09`, `sf-i2-locus-*`) still fail their phenotype hashes
because they share one regenerated `results/exports/project_NO3` directory;
that is pre-existing and unrelated to this change. The canonical
`sf-i2-2026-12-08` run verifies 86/86.

## Signal

`signal.json`:

- task: I2 assert the GWAS row against its cited locus and annotation tables
- metric: mismatched copied source/annotation cases detected (of 3)
- baseline: 0
- after: 3
- delta: 3
- verdict: gain

## Decision

Keep. The dossier, case study and downstream marker all cite these locus and
annotation columns; hashing the source tables proves which bytes were read, not
that the run row still carries them. Re-reading two rows closes the last
copied-value boundary in the GWAS stage. No published hash or artifact byte
moves.

Residual risk, not fixed here: the dossier sidecar's `source_run_id` is still
not compared with the published dossier's own `locus.run_id`; and the marker
bundle's copied `checks`/`power` values are still not compared with the panel
row.

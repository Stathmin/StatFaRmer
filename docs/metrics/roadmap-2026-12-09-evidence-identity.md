# Roadmap worker — 2026-12-09 (GWAS row ↔ cited locus evidence)

## Scope

`docs/plans/*3day*.md` names only the finished S1–S4 plan and every StatFaRmer
roadmap row and lane-S task is `done`, so the next open item is the gap left by
the evidence join itself: `SF-I2-EVIDENCE` records `evidence_source` and
`evidence_sha256` in the run-scoped `gwas-locus.tsv` and hashes the source table
as a stage input, but `sf_run_verify()` never re-read the cited evidence row.
The eight cited fields and the recorded hash were trusted as column values: an
edited `h2_locus`, or any other cited value, with every stage hash re-recorded
verified cleanly — the same "only the subject differs" failure the last five
steps fixed for the dossier and the marker.

## Step

- `R/sf_run.R`: after reading the first GWAS `.tsv`, `sf_run_verify()` resolves
  the row's `evidence_source`, re-reads that table and selects the row whose
  `locus_id` equals the row's `locus_id`. When the row carries any of
  `sf_run_evidence_fields`, it adds one `gwas_evidence_identity` check per field
  (8: `h2_locus`, `cs_source`, `cs_size`, `cs_pip`, `replication_status`,
  `validate_scan`, `validate_n_years`, `loo_status`) and one
  `gwas_evidence_hash` check for the recorded `evidence_sha256` against the
  actual file digest. A missing source, row or column fails; a row without any
  evidence field is skipped, so legacy runs still verify.
- Numeric fields are compared as numbers with a 1e-9 relative tolerance, because
  `write.table()` writes 15 significant digits while the source table keeps 17;
  text fields and the hash compare exactly. `NA` is compared as the literal
  `"NA"` both ways.
- `tests/testthat/test-sf-run.R`: the fixture writes a real two-row
  `locus-evidence.tsv`, and `.sf_run_chain()` builds the GWAS row from the row
  it cites plus `evidence_source`/`evidence_sha256`. The matched test pins 8
  identity rows and the hash row all `ok`; one new test tampers `h2_locus` and
  then `evidence_sha256`, re-records the gwas/dossier/marker hashes, and asserts
  the rest of the chain stays green.
- No new file, no new dependency, no change to `scripts/reproduce.R`: the real
  chain already carries every field.

## Measurement

Probe `/tmp/opencode/evidence-probe.R` builds a hash-consistent GWAS chain with
a real `locus-evidence.tsv` row, then varies one cited value before any hash is
recorded. Metric: mismatched cited evidence detections by `sf_run_verify()`,
out of two cases.

| Case | before (HEAD) | after |
| --- | --- | --- |
| row matches the cited evidence row | verifies (correct) | verifies (correct) |
| `h2_locus` changed to `0.999` | verifies — **missed** | fails `gwas_evidence_identity` (`h2_locus 0.999 vs evidence 0.10008885619579351`) |
| `evidence_sha256` changed to zeros | verifies — **missed** | fails `gwas_evidence_hash` |

- baseline: 0 / 2 detected
- after: 2 / 2 detected
- delta: +2
- verdict: gain

False-positive check: the real `sf-i2-2026-12-08` chain verifies 66/66
checks, including the 8 `gwas_evidence_identity` rows and the
`gwas_evidence_hash` row, with the published evidence hash
`2ccfa121720e6eb60d5aa6db09df31b7e5c3bce7dcc725b200c9b7b20d4087e5`. No
published hash or artifact byte moves.

## Verification

```sh
Rscript /tmp/opencode/evidence-probe.R            # 2 of 2 after (0 of 2 at HEAD)
Rscript -e "testthat::test_file('tests/testthat/test-sf-run.R')"
Rscript -e 'source("R/sf_run.R"); source("R/sf_rocrate.R"); sf_run_verify("results/runs/sf-i2-2026-12-08/run.json")'
Rscript tests/testthat.R
```

Targeted file: 86 pass, 0 fail. Real chain: 66/66 `ok`. Full gate:
`[ FAIL 0 | WARN 3 | SKIP 1 | PASS 399 ]`; the three warnings and the skip are
the pre-existing BLUP fixture items.

## Signal

`signal.json` and `docs/metrics/signal-2026-12-09-evidence-identity.json`:

- task: I2 assert the GWAS row against the locus-evidence row it cites
- metric: mismatched cited evidence values detected (of 2 cases)
- baseline: 0
- after: 2
- delta: 2
- verdict: gain

## Decision

Keep. The dossier and the case study cite these eight fields; hashing the
evidence table proves which bytes were read, not that the run's row still
carries them. Re-reading one TSV row closes the last copied-value boundary in
the GWAS stage. No published hash or artifact byte moves.

Residual risk, not fixed here: the run row's `source_sha256` /
`annotation_sha256` and the copied `genes`/annotation columns are still not
re-compared with `gwas-loci.tsv` / `locus-annotation-v2.tsv`; the dossier
sidecar's `source_run_id` is still not compared with the published dossier.

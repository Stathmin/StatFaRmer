# Roadmap worker — 2026-12-09 (dossier ↔ GWAS locus identity)

## Scope

`docs/plans/*3day*.md` does not exist in this repo, so the worker used
`ROADMAP.md` and `CandidateProgramme/plan/p0-queue.json`. Every StatFaRmer
roadmap row and every lane-S task is `done`, so the next open item is the one
the previous worker named in `docs/metrics/roadmap-2026-12-09-i2-evidence.md`:

> The dossier stage still checks locus identity only through the sidecar fields,
> not through a cross-stage equality assertion against the GWAS row.

That gap is unblocked, owned by this repo, and weakens the four-tool chain: the
run proves the dossier bytes are unchanged (`dossier_source_hash`) and that the
dossier stage consumed the GWAS output (`chain_link`), but it never asserts the
dossier is about the same locus as the run's GWAS row. A dossier for another
locus passes every existing check.

## Step

- `R/sf_run.R`: `sf_run_verify()` now reads the first run-scoped `.tsv` output
  of the GWAS stage and, for each dossier sidecar, asserts
  `locus_id` and `index_snp` equal the GWAS row. Two `dossier_locus_identity`
  rows per sidecar, one per field; a missing sidecar field or a GWAS table
  without the columns fails instead of passing silently.
- `tests/testthat/test-sf-run.R`: the fixture now writes `index_snp` into the
  GWAS row and the locus fields into the sidecar; `.sf_run_chain()` accepts
  `gwas_locus`, `dossier_locus`, `gwas_snp` and `dossier_snp` so a chain can be
  built with exactly one mismatch. Two new tests pin the two mismatch cases and
  the matched case.
- No new file, no new dependency, no change to `scripts/reproduce.R`: the real
  sidecar already carries both fields.

## Measurement

Probe `/tmp/opencode/locus-identity-probe.R` builds a fully hash-consistent
four-stage chain and varies only the locus identity. Metric: mismatched
dossier↔GWAS identity cases detected by `sf_run_verify()`, out of two fields.

| Case | before (HEAD) | after |
| --- | --- | --- |
| matched locus | verifies (correct) | verifies (correct) |
| `locus_id` differs (`L01` vs `L02`) | verifies — **missed** | fails `dossier_locus_identity` |
| `index_snp` differs (`NC_1_1` vs `NC_1_2`) | verifies — **missed** | fails `dossier_locus_identity` |

- baseline: 0 / 2 detected
- after: 2 / 2 detected
- delta: +2
- verdict: gain

End-to-end on the real chain, `--locus L03` with the L01 Merovingen dossier
(`sf-i2-locus-wrong-2026-12-09`):

- HEAD `sf_run_verify()`: `all ok = TRUE`, 42 checks, 0 failures.
- after: `dossier_locus_identity FALSE` for both fields,
  `Error: run chain is broken`.
- matched control (`sf-i2-locus-2026-12-09`, the real L03 dossier): 44 checks,
  all pass, `run ... verified: export -> gwas -> dossier -> marker`.

False-positive check: on the three existing real runs
(`sf-i2-2026-12-08`, `sf-i2-baseline-2026-12-09`, `sf-i2-evidence-2026-12-09`)
both new `dossier_locus_identity` rows pass. Their remaining failures are the
shared `results/exports/project_NO3` files that this worker's own reproduction
runs overwrote (`sha256`, `manifest_run_id`), not locus identity.

## Verification

```sh
Rscript /tmp/opencode/locus-identity-probe.R
Rscript -e "testthat::test_file('tests/testthat/test-sf-run.R', reporter='summary')"
Rscript tests/testthat.R
./scripts/reproduce.sh --run-id sf-i2-locus-2026-12-09 --date 2026-12-09
./scripts/reproduce.sh --run-id sf-i2-locus-wrong-2026-12-09 --date 2026-12-09 \
  --dossier ../Merovingen/data/dossiers/gwas/soya-field-2026-12-01/all-days_flowering_end_to_ripening_start-L01.json
```

Targeted file: 39 assertions, 0 failures. Full gate:
`[ FAIL 0 | WARN 3 | SKIP 1 | PASS 352 ]`, duration 28.8 s; the three warnings
and the skip are the pre-existing BLUP fixture items. The reproduction prints
44 checks and the identity lines `locus_id ... vs gwas ...` and
`index_snp ... vs gwas ...`.

## Signal

`signal.json` and `docs/metrics/signal-2026-12-09-dossier-locus.json`:

- task: I2 assert dossier ↔ GWAS locus identity in the run verifier
- metric: mismatched dossier↔GWAS identity cases detected (of 2)
- baseline: 0
- after: 2
- delta: 2
- verdict: gain

## Decision

Keep. Two identity fields, read from the artifact the run already carries, make
the chain semantic as well as hash-linked; a wrong-locus dossier now names the
stage, the sidecar and the expected value. Cost is one TSV read inside
verification; no published hash or artifact byte moves.

Residual risk, not fixed here: the marker bundle repeats the locus
(`marker-bundle.json$locus`) and is not compared with the GWAS row; the same
assertion would extend there if the registry needs it. The dossier sidecar
still trusts `dossier.json` to be internally consistent; the run does not
re-read the dossier's own `locus.locus_id` because the copy is hash-pinned to
the Merovingen source, which is the upstream owner of that field.

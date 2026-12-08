# Roadmap worker — 2026-12-09 (I2 consumes the published locus evidence)

## Scope

`docs/plans/*3day*.md` does not exist in this repo, so the worker used
`ROADMAP.md` and `CandidateProgramme/plan/p0-queue.json`. Every StatFaRmer
roadmap row and every lane-S task is `done`, so the next open item is the gap
named in the queue's I2 evidence:

> G1's producer (`R/locus_evidence.R`, GWASILIY `4caec2f`) now exists, but the
> I2 build predates it, so the GWAS stage is still a run-scoped projection of
> `gwas-loci.tsv`.

That gap is unblocked (G1 is `done`), owned by this repo and directly weakens
the four-tool provenance chain: the run carried the locus row and its
annotation, but not the evidence the dossier and case study cite.

## Step

- `R/sf_run.R`: new `sf_run_locus_evidence(evidence_file, locus_id,
  fields = sf_run_evidence_fields)` reads the published
  `locus-evidence.tsv` and returns one locus's cited facts. A missing table, a
  missing column or a missing locus stops the run; there is no silent fallback
  to `gwas-loci.tsv`.
- `scripts/reproduce.R`: the GWAS stage now requires
  `<gwas-dir>/results/tables/locus-evidence.tsv`, joins the eight evidence
  fields by `locus_id`, writes them into the run-scoped `gwas-locus.tsv`, and
  records `evidence_source` plus `evidence_sha256`. The evidence file is a
  stage input, so `sf_run_verify()` checks its hash like every other link; the
  stage notes also carry `h2_locus`, `credible_set` and `replication`.
- `tests/testthat/test-sf-run.R`: pins the join, the field set, the
  missing-locus error and the missing-table error.

Fields carried (published names, unchanged):
`h2_locus, cs_source, cs_size, cs_pip, replication_status, validate_scan,
validate_n_years, loo_status`.

## Measurement

Metric: G1 locus-evidence facts carried and hash-pinned in the run's GWAS
stage, out of the eight cited fields.

| Run | GWAS-stage columns | evidence fields | evidence hash | chain |
| --- | --- | --- | --- | --- |
| before (`sf-i2-baseline-2026-12-09`) | 27 | 0 / 8 | absent | verified |
| after (`sf-i2-evidence-2026-12-09`) | 37 | 8 / 8 | `2ccfa121…` | verified |

- baseline: 0
- after: 8
- delta: +8
- verdict: gain

The carried values for L03 are `h2_locus = 0.100088856…`,
`cs_source = none`, `replication_status = directional_some`,
`validate_scan = yearly_all_markers`, `validate_n_years = 7`,
`loo_status = directional;discordant;no_discovery`. `evidence_sha256` equals
the upstream table hash `2ccfa121720e6eb60d5aa6db09df31b7e5c3bce7dcc725b200
c9b7b20d4087e5` recorded for G1, so the run now proves which evidence bytes it
consumed.

Determinism: a second run with the same inputs and `run_id` produced the same
`gwas-locus.tsv` sha256
`80a958314aa40fc4eed7c97441bdbee5f875d4544d77ca6121a6916292e8bd14`.

## Verification

```sh
Rscript -e "testthat::test_file('tests/testthat/test-sf-run.R', reporter='summary')"
Rscript tests/testthat.R
./scripts/reproduce.sh --run-id sf-i2-evidence-2026-12-09 --date 2026-12-09
```

Targeted file: 27 assertions, 0 failures. Full gate:
`[ FAIL 0 | WARN 3 | SKIP 1 | PASS 340 ]`, duration 32.8 s; the three warnings
and the skip are the pre-existing BLUP fixture items. The reproduction prints
`run sf-i2-evidence-2026-12-09 verified: export -> gwas -> dossier -> marker`
with 22 crate entities (21 before, one new evidence entity) and hash parity
against the plain manifest.

## Signal

`signal.json` and `docs/metrics/signal-2026-12-09-i2-evidence.json`:

- task: I2 carry and hash-pin GWASILIY locus evidence in the run's GWAS stage
- metric: cited locus-evidence fields in the run-scoped GWAS stage (of 8)
- baseline: 0
- after: 8
- delta: 8
- verdict: gain

## Decision

Keep. The four-stage chain now carries the same evidence table the dossier and
case study cite, and a changed evidence table breaks verification by hash.
Cost is one join and one input; no published hash outside the run moves, and
the S1/S4 exports are unchanged.

Residual risk, not fixed here: the evidence table lives in GWASILIY, so the
run records an absolute source path when the two repos are siblings, exactly
like `gwas-loci.tsv` and the annotation already do. The dossier stage still
checks locus identity only through the sidecar fields, not through a
cross-stage equality assertion against the GWAS row; that would be the next
small verification step if the registry needs semantic (not just hash) links.

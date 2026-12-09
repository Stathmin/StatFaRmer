# Roadmap worker — 2026-12-09 (marker ↔ GWAS locus identity)

## Scope

`docs/plans/*3day*.md` does not exist in this repo, so the worker used
`ROADMAP.md` and `CandidateProgramme/plan/p0-queue.json`. Every StatFaRmer
roadmap row and every lane-S task is `done`, so the next open item is the one
the previous worker named in `docs/metrics/roadmap-2026-12-09-dossier-locus.md`:

> The marker bundle repeats the locus (`marker-bundle.json$locus`) and is not
> compared with the GWAS row; the same assertion would extend there if the
> registry needs it.

That gap is unblocked, owned by this repo, and leaves the four-stage chain only
partly semantic: the phenotype, GWAS and dossier stages were tied to one locus,
but the final marker bundle could name another target and still verify, because
its hash was intact and its input links were intact.

## Step

- `R/sf_run.R`: `sf_run_verify()` now reads each run-scoped
  `marker-bundle.json` and asserts `locus.locus_id` and `locus.index_snp`
  equal the GWAS row. Two `marker_locus_identity` rows per bundle, one per
  field; a missing bundle field or a GWAS table without the columns fails
  instead of passing silently.
- `tests/testthat/test-sf-run.R`: the fixture writes a real
  `marker-bundle.json` with `locus.locus_id` and `locus.index_snp`;
  `.sf_run_chain()` accepts `marker_locus` and `marker_snp` so a chain can be
  built with exactly one mismatch. The matched test now pins both marker
  identity rows, and a new test pins the two mismatch cases.
- No new file, no new dependency, no change to `scripts/reproduce.R`: the real
  bundle already carries `locus`.

## Measurement

Probe `/tmp/opencode/marker-identity-probe.R` builds a fully hash-consistent
four-stage chain and varies only the marker locus identity. Metric: mismatched
marker↔GWAS identity cases detected by `sf_run_verify()`, out of two fields.

| Case | before (HEAD) | after |
| --- | --- | --- |
| matched locus | verifies (correct) | verifies (correct) |
| `locus_id` differs (`L01` vs `L02`) | verifies — **missed** | fails `marker_locus_identity` |
| `index_snp` differs (`NC_1_1` vs `NC_1_2`) | verifies — **missed** | fails `marker_locus_identity` |

- baseline: 0 / 2 detected
- after: 2 / 2 detected
- delta: +2
- verdict: gain

False-positive check: every existing real run
(`sf-i2-2026-12-08`, `sf-i2-baseline-2026-12-09`, `sf-i2-evidence-2026-12-09`,
`sf-i2-locus-2026-12-09`, `sf-i2-locus-wrong-2026-12-09`) yields two
`marker_locus_identity` rows, both `ok`. Their remaining failures are the
shared `results/exports/project_NO3` files that earlier worker reproductions
overwrote (`sha256`, `manifest_run_id`) plus the deliberate
`dossier_locus_identity` failure in the wrong-locus control — not marker
identity.

## Verification

```sh
SF_RUN_R=/tmp/opencode/sf_run_head.R Rscript /tmp/opencode/marker-identity-probe.R
SF_RUN_R=R/sf_run.R Rscript /tmp/opencode/marker-identity-probe.R
Rscript -e "testthat::test_file('tests/testthat/test-sf-run.R', reporter='summary')"
Rscript tests/testthat.R
```

Targeted file: 51 assertions, 0 failures. Full gate:
`[ FAIL 0 | WARN 3 | SKIP 1 | PASS 364 ]`, duration 28.5 s; the three warnings
and the skip are the pre-existing BLUP fixture items.

## Signal

`signal.json` and `docs/metrics/signal-2026-12-09-marker-locus.json`:

- task: I2 assert marker ↔ GWAS locus identity in the run verifier
- metric: mismatched marker↔GWAS identity cases detected (of 2)
- baseline: 0
- after: 2
- delta: 2
- verdict: gain

## Decision

Keep. The marker bundle is the last stage that repeats the locus; comparing its
two identity fields to the row the run already carries closes the chain
semantically as well as by hash. Cost is one JSON read inside verification; no
published hash or artifact byte moves.

Residual risk, not fixed here: the marker bundle's `assay_id` (the tidymarkers
panel locus) is a different namespace from the GWAS `locus_id` and is not
compared; the run does not re-read the validation panel row behind
`assay_id` because the panel file is already hash-pinned as a stage input. The
dossier sidecar still trusts the published dossier to be internally
consistent, for the same upstream-ownership reason recorded previously.

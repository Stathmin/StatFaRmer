# Roadmap worker — 2026-12-09 (marker bundle ↔ cited validation panel row)

## Scope

`docs/plans/*3day*.md` does not exist in this repo, so the worker used
`ROADMAP.md` and `CandidateProgramme/plan/p0-queue.json`. Every StatFaRmer
roadmap row and every lane-S task is `done`, so the next open item is the gap
the previous worker named in `docs/metrics/roadmap-2026-12-09-row-run-id.md`:

> the marker `assay_id` still lives in the tidymarkers namespace

The marker bundle copies its assay id, the selected panel locus and all five
primer sequences from the tidymarkers validation panel row, and records that
row's path and `sha256`. The verifier hashed the panel file and compared the
bundle's `locus.locus_id`/`index_snp` with the GWAS row, but it never re-read
the cited panel row. A bundle that named another assay, or carried another
row's primers, with every hash re-recorded verified cleanly — the same "only
the subject differs" failure the last four steps fixed for the dossier and the
marker locus.

## Step

- `R/sf_run.R`: the marker block of `sf_run_verify()` now reads the bundle's
  `source.path` panel CSV, selects the row whose `locus` equals
  `source.panel_locus`, and adds one `marker_panel_identity` row per copied
  identity field (`assay_id`, `panel_locus`, `index_snp`) plus one
  `marker_panel_sequence` row per copied sequence (`AS_ref`, `AS_alt`, `COM`,
  `AS_ref_tailed`, `AS_alt_tailed`). A missing row, field, panel or column
  fails; a bundle without a resolvable cited row fails.
- `tests/testthat/test-sf-run.R`: the fixture panel now carries a real
  `index_snp`, `locus` and the five sequence columns; `.sf_run_chain()` writes a
  real marker bundle (`assay_id`, `source.path`, `source.panel_locus`,
  `sequences`) and accepts `marker_assay`, `marker_panel_locus` and
  `marker_as_ref` to vary one copied value before the hash is recorded. The
  matched test pins 3 identity and 5 sequence rows all `ok`; one new test pins
  the wrong-assay and wrong-sequence cases with the rest of the chain green.
- The existing marker-locus mismatch test now also excludes the panel identity
  row for the wrong-`index_snp` case: a bundle that names another SNP no longer
  agrees with the panel row either.
- No new file, no new dependency, no change to `scripts/reproduce.R`: the real
  bundle already carries the panel path and every copied value.

## Measurement

Probe `/tmp/opencode/probe-marker-panel.R` builds a fully hash-consistent
four-stage chain with a real panel row and a real marker bundle, then varies one
copied value before any hash is recorded. Metric: mismatched marker panel
fields detected by `sf_run_verify()`, out of two cases.

| Case | before (HEAD) | after |
| --- | --- | --- |
| matched bundle + panel row | verifies (correct) | verifies (correct) |
| `assay_id` names another assay | verifies — **missed** | fails `marker_panel_identity` (`assay_id`) |
| `AS_ref` differs from the panel row | verifies — **missed** | fails `marker_panel_sequence` (`AS_ref`) |

- baseline: 0 / 2 detected
- after: 2 / 2 detected
- delta: +2
- verdict: gain

False-positive check: `./scripts/reproduce.sh` regenerates the real
`sf-i2-2026-12-08` chain and verifies it end to end; the 3 identity rows and 5
sequence rows are `ok` with
`all:PC5@ilr2:L02` / `NC_038242.2_5250286_G_T`, and no published hash moves.

## Verification

```sh
Rscript /tmp/opencode/probe-marker-panel-head.R   # 0 of 2 before
Rscript /tmp/opencode/probe-marker-panel.R        # 2 of 2 after
Rscript -e "testthat::test_file('tests/testthat/test-sf-run.R')"
./scripts/reproduce.sh
Rscript tests/testthat.R
```

Targeted file: 75 pass, 0 fail. Full gate:
`[ FAIL 0 | WARN 3 | SKIP 1 | PASS 388 ]`, duration 28.6 s; the three warnings
and the skip are the pre-existing BLUP fixture items.

## Signal

`signal.json` and `docs/metrics/signal-2026-12-09-marker-panel.json`:

- task: I2 assert the marker bundle against the validation panel row it cites
- metric: mismatched marker panel fields detected (of 2 cases)
- baseline: 0
- after: 2
- delta: 2
- verdict: gain

## Decision

Keep. The bundle's primer sequences are the object a wet-lab order is placed
from; hashing the panel proves which bytes were read, not that the bundle's row
is the row those bytes came from. Reading one CSV row is cheaper than a future
primer order for the wrong assay. No published hash or artifact byte moves.

Residual risk, not fixed here: the bundle's copied `checks`/`power` values and
the panel row's `chr`/`bp`/`maf`/`effect` are still not compared; the dossier
sidecar's `source_run_id` is still not compared with the published dossier's own
`locus.run_id`, as recorded by the previous worker.

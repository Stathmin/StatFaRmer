# Roadmap worker — 2026-12-09 (marker bundle ↔ cited panel checks)

## Scope

`docs/plans/*3day*.md` does not exist in this repo, so the worker used
`ROADMAP.md` and `CandidateProgramme/plan/p0-queue.json`. Every lane-S task is
`done` and I2 is still `review`, so the next open item is the gap left after
`SF-I2-MARKER-PANEL`: the marker bundle copies more than its identity and
primers from the validation panel row.

The bundle records the panel path and `sha256` and repeats its design tiers
(`selection_tier`, `design_tier`, `tier`, `design_verdict`), the 15 validation
checks (`failed_checks`, GC/Tm, discrimination, amplicon and PCR product
counts, genome hits) and the five power values. `sf_run_verify()` hashed the
panel file and compared `assay_id`, `panel_locus`, `index_snp` and the five
sequences, but never re-read those claims. A bundle that upgraded a rejected
design or a failing check to a passing one, with every stage hash re-recorded,
verified cleanly. The bundle's `locus.trait`, `locus.chr` and `locus.bp` were
also unread even though the GWAS row it cites carries all three.

## Step

- `R/sf_run.R`:
  - `gwas_locus` now also carries `trait`, `chr` and `bp` from the run-scoped
    GWAS row; `marker_locus_identity` checks `locus_id`, `trait`, `chr`, `bp`
    and `index_snp` (was 2 fields, now 5).
  - The marker block adds one `marker_panel_check` row for every copied
    non-identity panel field: the four tiers, 15 checks and 5 power values
    (24 rows). Numeric comparison uses the same 1e-9 relative tolerance as the
    GWAS identity rows; a missing bundle field, panel column or row fails.
  - `norm()`/`same_value()` moved to function scope so the evidence, source and
    marker blocks share one comparator.
- `tests/testthat/test-sf-run.R`: the fixture panel now carries `trait`,
  `chr`, `bp`, the four tiers, `failed_checks`, 15 check columns and 5 power
  columns; `.sf_run_chain()` writes the bundle's `locus.trait`/`chr`/`bp`,
  `source` tiers, `checks` and `power` and accepts overrides for one field.
  The matched test pins 5 locus-identity and 24 panel-check rows all `ok`; a
  new test pins 8 single-field forgeries (trait, chr, bp, three tiers,
  failed_checks, discrimination) with exactly one failing check each.
- No new file, no new dependency, no change to `scripts/reproduce.R`: the real
  bundle already writes every asserted field (`digits = NA`).

## Baseline → after

| Measure | Baseline | After |
|---|---|---|
| Single-field bundle forgeries detected (of 8) | 0 | 8 |
| Real `sf-i2-2026-12-08` chain checks | 87, 0 failed | 114, 0 failed |
| New real rows | — | 3 `marker_locus_identity`, 24 `marker_panel_check` |
| Full `Rscript tests/testthat.R` | 417 pass | 443 pass, 0 fail, 1 skip |

Commands:

```sh
# baseline: HEAD verifier on the same forgeries (test file at working tree)
Rscript -e 'testthat::set_max_fails(Inf); testthat::test_file("tests/testthat/test-sf-run.R")'
# after
Rscript -e 'source("R/sf_run.R"); source("R/sf_rocrate.R"); x <- sf_run_verify("results/runs/sf-i2-2026-12-08/run.json", stop_on_error = FALSE); cat(nrow(x), sum(!x$ok))'
Rscript tests/testthat.R
```

## Result

Forged marker-bundle copies detected 0/8 → 8/8. On the real run the three new
locus-identity rows and all 24 panel-check rows are `ok`; the chain grows from
87 to 114 checks with no failure. The eight negative cases each fail exactly
one row and leave the rest of the chain green. Full suite 443 pass, 0 fail,
1 skip, 3 warnings (the skip and warnings pre-date this step).

## Skipped / risk

- `locus.ref`/`locus.alt` are still not asserted: `scripts/reproduce.R` derives
  them from `index_snp`, and `index_snp` is already pinned against the panel
  row and the GWAS row, so a separate check would only restate that parse.
- The panel `duplicate_of`, `doom_stage`, `doom_reason` and `profile` columns
  are not copied into the bundle, so there is nothing to assert there.
- The `checks` are asserted against the panel row, not re-computed from the
  primers; recomputing Tm/PCR needs the tidymarkers design code and is out of
  this verifier's lane.

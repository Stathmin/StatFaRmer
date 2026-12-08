# StatFaRmer roadmap

What is planned, in progress or blocked. New work starts here before code.
Status legend: **open**, **in progress**, **done**, **blocked**, **decision**.

## SF-DIGITAL-MOVE — digital phenotype layer (2026-12-08)

**Status: done (2026-12-08).** Owner: worker SF-DIGITAL-MOVE.

Move the soybean digital-phenotype analysis out of GWASILIY (`R/digital_*.R`)
into StatFaRmer as a reproducible, non-Shiny layer: ingest → QC → aggregation by
cultivar and date → reaction norms (BLUP/lm) → growth ILR. StatFaRmer owns the
source of truth and publishes the S1 export consumed by GWASILIY.

- Data: `data/digital-gwas-2025-07-14/` (copied from GWASILIY
  `data/interim/digital/project_2025-07-14_b51-91_soy`, gitignored).
- Code: `R/digital_phenotype.R`; CLI `scripts/sf_export_digital.R`.
- Contract: `sf_export_digital()` writes tidy `unit × trait × time × value`, the
  cultivar curves, trait units and a checksummed manifest with `run_id` and
  schema version.
- Consumer: GWASILIY reads the export through `R/sf_digital_export.R`; the moved
  ingest, value-rule and curve functions were deleted from GWASILIY. Its
  `extract_digital_phenotype()` and `read_digital_cultivar_map()` stay because
  the flowering and stack branches read the same register workbook; that
  boundary is documented in the GWASILIY ROADMAP.
- Deleted from GWASILIY: `read_digital_phenotype()`, `digital_trait_table()`,
  `digital_value_rules()`, `digital_curves_lmer()`, `digital_curves_lm()`,
  `digital_growth_ilr()`, `bind_digital_curves()`, `read_digital_config()` and
  their private curve helpers.
- Evidence: `docs/metrics/sf-digital-move-2026-12-08.md` (row counts, parity
  against the cached GWASILIY targets, 153-locus statement).

Acceptance: export reads in GWASILIY; counts match the current digital targets;
old branch deleted; CI/check green.

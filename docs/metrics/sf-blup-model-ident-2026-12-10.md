# SF-BLUP-MODEL-IDENT — the nested design settles the BLUP model (2026-12-10)

- Task: `SF-BLUP-MODEL-IDENT`, follow-up to `F-SF-BLUP-SOY325-02` and
  `F-SF-BLUP-SOY325-03`.
- Repo: `StatFaRmer`; branch `f-sf-blup-model-ident`, cut from `origin/main`
  (`9d46134`, `merge: docs/f-sf-blup-dr-row-stale-1 into main (steward)`).
- Run: 2026-12-10; single writer on the checkout.
- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`,
  matching the pin the repo check scripts use.
- Packages: `lme4` 2.0.6, `emmeans` 1.11.2.8, `lmerTest` 3.2.1, `jsonlite`
  2.0.0, `testthat` 3.3.2 — no new package installed for this row.
- Model lane: deterministic statistics; no LLM, no LAYA service.

**Finding closure:** the `F-SF-BLUP-MODEL-IDENT-01` record for this finding is
`docs/metrics/f-sf-blup-model-ident-01-2026-12-10.md`; this file remains the
`SF-BLUP-MODEL-IDENT` task record. Reading note: the 851.013 component here is
the combined cultivar+table/batch quantity (the old 618.781 + 240.454 with the
table share relabelled), not an identified genetic variance; the H² from it is a
design H². The spatial-on lane is 243.138 and `h2_entry` 0.814319.

## Decision

**Drop `(1|table_no)` from `fitBlupModels()` when genotype is nested in table.**
The shipped model is now

```text
mean ~ (1|cultivar) + (1|repeat)
```

on the soy-325 screen (treatment absent, spatial off), and the table term stays
whenever genotype and table are crossed (e.g. `project_NO3`, the mini fixture).

Detection is a data fact, not a heuristic: after complete-case filtering, if
every genotype level occurs with exactly one table level, a table main effect is
a linear combination of genotype effects (aliasing). `fitBlupModels()` then sets
`meta$geno_nested_in_table = TRUE`, `meta$include_table_re = FALSE`, omits the
term from the formula, and explains it in `meta$table_re_note`.

### Rejected option: make the table term fixed

The alternative — `~ cultivar + (1|repeat)` with `table_no` as a fixed main
effect, "stating that genotype and table are one quantity" — was rejected. It
is the same model written in a more expensive way:

1. **It is rank deficient by construction.** The fixed design `~ cultivar + table`
   on this screen has 365 columns and rank 325; `lme4` drops 40 aliased columns
   (`tables − 1 = 40`). A fixed table effect has no estimable coefficients here.
2. **It does not identify the reported quantity.** With a fixed table term the
   genotype BLUP still carries an arbitrary per-table offset; only the sum
   `genotype + table` is identified. Reporting the genotype BLUP alone would
   keep the same ridge arbitrariness we are removing, now hidden behind a fixed
   effect.
3. **It cannot change any ranking.** Within a table, a table main effect is
   constant, so within-table BLUP/BLUE rho is exactly 1 whatever the table term
   is. Between tables the term only shifts levels; it adds no information about
   cultivar merit.
4. **It adds no variance component.** The table variance is not estimated, so
   the H² and `var(BLUP)/var(BLUE)` reported from such a fit would either ignore
   the table share (the same answer as dropping, with more parameters) or fall
   back to the ridge split. Dropping is the identified parameterisation.

Dropping the term gives one identified genotype+batch effect, an identified
residual, and a single variance ratio. That is why it is the shipped decision.

## Measurement

```sh
/opt/R-4.6.1/bin/Rscript scripts/verify_blup_model_ident_soy325.R
```

Output (`R version 4.6.1`, repo root, 2.5 s):

```text
== model ==
formula: mean ~ (1|cultivar) + (1|repeat)
geno_nested_in_table: TRUE  include_table_re: FALSE
table_re_note: Omitting (1|table_no): every cultivar occurs on exactly one table_no level, so a table effect is aliased with genotype (not identifiable).
model rows: 975  genotypes: 325  tables: 41

== variance components ==
      grp       vcov
 cultivar 851.013210
   repeat   2.990904
 Residual 186.170197

== heritability ==
r_bar: 3.000000
h2 plot basis: 0.820504
h2 entry mean: 0.932035

== BLUP vs BLUE ==
rho all 325: 1.0000
top-20 overlap: 20 / 20
var(BLUP)/var(BLUE): 0.8687
within-table rho: mean 1.0000  min 1.0000  over 41 tables
```

The script stops with `stopifnot()` if the nesting flag, the absence of the
table component, the 975/325/41 geometry, `vg` 851.013, `r_bar` 3,
`h2_entry` 0.932, rho 1, 20/20 overlap, the 0.869 variance ratio or any
within-table rho moves beyond tolerance.

## Acceptance metrics (325-cultivar screen, identified model)

| item | pre-fix model | shipped model |
|---|---:|---:|
| `(1|table_no)` in formula | yes (aliased) | no |
| cultivar variance `vg` | 618.781 | **851.013** |
| table variance `vt` | 240.454 | **—** (not identified) |
| repeat variance | 2.991 | 2.991 |
| residual variance `ve` | 186.170 | 186.170 |
| `vg + vt` vs no-table `vg` | 859.236 vs 851.013 (0.97% gap) | 851.013 |
| H² plot basis (`fit$h2`) | 0.769 | **0.820504** |
| H² entry mean (`h2_entry`) | 0.909 (from ridge split) | **0.932035** |
| `r_bar` (harmonic, plants/genotype) | 3 | **3** |
| Spearman rho, all 325 | 0.888 | **1.0000** |
| top-20 membership overlap | 14 / 20 | **20 / 20** |
| `var(BLUP)/var(BLUE)` | 0.560 | **0.8687** |
| within-table rho (41 tables) | 1.0000 (41/41) | **1.0000 (41/41)** |

The entry-mean H² is recomputed from the combined cultivar+batch variance:

```text
H2 = 851.013 / (851.013 + 186.170 / 3) = 0.932035
```

`var(BLUP)/var(BLUE) = 0.8687` is now the uniform BLUP shrinkage of a single
identified genotype+batch effect (mean reliability 0.9313, constant because
every cultivar has 3 plants), not the 0.560 artefact of splitting that effect
across two non-identifiable terms. `fit$h2 = 0.8205` is the plot-basis ratio of the
same fit; both bases are reported (see below).

## Code change

`shiny/common/blup_ranking.R`:

- nesting detection after complete cases, with `meta$geno_nested_in_table`,
  `meta$include_table_re` and an explicit `meta$table_re_note`;
- `r_bar` = harmonic mean of plants per genotype from the fitted rows;
- `h2_entry = vg / (vg + ve / r_bar)`, returned beside the existing plot-basis
  `h2` (which is unchanged in meaning); `.sf_blup_fail()` returns `NA` for both
  new fields so the result shape is stable on failure.

`shiny/app/module_blup_ranking.R`: the H² label now states the basis on both
lines:

```text
h2 (plot basis) = 0.8205  (σ²_g / (σ²_g + σ²_e))
H2 (entry mean, r_bar = 3.00) = 0.9320  (σ²_g / (σ²_g + σ²_e / r_bar))
```

## Test

`tests/testthat/test-blup-ranking.R` gains one test: a synthetic 2-table ×
3-cultivar × 3-plant design where every cultivar sits on one table. It asserts
`meta$geno_nested_in_table`, no `table_no` row in `varcomp`, no table term in
the formula, an "aliased" note, identical `vg`/`ve`/BLUPs to a fit on the same
data with the `table_no` column deleted (so no variance is split), and
`h2_entry = vg/(vg + ve/r_bar)` with `r_bar = 3` above `h2`. The committed mini
fixture is crossed (each cultivar on all 3 tables), so the frozen
`blup_geno_mini.expected.rds` is unchanged; the interface contract fixture adds
the two new return names.

```text
/opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-blup-ranking.R")'
FAIL 0 | WARN 0 | SKIP 0 | PASS 55

/opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-interface-blup-dr.R")'
FAIL 0 | WARN 0 | SKIP 0 | PASS 63
```

(The interface count is 63 with `tmp/probe_blup_soy325.rds` present, as in this
run; without the gitignored probe it is `SKIP 1 | PASS 58`.)

Not run: full suite, `R CMD check`, `ci_gate` — per the task lane.

## Consumers of `genotype_table` (all listed, re-run or explicitly named)

| consumer | reads | result |
|---|---|---|
| `shiny/app/module_blup_ranking.R` | `res$genotype_table` table + CSV download, `res$h2` | covered by the two test files (`renderDataTable`/download path unchanged); not launched in a browser here; the H² label now prints both bases |
| `scripts/validate_blup_soy325.R` | `genotype_table$blup/se`, `varcomp`, `h2` | re-ran, exit 0; now fits the pre-fix model explicitly so the frozen SF-BLUP-SOY325 snapshot still reproduces (runtime lines reverted to the committed snapshot) |
| `scripts/verify_blup_edge_shrinkage_soy325.R` | `genotype_table`, `varcomp` | re-ran, exit 0; fits the pre-fix model explicitly for the historical numbers |
| `scripts/verify_blup_h2_basis_soy325.R` | `genotype_table$se`, `h2` | re-ran, exit 0; pre-fix fit explicit, and asserts the new `h2`/`h2_entry` contract on the shipped fit |
| `scripts/verify_soy325_cultivar_count.R` | `genotype_table` | re-ran, exit 0 (325 rows, no `NA` level) |
| `scripts/verify_blup_convergence.R` | `genotype_table` vs frozen RDS | re-ran, exit 0 (mini fixture crossed, model unchanged) |
| `scripts/probe_blup_soy325.R` | `genotype_table` → `tmp/probe_blup_soy325.rds` | re-ran after fixing its stale data path (it pointed at `data/project_…`, the file lives under `data/digital-gwas-2025-07-14/…`), exit 0; the optional probe test in `test-interface-blup-dr.R` now runs |
| `scripts/verify_blup_model_ident_soy325.R` | new: full fit, `varcomp`, `h2`, `h2_entry` | new check script for this row, exit 0 |
| `tests/testthat/test-blup-ranking.R`, `tests/testthat/test-interface-blup-dr.R` | `genotype_table`, return shape | re-ran, 55 and 63 passing |

No other shipped code reads `genotype_table`; `scripts/reproduce.R` consumes the
GWAS `h2_locus` column, not this helper.

## Skipped / risk

- No `ROADMAP.md` row for this branch; the acceptance is the model, the
  artefact and the check script.
- Frozen history was kept on purpose: `docs/metrics/sf-blup-soy325-2026-12-10.md`
  and the two `f-sf-blup-soy325-0*` artefacts now carry a one-line model note
  saying their numbers are the pre-fix model, and their scripts fit that model
  explicitly. If a historical script is deleted later, those numbers stop being
  reproducible.
- The nesting rule keys on the fitted rows. If a genotype's second-table rows
  are all dropped by `NA` in the response, the fit sees it as nested — which is
  correct for the model actually fitted.
- `(1|repeat)` is retained in the identified model; it is not nested in
  genotype or table here (variance 2.991).
- The merged table has no marker or pedigree matrix, so this is design-BLUP,
  not marker-based GBLUP.

# F-SF-BLUP-MODEL-IDENT-01 — the shipped BLUP no longer aliases genotype with table (2026-12-10)

## Finding

Orchestrator finding from `SF-BLUP-MODEL-IDENT`: on the 325-cultivar soy
screen every cultivar sits on exactly one table, so a table main effect is
aliased with genotype. The fixed design `~ cultivar + table` is rank deficient
by `tables − 1 = 40`. The `(1|cultivar) + (1|table_no)` split 618.8 / 240.5 was
therefore a ridge artefact: the two components are one quantity, the sum
859.236 overshoots the no-table cultivar component 851.013 by 0.97%, the table
BLUP correlates −0.9866 with the BLUP − BLUE difference, and the table term
reorders cultivars across tables (overall rho 0.888, top-20 overlap 14/20).

The model fix landed on `f-sf-blup-model-ident` in `d120147` and was merged to
`main` in `13c3cc0`. This record is the measured closure of the finding, plus
the one shipped description that still asserted the old model.

Two corrections from the first version of this record (redteam review):

1. The numbers were labelled "shipped model" but ran with `apply_spatial =
   FALSE`, while the BLUP tab defaults the spatial checkbox to `TRUE`
   (`shiny/app/module_blup_ranking.R:65`). The record now measures both lanes
   and names them.
2. The 851.013 term was called an identified genotype variance. It is not: it
   is the combined **cultivar + table/batch** component. Dropping the term
   removes the arbitrary split and the table-induced reordering, not the
   confounding of genotype with table. The H² values from both lanes are design
   H² (repeatability of the combined effect), not narrow-sense genetic H².

- Task: `F-SF-BLUP-MODEL-IDENT-01`.
- Repo: `StatFaRmer`; branch `docs/f-sf-blup-model-ident-01`, cut from
  `origin/main` `13c3cc0` (`merge: f-sf-blup-model-ident into main
  (steward)`).
- Run: 2026-12-10; single writer on the checkout.
- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1
  (2026-06-24)`, matching `renv.lock` `R.Version` 4.6.1 and the pin in the
  repo check scripts.
- Packages: `lme4` 2.0.6, `emmeans` 1.11.2.8, `lmerTest` 3.2.1, `jsonlite`
  2.0.0, `testthat` 3.3.2 — no package added or changed for this row.
- Model lane: deterministic statistics; no LLM and no LAYA service.

## What the shipped code does now

`shiny/common/blup_ranking.R` (`fitBlupModels()`) builds the design from the
complete-case fitted rows and, when every genotype level occurs with one table
level, sets:

```text
meta$geno_nested_in_table = TRUE
meta$include_table_re     = FALSE
meta$table_re_note        = "Omitting (1|table_no): every cultivar occurs on
                             exactly one table_no level, so a table effect is
                             aliased with genotype (not identifiable)."
```

The formula on the soy-325 screen becomes `mean ~ (1|cultivar) + (1|repeat)`
with spatial off, or `mean_spat_resid ~ (1|cultivar) + (1|repeat)` with the
tab's default spatial stage on. The term is kept when genotype and table are
crossed (e.g. `project_NO3` and the committed mini fixture), and the
singular-after-spatial branch still drops it with its own note.

The BLUP **About** tab (`shiny/app/module_blup_ranking.R`) had kept the old
unconditional sentence `(1|genotype) + treatment FE (≥2 levels) + (1|repeat) +
(1|table_no)`. It now states the crossed/nested rule, so the user-facing model
description matches `meta$table_re_note`:

```text
Model: (1|genotype) + treatment FE (≥2 levels) + (1|repeat). (1|table_no),
when present, is kept only if genotype and table are crossed; it is omitted
when genotype is nested in table (the two effects are aliased).
```

## Measurement — pre-fix defects (spatial off)

```sh
/opt/R-4.6.1/bin/Rscript scripts/verify_blup_edge_shrinkage_soy325.R
```

Output (`R version 4.6.1`, repo root, 3.3 s), pre-fix model fitted explicitly:

```text
== design ==
table levels: collapsed 42  model rows 41
tables: 41  table sizes: 15 - 24  mean 23.78
plants per cultivar: 3 - 3
tables per cultivar: max 1
fixed design ~ cultivar + table: ncol 365  rank 325  deficiency 40
fixed .g + .tab fit: fixed-effect model matrix is rank deficient so dropping 40 columns / coefficients

== variance split ==
shipped (1|cultivar)+(1|table_no): vg 618.781  vt 240.454  sum 859.236
nested (1|table)+(1|table:cultivar): vg 618.782  vt 240.454
no-table (1|cultivar)+(1|repeat):    vg 851.013
relative gap between sum and no-table vg: 0.97 %

== no-table BLUP ==
rho: 1.0000  top-20 overlap: 20 / 20  var(BLUP)/var(BLUE): 0.869

== rank behaviour ==
within-table rho: mean 1.0000  min 1.0000  over 41 tables
cor(BLUP-BLUE, table ranef): -0.9866
cor(table ranef, table mean - grand mean): 0.9993
```

with `rho all 325: 0.888`, `top-20 overlap: 14 / 20` and
`var(BLUP)/var(BLUE): 0.560` in the source block. The script exits 0 and
`stopifnot()`s the design, split, rank and correlation figures, so the defect
reproduces on demand.

## Measurement — identified term, two lanes

```sh
/opt/R-4.6.1/bin/Rscript scripts/verify_blup_model_ident_soy325.R
```

Output (`R version 4.6.1`, repo root, 24.6 s):

```text
== lane A: apply_spatial = FALSE ==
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

== lane B: apply_spatial = TRUE (shipped app default) ==
formula: mean_spat_resid ~ (1|cultivar) + (1|repeat)
spatial_applied: TRUE  include_table_re: FALSE
      grp        vcov
 cultivar 243.1379984
   repeat   0.5440032
 Residual 166.3213574
h2 plot basis: 0.593803
h2 entry mean: 0.814319

ALL CHECKS PASSED
```

`stopifnot()` pins the nesting flag, the absence of the `table_no` component,
975 rows / 325 genotypes / 41 tables, `vg` 851.013, `r_bar` 3, `h2` 0.820504
and `h2_entry` 0.932 on lane A; `spatial_applied` TRUE, `vg` 243.138,
residual 166.321, `h2` 0.593803 and `h2_entry` 0.814319 on lane B; plus rho 1,
20/20 overlap, the 0.8687 variance ratio and every within-table rho. The plot
basis is now pinned too, so 0.820504 cannot drift unpinned.

## What the variance component is and is not

Lane A's 851.013 and lane B's 243.138 are one combined **cultivar + table
(batch)** component. Because genotype is nested in table, no design can assign
the batch share to `table_no` separately: the pre-fix fit split the same
quantity 618.781 / 240.454 (72/28), and the no-table fit carries the sum in one
term (859.236 → 851.013, 0.97% ridge difference). About 28% of the pre-fix
"cultivar" variance was the aliased table share; the no-table fit relabels it,
it does not turn it into genetic variance.

Consequences, stated plainly:

- **Ranking.** Within a table, any table constant drops out, so within-table
  BLUP/BLUE rho is 1.0000 in 41/41 tables on lane A. Across tables the ranking
  compares cultivar + batch; it cannot separate a good cultivar from a
  favourable table.
- **Heritability.** `h2` and `h2_entry` are design H² (repeatability of the
  combined cultivar+batch effect), not narrow-sense genetic H². Lane A gives
  `851.013 / (851.013 + 186.170 / 3) = 0.932035`; lane B gives
  `243.138 / (243.138 + 166.321 / 3) = 0.814319`. Neither should be quoted as
  a genetic parameter.
- **What the fix buys.** One identified parameterisation, no arbitrary 72/28
  allocation, no table term reordering cultivars across tables, and a stable
  within-table ranking. It does not buy a table-free genotype effect.

## Acceptance metrics

| item | pre-fix, spatial off | no-table, spatial off (lane A) | shipped default, spatial on (lane B) |
|---|---:|---:|---:|
| `(1|table_no)` in formula | yes (aliased) | no | no |
| fixed design `~ cultivar + table` rank | 325 / 365 (deficiency 40) | not fitted | not fitted |
| cultivar+batch component | 618.781 + 240.454 split | **851.013** | **243.138** |
| table variance `vt` | 240.454 | — (not identified) | — (not identified) |
| split sum vs one-term component | 859.236 vs 851.013 (0.97%) | 851.013 | 243.138 (lane-specific) |
| repeat variance | 2.991 | 2.991 | 0.544 |
| residual variance `ve` | 186.170 | 186.170 | 166.321 |
| `h2` plot basis | 0.769 | 0.820504 | 0.593803 |
| `h2_entry` entry mean | 0.909 (ridge split) | 0.932035 | 0.814319 |
| Spearman rho, all 325 | 0.888 | **1.0000** | not measured here |
| top-20 membership overlap | 14 / 20 | **20 / 20** | not measured here |
| `var(BLUP)/var(BLUE)` | 0.560 | **0.8687** | not measured here |
| `cor(BLUP − BLUE, table ranef)` | −0.9866 | not applicable (no term) | not applicable (no term) |
| within-table rho | 1.0000 (41/41) | 1.0000 (41/41) | not measured here |

Rank metrics are measured on lane A only. Lane B is the tab's default response
(within-table X/Y residualized) and is reported here for the variance and H²
quantities; its ranking is a different response and is not claimed as a
validation. Both lanes keep the same nesting decision and the same absent
`table_no` term.

## Rejected alternative

A fixed `table_no` main effect was rejected. The design `~ cultivar + table` is
rank deficient by 40 and `lme4` drops those columns, so no table coefficient is
estimable; only the sum `genotype + table` is identified, and reporting the
genotype BLUP alone would keep the same arbitrary per-table offset behind a
fixed effect. Within a table a main effect is constant, so it cannot change
within-table ranking, and it adds no variance component to H² or shrinkage.
Dropping the term is the identified parameterisation for the combined
genotype+batch effect; it does not separate batch from genetic variance.

## Code and test

- `shiny/app/module_blup_ranking.R`: the About sentence now states that
  `(1|table_no)` is kept only when genotype and table are crossed. No logic
  changed; `fitBlupModels()` already carried the nesting detection from
  `d120147`.
- `docs/statfarmer-dr-and-blups-design.md` and
  `docs/statfarmer-dr-blups-handoff.md`: stale-model note beside the original
  design/handoff formula, pointing at this record.
- `scripts/verify_blup_model_ident_soy325.R`: measures lane A and lane B, pins
  `h2`/`h2_entry` in both lanes, and its header names both records.
- `docs/metrics/sf-blup-model-ident-2026-12-10.md`: cross-reference to this
  record plus the combined-component interpretation, so the two records are not
  read as duplicates and 851.013 is not read as genetic variance.
- `ROADMAP.md`: new `F-SF-BLUP-MODEL-IDENT-01` section at the top of the board.
- `tests/testthat/test-blup-ranking.R` (existing nested-design test): a
  synthetic 2-table × 3-cultivar × 3-plant design where every cultivar sits on
  one table asserts `meta$geno_nested_in_table`, no `table_no` row in
  `varcomp`, no table term in the formula, an "aliased" note, identical
  `vg`/`ve`/BLUPs to a fit with the `table_no` column deleted, and
  `h2_entry = vg/(vg + ve/r_bar)` above the plot-basis `h2`.

```text
/opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-blup-ranking.R")'
FAIL 0 | WARN 0 | SKIP 0 | PASS 55

/opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
sections: 49  uniform: 49  nonuniform: 0
```

Not run: full suite, `R CMD check`, `ci_gate` — per the task lane.

## Skipped / risk

- Lane B rank metrics are not measured here; the rank claim (rho 1, 20/20,
  within-table 41/41) is lane A. Do not quote lane B's H² as genetic, and do
  not read 851.013 or 243.138 as a genetic variance.
- The older design notes `docs/statfarmer-dr-and-blups-design.md` and
  `docs/statfarmer-dr-blups-handoff.md` keep the original design formula
  (`+ (1|table_no)`) but now carry a stale-model note beside it, so a reader
  sees the shipped crossed/nested rule without rewriting the design history.
- The historical artefacts `docs/metrics/sf-blup-soy325-2026-12-10.md` and
  `f-sf-blup-soy325-0*` deliberately keep the pre-fix numbers and now carry a
  model note; `scripts/validate_blup_soy325.R` and
  `scripts/verify_blup_edge_shrinkage_soy325.R` fit that model explicitly so
  those numbers stay reproducible.
- The nesting rule keys on the complete-case fitted rows: if a genotype's
  second-table rows are all dropped by `NA` in the response, the fit sees it as
  nested, which is correct for the model actually fitted.
- The merged table has no marker or pedigree matrix, so this is design-BLUP,
  not marker-based GBLUP.

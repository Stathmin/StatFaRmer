# F-SF-BLUP-MODEL-IDENT-01-3 — close record: the shipped lane is the spatial-on lane (2026-12-10)

Board id: `F-SF-BLUP-MODEL-IDENT-01-3`. State: **already implemented on
`origin/main`**, closed here with the seam grep and a re-run; no model code was
re-implemented. The measurement lives in
[`docs/metrics/f-sf-blup-model-ident-01-2026-12-10.md`](f-sf-blup-model-ident-01-2026-12-10.md)
and its ROADMAP row `F-SF-BLUP-MODEL-IDENT-01`; this file is the board-facing
record for the sub-finding that named the default lane.

Interpreter: `/opt/R-4.6.1/bin/Rscript` → 4.6.1 (2026-06-24). Tree:
`chore/statfarmer-20261210-close` from `origin/main` `ff47e02`, clean.

## The seam on `origin/main`

The checkbox that makes spatial residualization the shipped default:

```
$ git show origin/main:shiny/app/module_blup_ranking.R | grep -n 'apply_spatial'
65:          checkboxInput(ns("apply_spatial"), "Spatial residualize (per-table X/Y)", value = TRUE),
210:          apply_spatial = isTRUE(input$apply_spatial),
```

The check script now measures both lanes and sources the live spatial stage:

```
$ git show origin/main:scripts/verify_blup_model_ident_soy325.R | grep -nE 'spatial_residualize|apply_spatial =|lane [AB]|h2_entry'
6:# cultivar+batch variance. Two lanes are measured: apply_spatial = FALSE (the
7:# design comparison used by the SF row) and apply_spatial = TRUE (the BLUP tab
22:source(file.path(common, "spatial_residualize.R"), local = TRUE)
50:  apply_spatial = FALSE,
106:cat("== lane A: apply_spatial = FALSE ==\n")
118:cat("h2 entry mean:", fmt(fit$h2_entry, 6), "\n")
135:stopifnot(abs(fit$h2_entry - 0.932) < 5e-4)
140:# Lane B: the BLUP tab default (apply_spatial = TRUE). Spatial residualize is
151:  apply_spatial = TRUE,
160:cat("\n== lane B: apply_spatial = TRUE (shipped app default) ==\n")
166:cat("h2 entry mean:", fmt(fit_sp$h2_entry, 6), "\n")
174:stopifnot(abs(fit_sp$h2_entry - 0.814319) < 5e-4)
```

Both lanes drop `(1|table_no)` (`stopifnot(!("table_no" %in% varcomp$grp))` at
line 129 and `... %in% vcs$grp` at line 170), so the only difference between
them is the spatial stage.
Commit `68e82f6` (`docs(blup): answer redteam — measure the default spatial lane
and stop billing batch as genetic`) is an ancestor of `origin/main` and is the
change the finding describes.

## The counts the acceptance names

`65` = the checkbox line above; `851.013` = lane A cultivar+batch; `0.932` =
lane A `h2_entry`. Re-run on this tree:

```console
$ TMPDIR=/tmp/opencode/rtmp /opt/R-4.6.1/bin/Rscript scripts/verify_blup_model_ident_soy325.R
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

Lane B is the one a user gets: the module default is `TRUE` and both
`shiny/app/server.R` and `shiny/app/ui.R` source `spatial_residualize.R`, so
the spatial stage is live in the shipped session. The record names it "app
default" in both the artefact and the ROADMAP row; the board guard
`verify_blup_board_claims.R` fails if the label or a lane B quote is dropped
(`lane B quotes: 3 of 3  lane B app default: present`).

## Drift

None. The artefact, the ROADMAP row and the script agree on `851.013` /
`0.932035` (lane A) and `243.138` / `0.814319` (lane B); the numbers above are
the same to the printed precision. Lane B is deliberately not rounded to a
"genetic" reading anywhere — see the companion record
[`f-sf-blup-model-ident-01-4-2026-12-10.md`](f-sf-blup-model-ident-01-4-2026-12-10.md).

Acceptance: the seam exists on `origin/main` (line 65 `value = TRUE`, script
sources `spatial_residualize.R` and fits both lanes); both lanes pass
`stopifnot()`; the counts `65`, `851.013`, `0.932` are present and re-measured;
no drift.

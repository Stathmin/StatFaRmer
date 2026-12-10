# F-SF-BLUP-MODEL-IDENT-ROW-02 — the `h2_entry`/`r_bar` API question was already closed (2026-12-10)

Date: 2026-12-10. Branch: `docs/f-sf-blup-model-ident-row-02`, cut from
`origin/main` `783a0ec` (`merge: docs/f-sf-trait-reduction-soy325-03 into main`).
Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1 (2026-06-24)`,
matching the repo pin. No package added; nothing to record in `DESCRIPTION` or
`renv.lock`. Model lane: deterministic statistics; no LLM, no LAYA.

## Scope

Orchestrator finding from `SF-BLUP-MODEL-IDENT-ROW`: the row still said callers
must derive `h2_entry`/`r_bar` because a decision was pending; the shipped
`fitBlupModels()` returns both (`shiny/common/blup_ranking.R` lines 553-627), so
the text was stale independently of the `(1|table_no)` question.

The board row `F-SF-BLUP-SOY325-03` already carried the closed wording at the
base commit (it names `h2_entry` 0.932035, `r_bar` 3 and says the question is
closed). The stale claim had survived in that row's cited evidence record,
`docs/metrics/f-sf-blup-soy325-03-2026-12-10.md`, which still asked whether the
function should return the pair and told callers to derive it from `varcomp`.
That paragraph is now closed in place; no historical number is removed.

## Code evidence (shipped `fitBlupModels()`)

```
$ grep -n 'h2_entry = NA_real_ \|r_bar = NA_real_' shiny/common/blup_ranking.R
87:    h2_entry = NA_real_,
88:    r_bar = NA_real_
$ sed -n '553,568p' shiny/common/blup_ranking.R
  # Entry-mean H2: vg / (vg + ve / r_bar), r_bar = harmonic mean of plants per
  # genotype (Piepho & Moehring 2007); the plot-basis ratio above omits /r_bar.
  r_i <- as.numeric(table(model_df$.g))
  r_bar <- if (length(r_i) > 0L && sum(1 / r_i) > 0) {
    length(r_i) / sum(1 / r_i)
  } else {
    NA_real_
  }
  ...
  h2_entry <- if (...) as.numeric(vg / (vg + ve / r_bar)) else NA_real_
$ sed -n '625,627p' shiny/common/blup_ranking.R
    h2 = h2,
    h2_entry = h2_entry,
    r_bar = r_bar
  )
```

The roxygen `@return` at line 291 names `h2` (plot basis), `h2_entry`
(entry-mean basis) and `r_bar`, so the contract is documented, not incidental.
Both fields are also `NA_real_` on the failure path, so a caller can always read
the names.

## Measured run

```
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_model_ident_soy325.R
== lane A: apply_spatial = FALSE ==
formula: mean ~ (1|cultivar) + (1|repeat)
geno_nested_in_table: TRUE  include_table_re: FALSE
model rows: 975  genotypes: 325  tables: 41
 cultivar 851.013210 / repeat 2.990904 / Residual 186.170197
r_bar: 3.000000
h2 plot basis: 0.820504
h2 entry mean: 0.932035
rho all 325: 1.0000 / top-20 overlap: 20 / 20
var(BLUP)/var(BLUE): 0.8687 / within-table rho: 1.0000 over 41 tables
== lane B: apply_spatial = TRUE (shipped app default) ==
 cultivar 243.1379984 / repeat 0.5440032 / Residual 166.3213574
h2 plot basis: 0.593803
h2 entry mean: 0.814319
ALL CHECKS PASSED
```

Exit 0. The verifier asserts the shipped contract
`h2_entry = vg/(vg+ve/r_bar)`; the printed `0.932035` and `r_bar: 3.000000`
are the values the finding asks for, on both lanes.

## Acceptance evidence

```
$ grep -c 'callers must derive' docs/metrics/f-sf-blup-soy325-03-2026-12-10.md
0
$ grep -n 'F-SF-BLUP-MODEL-IDENT-ROW-02' docs/metrics/f-sf-blup-soy325-03-2026-12-10.md
... That question is closed (F-SF-BLUP-MODEL-IDENT-ROW-02) ...
$ grep -c '^## ' ROADMAP.md
57                      # 56 at base + this row
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
sections: 57 / uniform: 57 / nonuniform: 0
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_board_claims.R
blup model sections: 1
model decision lines: 0
stale 0.909 sections: 0
model quotes: 2 of 2
lane B quotes: 3 of 3
lane B app default: present
```

The guard counted this row as a second model section until it was narrowed: the
section-ID substring `SF-BLUP-MODEL-IDENT` also matches
`F-SF-BLUP-MODEL-IDENT-ROW-02`. `scripts/verify_blup_board_claims.R` now drops
`SF-BLUP-MODEL-IDENT-ROW` headers before the one-section assertion, and the four
guard tests select `SF-BLUP-MODEL-IDENT-01` explicitly instead of the first
matching header (which is now this row at the top of the file).

```
$ /opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-blup-board-claims.R")'
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 24 ]
```

The row adds the board section `F-SF-BLUP-MODEL-IDENT-ROW-02` at the top and
does not touch any existing section. `F-SF-BLUP-SOY325-03` keeps its closed
wording; the evidence record keeps 0.909/0.769 as the pre-fix aliased-fit lane
already labelled in its model note.

## Diff / risk

Prose edits in two records, the new board section, this record, the guard's
section selector and the four guard tests: no R package source, fixture or data
changed. The guard narrowing keeps the one-definition rule and only stops a
reconciliation row from being misread as a second definition; a duplicated
`SF-BLUP-MODEL-IDENT-01` section still fails. Full gate and `R CMD check` are
not part of this task.

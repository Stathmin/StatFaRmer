# SF-BLUP-DR-ROW — BLUP ranking and trait reduction recorded in the roadmap (2026-12-09)

## Scope

`shiny/common/blup_ranking.R` (`fitBlupModels`) and
`shiny/common/trait_reduction.R` (`reduceTraitsPCA`) were implemented and
tested, but `ROADMAP.md` had no section for them: the only adjacent row was
`S-ICC-UNBALANCED`. This worker adds one backfill section with the four board
fields (правка, проверка, блокер, следствие) and no code change.

Baseline: `git rev-parse --short HEAD` = `a492974`, `git status --porcelain`
empty, `grep -c '^## ' ROADMAP.md` = 20.

After: the same tree plus one new section; `grep -c '^## ' ROADMAP.md` = 21.

## Section quoted verbatim

Heading: `## SF-BLUP-DR-ROW — BLUP ranking and trait reduction on the board (2026-12-09)`

```markdown
## SF-BLUP-DR-ROW — BLUP ranking and trait reduction on the board (2026-12-09)

**Status: done (2026-12-09).** Owner: worker SF-BLUP-DR-ROW.

`shiny/common/blup_ranking.R` and `shiny/common/trait_reduction.R` were
implemented and covered by tests, but `ROADMAP.md` had no row for them; the
only nearby row was `S-ICC-UNBALANCED`. Backfill one section so the board sees
both files, their tests and the gate result. No code change.

- **Правка.** Record the shipped callables. `fitBlupModels(data, trait,
  genotype_var = "cultivar", treatment_var = "treatment",
  repeat_var = "repeat", table_var = "table_no", apply_spatial = TRUE,
  checks = NULL, top_k = 20)` in `shiny/common/blup_ranking.R` fits
  `lme4::lmer` with `(1|genotype)`, treatment FE when there are at least two
  levels, `(1|repeat)` and `(1|table_no)`; it blocks multi-time uncollapsed
  plant × time panels, optionally residualizes spatial trends first, returns
  `genotype_table`, `treatment_table`, `varcomp`, `formula`, `meta`, `h2`
  (plus `success`/`reason` on failure) and ranks genotypes by BLUP, with
  optional Dunnett-vs-checks contrasts. `reduceTraitsPCA(plant_df,
  trait_cols = NULL, n_comp = NULL, scale = TRUE)` in
  `shiny/common/trait_reduction.R` runs a plant × trait `stats::prcomp`,
  strips design IDs and prior PCs, drops zero-variance traits after the
  complete-case filter and binds `PC1..PCn` onto the same plant rows; a plant
  fingerprint rejects a stale PC frame after Growth Summaries refresh.
  Consumers: `shiny/app/module_blup_ranking.R`,
  `shiny/app/module_trait_reduction.R`.
- **Проверка.** `tests/testthat/test-blup-ranking.R` (22 pass, 1 skip:
  `emmeans` absent), `tests/testthat/test-trait-reduction.R` (20 pass) and
  `tests/testthat/test-interface-blup-dr.R` (58 pass, 1 skip: optional
  `tmp/probe_blup_soy325.rds` absent) — 100 pass, 0 fail from
  `testthat::test_file()`; the interface file freezes both public signatures
  and the return shapes against
  `tests/testthat/fixtures/interface_contract.expected.rds`. Full
  `Rscript tests/testthat.R` exits 0 and prints `PASS 431`
  (`[ FAIL 7 | WARN 1 | SKIP 2 | PASS 431 ]`); the 7 failures are pre-existing
  and confined to `test-sf-repeatability.R`, which requires `psych` (not
  installed in this `/opt/R-4.6.1`; environment gap, outside this row).
- **Блокер.** None for this row. `lme4` is installed, so the BLUP path runs.
  `emmeans` is absent, so the Dunnett assertion skips instead of failing; the
  missing `psych` blocks the repeatability suite (`S-ICC-UNBALANCED` /
  `SF-S2-REPEATABILITY`), not BLUP/DR.
- **Следствие.** The board now has one row joining the two shipped helpers,
  their consumer modules and their tests, so a later worker does not
  re-discover them. No API, dependency or behaviour change.
- Evidence: `docs/metrics/sf-blup-dr-roadmap-2026-12-09.md`.

Acceptance: `grep -c '^## ' ROADMAP.md` = 21; this section carries all four
field labels; the full-suite run exits 0 and its pass count is quoted here and
in the evidence file.
```

## Verification

Interpreter: `/opt/R-4.6.1/bin/Rscript --version` → `Rscript (R) version 4.6.1
(2026-06-24)`, matching the repo pin.

Targeted tests (the files covering the two named sources and their adapter):

```sh
/opt/R-4.6.1/bin/Rscript -e 'library(testthat); set_max_fails(Inf);
  for (f in c("tests/testthat/test-blup-ranking.R",
              "tests/testthat/test-trait-reduction.R",
              "tests/testthat/test-interface-blup-dr.R")) test_file(f)'
```

Result: `blup-ranking` 22 pass / 1 skip, `trait-reduction` 20 pass,
`interface-blup-dr` 58 pass / 1 skip → 100 pass, 0 fail, 2 skips. Skips are
`emmeans` absent and the optional `tmp/probe_blup_soy325.rds` probe.

Full suite (acceptance asks for the count):

```sh
/opt/R-4.6.1/bin/Rscript tests/testthat.R
```

Result: exit 0; final line `[ FAIL 7 | WARN 1 | SKIP 2 | PASS 431 ]`.
The 7 failures are all in `test-sf-repeatability.R` and caused by `psych` not
being installed in this environment (`requireNamespace("psych")` = FALSE), so
ICC/bounds come back `NA`. They predate this row and are not touched here;
`psych` absence is reported to the orchestrator as a finding.

Roadmap check:

```sh
grep -c '^## ' ROADMAP.md          # 20 → 21
grep -c '\*\*Правка\.\*\*' ROADMAP.md   # 1
grep -c '\*\*Проверка\.\*\*' ROADMAP.md # 1
grep -c '\*\*Блокер\.\*\*' ROADMAP.md   # 1
grep -c '\*\*Следствие\.\*\*' ROADMAP.md # 1
```

## Skipped / risk

- No `psych` install: fixing the environment was not required by the row, and
  installing packages in `/opt/R-4.6.1` is an environment change outside a
  docs backfill. The repeatability suite stays red until that is done.
- `tests/testthat.R` uses `stop_on_failure = FALSE`, so it exits 0 even with
  failures; the exit-code acceptance is therefore weak on its own, which is why
  the fail count is quoted next to the pass count.
- No ROADMAP row was added for the Shiny modules themselves; the section names
  them as consumers, which keeps the board to one row as requested.

# CHORE-StatFaRmer-20261210 — weekly chore (2026-12-10)

Date: 2026-12-10. Branch: `chore/statfarmer-20261210`, cut from
`docs/f-sf-blup-model-ident-row-02` `db01903` (that branch is `origin/main`
`783a0ec` plus the F-SF-BLUP-MODEL-IDENT-ROW-02 commit). Interpreter:
`/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1 (2026-06-24)`, the repo
pin. No package added; `renv.lock` untouched. Model lane: deterministic
inspection and statistics checks; no LLM, no LAYA.

Housekeeping, not a feature. Ten items, each with one state and one line of
evidence:

| # | Item | State | Evidence |
|---|---|---|---|
| 1 | Tree: branch, dirty count, untracked | fixed (clean) | Start: `docs/f-sf-blup-model-ident-row-02`, `git status --porcelain` empty (0 dirty, 0 untracked). Nothing deleted or switched without a task; the new branch was cut, not forced. |
| 2 | Worktrees: <= 8, no dead directory | not applicable | `git worktree list` = 1 (`/root/development/StatFaRmer`), path exists; budget 8. |
| 3 | Branch debt: every branch ahead of origin/base merged or named | not applicable (none ahead) | 45 local refs; `git rev-list --count origin/main..<branch>` = 0 for all 45 before this package; the two package branches are ahead by their own commits. No unmerged branch with undeclared work. |
| 4 | Junk: ignored/untracked directories > 100 MB | not applicable | `du -sh results data renv tmp` = 17M, 30M, 48K, 16K; none above 100 MB. |
| 5 | Lint/check: each finding fixed or named | not applicable (no linter) | Repo has no lintr config or lint target. Syntax check: `parse()` over 102 R files (R/, shiny/, scripts/, tests/) = 0 errors. |
| 6 | Docs: INDEX covers every doc/ADR, no orphans; vignette count follows policy | fixed | Added `docs/INDEX.md`: 17 guide/design docs, 4 ADRs, 78 metrics artefacts = 99 rows, 100 relative links, 0 broken. No `DESCRIPTION`/`vignettes/`, so the repo is not an R package and has no vignette count to hold. |
| 7 | Artefacts: every metrics file referenced by test/roadmap or marked historical with sha256 | fixed | 72 of 78 are cited by `ROADMAP.md`, tests or scripts (signals are cited through their roadmap record). The 6 uncited files are marked `historical` with sha256 in `docs/INDEX.md` — table below. `data/metrics` does not exist; the artefact store is `docs/metrics`. |
| 8 | README numbers match measured ones | not applicable | `grep -nE '[0-9]{2,}' README.md` finds only the 2023/2025 citation years, one version example (`12.3.1`) and article links; no measured count to reconcile. |
| 9 | No dead script or module; every kept script names its caller | task `CHORE-STATFARMER-20261210-DEAD-RE-VALIDATOR` | All 18 scripts have a caller (roadmap row or artefact); the three "evidence only" scripts are named below. One module is unreachable: `shiny/common/random_effects_validator.R` is never sourced and its `exists()` guard in `model_resolver.R` is always false. Behaviour decision registered as a board row. |
| 10 | Local base branch fast-forwarded to origin/base | fixed | `git fetch origin` then `git branch -f main origin/main`; `main` = `783a0ec`, `git rev-list --count main..origin/main` = 0. |

## Item 7 — the six uncited metrics records

`docs/INDEX.md` marks these `historical` with the sha256 prefix; each was a
finding record whose fix is already merged and whose content is carried by the
named follow-up:

| File | sha256 (16) | Superseded by |
|---|---|---|
| `f-sf-trait-reduction-soy325-04-2026-12-10.md` | `9f4d19ce920c06b0` | pinned `### Verdict sensitivity` block in `sf-trait-reduction-soy325`; guarded by `scripts/verify_trait_reduction_sensitivity.R` |
| `f-testthat-exit-code-path-2026-12-10.md` | `d678ddc516ffe4d8` | fix merged `192fb93`; board row `TESTTHAT-EXIT-CODE` cites both paths |
| `f-testthat-exit-code-path-roadmap-2026-12-10.md` | `f197190e8a3d1dd7` | same row `TESTTHAT-EXIT-CODE`; record explains why no duplicate section |
| `sf-blup-default-lane-claim-guard-2026-12-10.md` | `ec1c43fc3c98d282` | `f-sf-blup-default-lane-claim-guard-01-2026-12-10.md` (cited by the board) |
| `sf-blup-dr-row-stale-2026-12-10.md` | `1161df7df6a9cd13` | `f-sf-blup-dr-row-stale-1-2026-12-10.md` (cited by the board) |
| `sf-blup-model-ident-row-2026-12-10.md` | `1143aa843336d108` | `f-sf-blup-model-ident-row-01` / `-02` records (cited by the board) |

## Item 9 — kept scripts and their callers

`reproduce.R` / `reproduce.sh` (ROADMAP S1–S4 rows), `sf_export_digital.R`
(`SF-DIGITAL-MOVE`), `validate_blup_soy325.R`, `validate_trait_reduction_soy325.R`,
`verify_adr_register.R` (gate + `F-ADR-BACKFILL-2`), `verify_blup_board_claims.R`
(gate), `verify_blup_convergence.R`, `verify_blup_edge_shrinkage_soy325.R`,
`verify_blup_h2_basis_soy325.R`, `verify_blup_model_ident_soy325.R`,
`verify_roadmap_fields.R` (gate), `verify_soy325_cultivar_count.R`,
`verify_trait_reduction_sensitivity.R` (test). Evidence-only scripts are still
called by their record: `icc-unbalanced-compare.R` (`S-ICC-UNBALANCED`),
`probe_blup_soy325.R` (skipped-probe path in `test-interface-blup-dr.R` and the
sidecar plan), `build_plant_curve_mini_fixture.R` (regenerates the tracked
`tests/testthat/fixtures/plant_curve_mini.rds`; called by the sidecar plan).

The dead module is not a script: `shiny/common/random_effects_validator.R` is
never sourced (`grep -rn 'random_effects_validator' shiny` hits only the file),
so `buildValidatedRandomEffects()` never exists at runtime while
`model_resolver.R:114-115` guards on `exists()`. The registered row asks for one
of two decisions: source it and test the changed selection, or delete it and
update `internal/statfarmer-feature-seams.md`.

## Targeted checks

```
$ /opt/R-4.6.1/bin/Rscript scripts/verify_adr_register.R
records: 4 / readme links: 4 / headings: 4/4 / quotes: 5/5 / OK
$ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
sections: 59 / uniform: 59 / nonuniform: 0
$ /opt/R-4.6.1/bin/Rscript scripts/verify_blup_board_claims.R
blup model sections: 1 / model quotes: 2 of 2 / lane B quotes: 3 of 3
$ /opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-blup-board-claims.R")'
[ FAIL 0 | WARN 0 | SKIP 0 | PASS 24 ]
```

## Diff / risk

New `docs/INDEX.md`, two ROADMAP sections (this chore and the registered dead
module), and this record. No R source, test, fixture, data or package change.
The index is hand-maintained and will drift until the next chore unless a new doc
adds its row in the same commit. The registered module row stays open, so the
documented blocking validation is still inactive; that is the one known gap this
audit leaves. Full gate and `R CMD check` are not part of this task.

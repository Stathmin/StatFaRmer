# CHORE-StatFaRmer-20261210 — weekly chore (2026-12-10)

Date: 2026-12-10. Branch: `chore/statfarmer-20261210-rework`, cut from
`origin/main` `4d5f1b0` (the steward merge of the first chore branch). First
pass: `chore/statfarmer-20261210` `55b9881`, based on `origin/main` `783a0ec`.
Interpreter: `/opt/R-4.6.1/bin/Rscript` → `Rscript (R) version 4.6.1
(2026-06-24)`, the repo pin. No package added; `renv.lock` untouched. Model
lane: deterministic inspection and statistics checks; no LLM, no LAYA.

Housekeeping, not a feature. Ten items, each with one state and one line of
evidence:

| # | Item | State | Evidence |
|---|---|---|---|
| 1 | Tree: branch, dirty count, untracked | fixed (clean) | Start of the rework: `chore/statfarmer-20261210-rework` from `origin/main` `4d5f1b0`, `git status --porcelain` empty (0 dirty, 0 untracked). Nothing deleted or switched without a task. |
| 2 | Worktrees: <= 8, no dead directory | not applicable | `git worktree list` = 1 (`/root/development/StatFaRmer`), path exists; budget 8. |
| 3 | Branch debt: every branch ahead of origin/base merged or named | fixed (one named) | 3 local refs, all 0 ahead of `origin/main` (the steward pruned the merged ones). One remote branch is ahead 4: `origin/feat/soy325-temporal-dr-biology` (46 files, 6294 insertions, last commit 2026-11-02, no ROADMAP row) — named as a blocker below. |
| 4 | Junk: ignored/untracked directories > 100 MB | not applicable | `du -sh results data renv tmp` = 17M, 30M, 48K, 16K; none above 100 MB. |
| 5 | Lint/check: each finding fixed or named | not applicable (no linter) | Repo has no lintr config or lint target. Syntax check: `parse()` over 102 R files (R/, shiny/, scripts/, tests/) = 0 errors. |
| 6 | Docs: INDEX covers every doc/ADR, no orphans; vignette count follows policy | fixed | `docs/INDEX.md`: 17 guide/design docs, 4 ADRs, 78 metrics artefacts = 99 rows, 100 relative links, 0 broken. No `DESCRIPTION`/`vignettes/`, so the repo is not an R package and has no vignette count to hold. |
| 7 | Artefacts: every metrics file referenced by test/roadmap or marked historical with sha256 | fixed | 62 of 78 are cited directly by `ROADMAP.md`, a test or a script. The remaining 16 are marked `historical` with sha256 in `docs/INDEX.md` — full table below. `data/metrics` does not exist; the artefact store is `docs/metrics`. |
| 8 | README numbers match measured ones | not applicable | `grep -nE '[0-9]{2,}' README.md` finds only the 2023/2025 citation years, one version example (`12.3.1`) and article links; no measured count to reconcile. |
| 9 | No dead script or module; every kept script names its caller | task `CHORE-STATFARMER-20261210-DEAD-RE-VALIDATOR` | All 17 scripts have a caller (roadmap row, gate or artefact); the three evidence-only scripts are named below. One module is unreachable: `shiny/common/random_effects_validator.R` is never sourced and its `exists()` guard in `model_resolver.R` is always false. Behaviour decision registered as a board row. |
| 10 | Local base branch fast-forwarded to origin/base | fixed | `git fetch origin` then `git branch -f main origin/main`; `main` = `4d5f1b0`, `git rev-list --count main..origin/main` = 0. |

## Rework of the first pass

The review of `55b9881` rejected item 7: `docs/INDEX.md` had an empty sha256
column everywhere and no `historical` rows, because the generator counted
`docs/INDEX.md` itself as a citation for every metrics file it listed. Six
records were called uncited while the index labelled 16 as `docs`; two
superseded-by citations were wrong (the `f-testthat-exit-code-path*` records are
not cited by `TESTTHAT-EXIT-CODE`); numbers drifted (77/99 vs 78/100, 18 vs 17
scripts); the dead-module grep searched contents, so it returned nothing.

Fixed here: the index generator now counts only `ROADMAP.md`, tests and scripts;
any other record is `historical` with sha256 (16 rows). Item 6/7 numbers are the
measured 99 rows / 100 links / 78 artefacts / 16 historical / 62 cited. Item 9
names 17 scripts and states the dead-module proof as `ls` + "no `source()` or
`src()` names it", not a content grep. Item 10 is re-measured against `4d5f1b0`.
Item 3 is re-measured too: the first pass only counted local branches.

## Branch debt — the one branch ahead

```
$ git branch | wc -l
3
$ for b in $(git for-each-ref --format='%(refname:short)' refs/remotes/origin | grep -v HEAD); do
    echo "$b ahead=$(git rev-list --count origin/main..$b)"; done
origin/feat/soy325-temporal-dr-biology ahead=4
origin/main ahead=0
```

`origin/feat/soy325-temporal-dr-biology` is 4 commits ahead of `origin/main`,
last commit `b89f504` 2026-11-02 (`docs: link main-tab plot known issues #15
and #16`). It touches 46 files with 6294 insertions (temporal GS-metric DR,
HortControl biology labels, shared plotting, 10 test files) and has no ROADMAP
row. **Blocker:** it needs an owner decision — add a board row and rebase, or
delete the branch. It is not merged here and this chore does not touch it.

## Item 7 — the sixteen historical records

`docs/INDEX.md` carries these sha256 values. "Historical" means no ROADMAP row,
test or script cites the file directly; each is an audit record whose fix is
merged, or a captured signal quoted by the named roadmap record.

| File | sha256 (16) | Why it is historical |
|---|---|---|
| `f-sf-trait-reduction-soy325-04-2026-12-10.md` | `9f4d19ce920c06b0` | guard + pinned `### Verdict sensitivity` block, tested by `test-trait-reduction-sensitivity.R` |
| `f-testthat-exit-code-path-2026-12-10.md` | `d678ddc516ffe4d8` | fix merged `192fb93`; `TESTTHAT-EXIT-CODE` cites the symlink pair, not this record |
| `f-testthat-exit-code-path-roadmap-2026-12-10.md` | `f197190e8a3d1dd7` | same row; record explains why no duplicate section was added |
| `sf-blup-board-claim-guard-2026-12-10.md` | `122d4aace4f07a07` | cited by `f-sf-blup-board-claim-guard-01-2026-12-10.md`, which the board cites |
| `sf-blup-default-lane-claim-guard-2026-12-10.md` | `ec1c43fc3c98d282` | cited by `f-sf-blup-default-lane-claim-guard-01-2026-12-10.md` |
| `sf-blup-dr-row-stale-2026-12-10.md` | `1161df7df6a9cd13` | cited by `f-sf-blup-dr-row-stale-1-2026-12-10.md` |
| `sf-blup-model-ident-row-2026-12-10.md` | `1143aa843336d108` | cited by `f-sf-blup-model-ident-row-01` / `-02` records |
| `signal-2026-12-08-s1-locale.json` | `d354f7a65786bab3` | captured signal quoted by `roadmap-2026-12-08.md` |
| `signal-2026-12-08-s2-estimability.json` | `866de1224c9bcbb3` | captured signal quoted by `roadmap-2026-12-08.md` |
| `signal-2026-12-09-dossier-locus.json` | `d9cf342514bd10c9` | captured signal quoted by `roadmap-2026-12-09-dossier-locus.md` |
| `signal-2026-12-09-evidence-identity.json` | `72cba70afbb8f424` | captured signal quoted by `roadmap-2026-12-09-evidence-identity.md` |
| `signal-2026-12-09-i2-evidence.json` | `aef2b1702842c01f` | captured signal quoted by `roadmap-2026-12-09-i2-evidence.md` |
| `signal-2026-12-09-marker-locus.json` | `4b80e8625b5f1692` | captured signal quoted by `roadmap-2026-12-09-marker-locus.md` |
| `signal-2026-12-09-marker-panel.json` | `4f7ea5c60f3f252c` | captured signal quoted by `roadmap-2026-12-09-marker-panel.md` |
| `signal-2026-12-09-row-run-id.json` | `2d147d1b92c92ca7` | captured signal quoted by `roadmap-2026-12-09-row-run-id.md` |
| `signal-2026-12-09-s4-locale.json` | `14f6073a9a634848` | captured signal quoted by `roadmap-2026-12-09.md` |

## Item 9 — kept scripts and their callers

17 files. Gate or roadmap callers: `reproduce.R` / `reproduce.sh` (S1–S4 rows),
`sf_export_digital.R` (`SF-DIGITAL-MOVE`), `validate_blup_soy325.R`,
`validate_trait_reduction_soy325.R`, `verify_adr_register.R` (gate),
`verify_blup_board_claims.R` (gate), `verify_blup_convergence.R`,
`verify_blup_edge_shrinkage_soy325.R`, `verify_blup_h2_basis_soy325.R`,
`verify_blup_model_ident_soy325.R`, `verify_roadmap_fields.R` (gate),
`verify_soy325_cultivar_count.R`, `verify_trait_reduction_sensitivity.R`
(test-blup/trait suite). Evidence-only scripts are still called by their record:
`icc-unbalanced-compare.R` (`S-ICC-UNBALANCED`), `probe_blup_soy325.R`
(skipped-probe path in `test-interface-blup-dr.R` and the sidecar plan),
`build_plant_curve_mini_fixture.R` (regenerates the tracked
`tests/testthat/fixtures/plant_curve_mini.rds`; called by the sidecar plan).

The dead module is not a script: `shiny/common/random_effects_validator.R`
exists (`ls`), but no `source()`/`src()` names it and
`grep -rn 'buildValidatedRandomEffects' --include=*.R .` returns only
`shiny/common/model_resolver.R:114-115`, where the call sits behind `exists()`
and can never fire. The registered row asks for one of two decisions: source it
and test the changed selection, or delete it and update
`internal/statfarmer-feature-seams.md`.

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

Rework touches `docs/INDEX.md`, the two ROADMAP rows and this record: no R
source, test, fixture, data or package change. The index counts only direct
citations, so a file cited solely by another doc reads `historical` by design.
The registered module row stays open, so the documented blocking validation is
still inactive; that is the one known gap this audit leaves. Full gate and
`R CMD check` are not part of this task.

# SF-ADR-BACKFILL — architecture decision register backfill

Task: `SF-ADR-BACKFILL`. Repository: StatFaRmer. Branch:
`docs/sf-adr-backfill`, cut from `origin/main` at `0078513` (merge of
`chore/f-testthat-exit-code-path-roadmap`). Date: 2026-12-10. Status: done.

Deterministic documentation work. No LLM and no LAYA service was used. No code,
test, script, config, `renv.lock` or `DESCRIPTION` change; no package installed.

## Interpreter and packages

First command of the run printed the interpreter and matched the repository
pin (`scripts/validate_blup_soy325.R`, `scripts/verify_blup_*.R` and
`scripts/reproduce.sh` invoke `/opt/R-4.6.1/bin/Rscript`):

    $ /opt/R-4.6.1/bin/Rscript --version
    Rscript (R) version 4.6.1 (2026-06-24)

Versions used by the tests the records name, read from the pinned library:
R 4.6.1, lme4 2.0.6, digest 0.6.39, psych 2.6.9, jsonlite 2.0.0. Nothing was
added, so there is no new pin to record.

## Standard chosen

Read on 2026-12-10 from the ADR organisation's current pages
(`adr.github.io`, templates page updated 2026-12-03) plus the two upstream
sources:

| Candidate | What it is | Verdict |
| --- | --- | --- |
| Nygard ADR (2011-11-15) | Title + `Status`, `Context`, `Decision`, `Consequences`; the format that popularised ADRs | **Chosen** |
| MADR 4.0.0 (2024-09-17) | Nygard superset: `Decision Drivers`, `Considered Options`, `Pros and Cons`, `Confirmation`, front-matter metadata | Rejected: duplicates the board's trade-off fields and creates a second place to contradict |
| adr-tools (`npryce/adr-tools`) | CLI that writes Nygard records with numbered filenames and a linked README | Adopted as convention (naming, index, append-only), not as a template and without installing the CLI |
| DRF (`reasoning-formats`) | Schema-first YAML records with a JSON Schema | Rejected: no decision-schema validator in this repo; readers are humans and agents |

`docs/adr/README.md` records the choice, the four-record index and the rules.
The one deviation from adr-tools filenames is the `ADR-` prefix
(`ADR-0001-…`), because the acceptance glob is `docs/adr/ADR-*.md`.

## Deliverables

| Path | sha256 |
| --- | --- |
| `docs/adr/README.md` | `ba0d13190a2912bf65bd249c6308111f039fdbefab8a38a4a5d457b162159e5c` |
| `docs/adr/ADR-0001-s1-six-column-phenotype-contract.md` | `0d77768e838b6e59a0670c3b8638fd8072443d36b3362e5e26234885a0263fbb` |
| `docs/adr/ADR-0002-c-locale-radix-sort.md` | `d3c114a9d5315c72ae438811d4d57fc1f1c0959a8291bd235cb3b31facc0ff37` |
| `docs/adr/ADR-0003-i2-four-stage-run-registry.md` | `31cbcc76b4c121f6f6a5246642b0ffb16b47f80008221993de7df9aaa24767fe` |
| `docs/adr/ADR-0004-reml-icc-unbalanced-scans.md` | `fc750a0523ca2b4aba5cc03f7737e3925891cf1918231eda20852f4457f6b956` |

Plus one new `ROADMAP.md` section, `SF-ADR-BACKFILL`, inserted as the first
row after the status legend.

## Board alignment

Each record quotes the exact heading it comes from; the quotes were compared
with `grep -Fqx` against `ROADMAP.md` and all five match:

| ADR | Code it governs | Test it governs | Quoted ROADMAP heading |
| --- | --- | --- | --- |
| ADR-0001 | `R/sf_export_gwas.R` | `tests/testthat/test-sf-export-gwas.R` | `## SF-S1-GWAS-EXPORT — tidy GWAS phenotype contract (2026-12-08)` |
| ADR-0002 | `R/sf_export_gwas.R`, `R/sf_project_manifest.R` | `tests/testthat/test-sf-export-gwas.R`, `tests/testthat/test-sf-project-manifest.R` | `## SF-S1-LOCALE-DETERMINISM — locale-independent export bytes (2026-12-08)` and `## SF-S4-LOCALE — locale-independent project manifest (2026-12-09)` |
| ADR-0003 | `R/sf_run.R` | `tests/testthat/test-sf-run.R` | `## SF-I2-FULL — four-stage provenance crate (2026-12-08)` |
| ADR-0004 | `R/sf_repeatability_reml.R` | `tests/testthat/test-sf-repeatability-reml.R` | `## S-ICC-UNBALANCED — REML/bootstrap ICC on unbalanced scans (2026-12-08)` |

The records add rationale; they do not restate a different status, number or
outcome than the board. Where the board already measured a result (308 rows
gaining incomplete units, 0.87 bootstrap coverage, 560/560 comparable NO3
keys, 46/46 roadmap field uniformity), the ADR quotes the same value.

## Checks

    $ ls docs/adr/ADR-*.md | wc -l
    4

    $ grep -c '^## ' docs/adr/ADR-*.md      # Status, Context, Decision, Consequences
    4 per file; every section non-empty

    $ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
    sections: 46
    uniform: 46
    nonuniform: 0
    Правка : 46   Проверка : 46   Блокер : 46   Следствие : 46

README links: the four `(ADR-…)` targets each resolve to a file in
`docs/adr/`. Targeted tests, run with the pinned interpreter (not the full
gate):

| Command | Result |
| --- | --- |
| `testthat::test_file("tests/testthat/test-sf-export-gwas.R")` | FAIL 0, WARN 0, SKIP 0, PASS 33 |
| `testthat::test_file("tests/testthat/test-sf-project-manifest.R")` | FAIL 0, WARN 0, SKIP 0, PASS 17 |
| `testthat::test_file("tests/testthat/test-sf-run.R")` | FAIL 0, WARN 0, SKIP 0, PASS 130 |
| `testthat::test_file("tests/testthat/test-sf-repeatability-reml.R")` | FAIL 0, WARN 0, SKIP 0, PASS 29 |

Total 209 assertions, 0 failures, 0 warnings, 0 skips. Runtime 5.1 s for the
first three and 13.4 s for the REML file. The full gate, `R CMD check` and
`ci_gate` were not run; they are the steward's step.

## Notes

- Four decisions, four records, one index. No fifth record for the register
  itself: the README states the template, which is what a meta-record would
  say.
- The register is append-only. Changing one of these decisions needs a new
  record that supersedes the old one.
- Artifact name keeps the task's `2026-12-09` date; the work and the record
  dates are 2026-12-10.

# F-ADR-BACKFILL-2 — gate guard for the ADR register

Task: `F-ADR-BACKFILL-2`. Repository: StatFaRmer. Branch:
`docs/f-adr-backfill-2`, cut from `origin/main` at `34c55b7` (merge of
`docs/sf-adr-backfill`). Date: 2026-12-10. Status: done.

Deterministic documentation/guard work. No LLM and no LAYA service was used.
No ADR record, no ADR decision and no `renv.lock`/`DESCRIPTION` entry changed.

## Gap measured before the change

On `origin/main` (`34c55b7`) the ADR register had no executable check:

    $ git grep -n "docs/adr" origin/main -- scripts tests
    (no output, exit 1)

    $ git grep -n "verify_adr_register" origin/main -- scripts tests
    (no output, exit 1)

`scripts/verify_roadmap_fields.R` opens only `ROADMAP.md`; the acceptance check
`ls docs/adr/ADR-*.md | wc -l` was manual. A renamed record, a dropped README
link, a missing record heading or a renamed board heading left a dead reference
that no test caught.

## Interpreter and packages

First command of the run printed the interpreter and matched the repository pin
(`scripts/validate_blup_soy325.R`, `scripts/verify_blup_*.R` and the check
scripts invoke `/opt/R-4.6.1/bin/Rscript`):

    $ /opt/R-4.6.1/bin/Rscript --version
    Rscript (R) version 4.6.1 (2026-06-24)

`testthat` 3.3.2 was already in the pinned library. No package was installed
or added, so there is no new pin to record.

## What the guard checks

`scripts/verify_adr_register.R` (base R only) is one command, optional first
argument = repository root:

1. **Record glob.** `docs/adr/ADR-*.md` is non-empty and every name matches
   `ADR-NNNN-*.md`; numbers are sequential from `0001` with no gap or reuse.
2. **README index.** Every relative Markdown link in `docs/adr/README.md`
   resolves; every link targets a record in the glob; every record is linked
   exactly once. External `https://` links are skipped.
3. **Headings.** Each record has exactly `Status`, `Context`, `Decision`,
   `Consequences` as its level-2 headings, in that order, and no section body
   is empty.
4. **Board quotes.** Every quoted `> ROADMAP.md: ` line (the backticked value)
   exists verbatim as a line in `ROADMAP.md`; each record quotes at least one.

It runs from the gate entrypoint: `tests/testthat.R` executes it before
`test_dir()` and exits 1 with the guard output when it fails.

## Drift matrix (negative fixtures)

`tests/testthat/test-adr-register.R` copies the live register and injects one
drift at a time; each case exits 1:

| Injected drift | Guard check that fires |
| --- | --- |
| rename `ADR-0001-…md` | dead README link / record not linked |
| remove the `ADR-0004` README row | record not linked from README |
| `## Consequences` → `## Impact` | headings are … not Status,Context,Decision,Consequences |
| rename a quoted `ROADMAP.md` heading | quote not found in ROADMAP.md |

## Measurements

    $ ls docs/adr/ADR-*.md | wc -l
    4

    $ grep -c '^## ' docs/adr/ADR-*.md
    ADR-0001…: 4    ADR-0002…: 4    ADR-0003…: 4    ADR-0004…: 4

    $ grep -h '^> ROADMAP.md: ' docs/adr/ADR-*.md | wc -l
    5

    $ /opt/R-4.6.1/bin/Rscript scripts/verify_adr_register.R
    adr dir: /root/development/StatFaRmer/docs/adr
    records: 4
    readme links: 4
    headings: 4/4 records with Status,Context,Decision,Consequences
    quotes: 5/5 resolve in ROADMAP.md
    OK
    exit=0

    $ /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
    sections: 47
    uniform: 47
    nonuniform: 0
    Правка: 47  Проверка: 47  Блокер: 47  Следствие: 47
    exit=0

Targeted test, with the pinned interpreter (not the full gate):

    $ /opt/R-4.6.1/bin/Rscript -e 'testthat::test_file("tests/testthat/test-adr-register.R")'
    tests 5  passed 15  failed 0  errors 0  warnings 0  skips 0

The full gate (`Rscript tests/testthat.R`), `R CMD check` and `ci_gate` were
not run; they are the steward's step.

## Deliverables

| Path | Change | sha256 |
| --- | --- | --- |
| `scripts/verify_adr_register.R` | new guard | `781f206f662ec6a08d0da799cd0b00fe5ea319b621288eb12725644d5c18328b` |
| `tests/testthat/test-adr-register.R` | positive + four negative fixtures | `e24b4590dbc8b7e2d6020a89fab7ea146bf97f3c80b66bd3ade7e98f9c2693a6` |
| `tests/testthat.R` | runs the guard before `test_dir()` | `130ee7ab15fad381435fca75731ba5599474f94cb12cf42a6bdb71ed4aedd73a` |
| `ROADMAP.md` | new `F-ADR-BACKFILL-2` row (47 sections, all four-field uniform) | `b06c23fc0ab44ff6e701175f19b973b943be7f6b6bc7f158c9b6fe1d5bac776b` |

The board row was added before this artefact, as the task requires.

## Notes

- The guard compares the glob against the README index instead of pinning
  `4`, so an appended record passes once its README row is added, while an
  unindexed record still fails.
- No ADR file was edited. The register stays append-only.

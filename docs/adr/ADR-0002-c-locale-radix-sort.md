# ADR-0002 — sort with radix so output does not depend on the locale

## Status

Accepted. Decided 2026-12-08 (S1) and 2026-12-09 (S4); recorded 2026-12-10.

## Context

S1 and S4 promise byte-identical output for unchanged inputs and the same
`run_id`, because the I2 registry and every downstream link key on the output
`sha256`. Both layers ordered text with the session's `LC_COLLATE`
(`order()`/`sort()`), so the same rows came out in a different order on a
machine with `en_US.UTF-8` than on one with `C`. The roadmap records both
incidents:

> ROADMAP.md: `## SF-S1-LOCALE-DETERMINISM — locale-independent export bytes (2026-12-08)`

> ROADMAP.md: `## SF-S4-LOCALE — locale-independent project manifest (2026-12-09)`

For S1, two exports of `data/project_NO3` with one `run_id` produced different
CSV bytes under `C` and `en_US.UTF-8` although the rows were identical as a
multiset; for S4, a project holding `Zeta.csv` and `alpha.csv` produced two
manifest hashes. A published hash that depends on the reader's locale cannot
travel across machines.

## Decision

Use `method = "radix"` wherever text is ordered for output, because radix
sorting of character vectors runs in the C locale in R. There is one ordering
rule and no new field:

- `R/sf_export_gwas.R`: rows are ordered with
  `order(long$unit, long$trait, long$time, method = "radix")` before
  `write.csv()`.
- `R/sf_project_manifest.R`: the file list is ordered with
  `sort(list.files(project_dir, full.names = FALSE), method = "radix")` before
  paths, bytes and hashes are written.

The rule is pinned in `tests/testthat/test-sf-export-gwas.R` — "row order and
hash are locale-independent" sets `LC_COLLATE` to `C`, then to `en_US.UTF-8`,
exports with one `run_id` and asserts equal `sha256` for `phenotypes.csv` and
`manifest.json` — and in `tests/testthat/test-sf-project-manifest.R` — "project
manifest file order and hash are locale-independent" writes the manifest under
both locales and asserts equal `sha256`, with the file order equal to
`sort(..., method = "radix")`. Both tests state the C-locale order explicitly, so
a regression to `order()` fails instead of passing by accident on a `C` machine.

## Consequences

- Exports and manifests become locale-invariant: S1 went 0/2 → 2/2 and S4 0/1 →
  1/1 on collation-sensitive fixtures.
- No published hash moved: the two real projects already agreed in both locales
  before the change, so `scripts/reproduce.sh` re-verifies export → gwas →
  marker against unchanged bytes.
- Byte order is not linguistic order: `Zeta.csv` sorts before `alpha.csv`. That
  is deliberate — the contract is byte stability, not human collation.
- Any new producer that writes a hashed text artifact must order with
  `method = "radix"` or it reopens the defect. The rule is applied to every
  key of the artifact, not only to file names, because `unit`, `trait` and
  `time` are character keys and collate differently too.

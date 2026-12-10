# StatFaRmer documentation index

Every document and ADR in `docs/`. Metrics artefacts under `docs/metrics/`
name the board row, test or script that cites them; a record cited only by
another document is marked `historical` and carries its sha256 (first 16 hex
digits). Regenerate by hand when a doc is added or removed: one row per file,
no orphans. Last audit: `docs/metrics/chore-statfarmer-2026-12-10.md`.

## Guides, design and task lists

| Document | What it is |
| --- | --- |
| [`docs/app_docs_tasklist.md`](app_docs_tasklist.md) | StatFaRmer Main Application Documentation Task List |
| [`docs/app_guide.md`](app_guide.md) | StatFaRmer Main Application User Guide |
| [`docs/common_docs_tasklist.md`](common_docs_tasklist.md) | StatFaRmer Common Utilities Documentation Task List |
| [`docs/common_guide.md`](common_guide.md) | StatFaRmer Statistical Methods Reference |
| [`docs/idea.md`](idea.md) | StatFaRmer Project Idea |
| [`docs/INDEX.md`](INDEX.md) | StatFaRmer documentation index |
| [`docs/phenotype-export.md`](phenotype-export.md) | Phenotype export and project API (S1-S4) |
| [`docs/plans/2026-12-08-s1-s4-phenotype-api.md`](plans/2026-12-08-s1-s4-phenotype-api.md) | S1-S4 phenotype API — implementation plan |
| [`docs/security_deployment.md`](security_deployment.md) | StatFaRmer Security & Deployment Guide |
| [`docs/soybean-325-analysis-brief.md`](soybean-325-analysis-brief.md) | 325 soybean cultivars — analysis brief |
| [`docs/statfarmer-dr-and-blups-design.md`](statfarmer-dr-and-blups-design.md) | StatFaRmer design: trait dimensionality reduction + side-by-side BLUPs |
| [`docs/statfarmer-dr-blups-handoff.md`](statfarmer-dr-blups-handoff.md) | Handoff: StatFaRmer BLUP + trait DR |
| [`docs/superpowers/plans/2026-10-30-blup-dr-sidecars.md`](superpowers/plans/2026-10-30-blup-dr-sidecars.md) | BLUP + Trait DR Sidecars Implementation Plan |
| [`docs/superpowers/specs/2026-10-30-blup-dr-sidecars-design.md`](superpowers/specs/2026-10-30-blup-dr-sidecars-design.md) | Design: BLUP + trait DR sidecars (approach B) |
| [`docs/tasklist.md`](tasklist.md) | StatFaRmer Development Task List |
| [`docs/wizard_docs_tasklist.md`](wizard_docs_tasklist.md) | Wizard Documentation Task List |
| [`docs/wizard_guide.md`](wizard_guide.md) | StatFaRmer Master Wizard User Guide |

## Architecture decision records

Register: [`docs/adr/README.md`](adr/README.md) — Nygard template, one record per decision.

| ADR | Decision |
| --- | --- |
| [`ADR-0001-s1-six-column-phenotype-contract.md`](adr/ADR-0001-s1-six-column-phenotype-contract.md) | ADR-0001 — S1 exports exactly six phenotype columns |
| [`ADR-0002-c-locale-radix-sort.md`](adr/ADR-0002-c-locale-radix-sort.md) | ADR-0002 — sort with radix so output does not depend on the locale |
| [`ADR-0003-i2-four-stage-run-registry.md`](adr/ADR-0003-i2-four-stage-run-registry.md) | ADR-0003 — one run_id through a four-stage registry |
| [`ADR-0004-reml-icc-unbalanced-scans.md`](adr/ADR-0004-reml-icc-unbalanced-scans.md) | ADR-0004 — REML mixed-model ICC for unbalanced scans |

## Metrics artefacts (`docs/metrics/`)

| Artefact | Cited by | sha256 |
| --- | --- | --- |
| [`chore-statfarmer-2026-12-10.md`](metrics/chore-statfarmer-2026-12-10.md) | ROADMAP |  |
| [`chore-statfarmer-20261210-2026-12-10.md`](metrics/chore-statfarmer-20261210-2026-12-10.md) | ROADMAP |  |
| [`env-emmeans-missing-2026-12-10.md`](metrics/env-emmeans-missing-2026-12-10.md) | ROADMAP |  |
| [`env-emmeans-missing-r1-2026-12-10.md`](metrics/env-emmeans-missing-r1-2026-12-10.md) | ROADMAP |  |
| [`env-emmeans-missing-r2-2026-12-10.md`](metrics/env-emmeans-missing-r2-2026-12-10.md) | ROADMAP |  |
| [`env-emmeans-missing-r3-2026-12-10.md`](metrics/env-emmeans-missing-r3-2026-12-10.md) | ROADMAP |  |
| [`env-psych-missing-2026-12-10.md`](metrics/env-psych-missing-2026-12-10.md) | ROADMAP |  |
| [`f-adr-backfill-2-2026-12-10.md`](metrics/f-adr-backfill-2-2026-12-10.md) | ROADMAP |  |
| [`f-env-emmeans-missing-01-2026-12-10.md`](metrics/f-env-emmeans-missing-01-2026-12-10.md) | ROADMAP |  |
| [`f-env-emmeans-missing-02-2026-12-10.md`](metrics/f-env-emmeans-missing-02-2026-12-10.md) | ROADMAP + scripts |  |
| [`f-env-psych-missing-01-2026-12-10.md`](metrics/f-env-psych-missing-01-2026-12-10.md) | ROADMAP |  |
| [`f-env-psych-missing-02-2026-12-10.md`](metrics/f-env-psych-missing-02-2026-12-10.md) | ROADMAP |  |
| [`f-env-psych-missing-02-r1-2026-12-10.md`](metrics/f-env-psych-missing-02-r1-2026-12-10.md) | ROADMAP |  |
| [`f-env-psych-missing-03-2026-12-10.md`](metrics/f-env-psych-missing-03-2026-12-10.md) | ROADMAP |  |
| [`f-roadmap-field-taxonomy-2026-12-10.md`](metrics/f-roadmap-field-taxonomy-2026-12-10.md) | ROADMAP |  |
| [`f-roadmap-field-taxonomy-dup-1-2026-12-10.md`](metrics/f-roadmap-field-taxonomy-dup-1-2026-12-10.md) | ROADMAP |  |
| [`f-roadmap-field-taxonomy-dup-1-guard-1-2026-12-10.md`](metrics/f-roadmap-field-taxonomy-dup-1-guard-1-2026-12-10.md) | ROADMAP |  |
| [`f-roadmap-field-taxonomy-dup-1-guard-2026-12-10.md`](metrics/f-roadmap-field-taxonomy-dup-1-guard-2026-12-10.md) | ROADMAP |  |
| [`f-roadmap-field-taxonomy-dup-2-2026-12-10.md`](metrics/f-roadmap-field-taxonomy-dup-2-2026-12-10.md) | ROADMAP |  |
| [`f-roadmap-field-taxonomy-dup-2026-12-10.md`](metrics/f-roadmap-field-taxonomy-dup-2026-12-10.md) | ROADMAP + scripts |  |
| [`f-roadmap-field-taxonomy-dup-3-1-2026-12-10.md`](metrics/f-roadmap-field-taxonomy-dup-3-1-2026-12-10.md) | ROADMAP |  |
| [`f-roadmap-field-taxonomy-dup-3-2026-12-10.md`](metrics/f-roadmap-field-taxonomy-dup-3-2026-12-10.md) | ROADMAP |  |
| [`f-roadmap-field-taxonomy-dup-r1-2026-12-10.md`](metrics/f-roadmap-field-taxonomy-dup-r1-2026-12-10.md) | ROADMAP |  |
| [`f-roadmap-field-taxonomy-dup-r2-2026-12-10.md`](metrics/f-roadmap-field-taxonomy-dup-r2-2026-12-10.md) | ROADMAP |  |
| [`f-sf-blup-board-claim-guard-01-2026-12-10.md`](metrics/f-sf-blup-board-claim-guard-01-2026-12-10.md) | ROADMAP |  |
| [`f-sf-blup-convergence-1-2026-12-10.md`](metrics/f-sf-blup-convergence-1-2026-12-10.md) | ROADMAP + scripts |  |
| [`f-sf-blup-convergence-2-2026-12-10.md`](metrics/f-sf-blup-convergence-2-2026-12-10.md) | ROADMAP |  |
| [`f-sf-blup-convergence-2-a-2026-12-10.md`](metrics/f-sf-blup-convergence-2-a-2026-12-10.md) | ROADMAP |  |
| [`f-sf-blup-convergence-2-b-2026-12-10.md`](metrics/f-sf-blup-convergence-2-b-2026-12-10.md) | ROADMAP |  |
| [`f-sf-blup-default-lane-claim-guard-01-2026-12-10.md`](metrics/f-sf-blup-default-lane-claim-guard-01-2026-12-10.md) | ROADMAP |  |
| [`f-sf-blup-default-lane-claim-guard-01-limit-2026-12-10.md`](metrics/f-sf-blup-default-lane-claim-guard-01-limit-2026-12-10.md) | ROADMAP |  |
| [`f-sf-blup-dr-row-stale-1-2026-12-10.md`](metrics/f-sf-blup-dr-row-stale-1-2026-12-10.md) | ROADMAP |  |
| [`f-sf-blup-model-ident-01-2026-12-10.md`](metrics/f-sf-blup-model-ident-01-2026-12-10.md) | ROADMAP + scripts |  |
| [`f-sf-blup-model-ident-01-3-2026-12-10.md`](metrics/f-sf-blup-model-ident-01-3-2026-12-10.md) | ROADMAP |  |
| [`f-sf-blup-model-ident-01-4-2026-12-10.md`](metrics/f-sf-blup-model-ident-01-4-2026-12-10.md) | ROADMAP |  |
| [`f-sf-blup-model-ident-row-01-2026-12-10.md`](metrics/f-sf-blup-model-ident-row-01-2026-12-10.md) | ROADMAP |  |
| [`f-sf-blup-model-ident-row-02-2026-12-10.md`](metrics/f-sf-blup-model-ident-row-02-2026-12-10.md) | ROADMAP |  |
| [`f-sf-blup-soy325-01-2026-12-10.md`](metrics/f-sf-blup-soy325-01-2026-12-10.md) | ROADMAP + scripts |  |
| [`f-sf-blup-soy325-02-2026-12-10.md`](metrics/f-sf-blup-soy325-02-2026-12-10.md) | ROADMAP + scripts |  |
| [`f-sf-blup-soy325-03-2026-12-10.md`](metrics/f-sf-blup-soy325-03-2026-12-10.md) | ROADMAP + scripts |  |
| [`f-sf-trait-reduction-soy325-01-2026-12-10.md`](metrics/f-sf-trait-reduction-soy325-01-2026-12-10.md) | ROADMAP |  |
| [`f-sf-trait-reduction-soy325-02-2026-12-10.md`](metrics/f-sf-trait-reduction-soy325-02-2026-12-10.md) | ROADMAP |  |
| [`f-sf-trait-reduction-soy325-03-2026-12-10.md`](metrics/f-sf-trait-reduction-soy325-03-2026-12-10.md) | ROADMAP |  |
| [`f-sf-trait-reduction-soy325-04-2026-12-10.md`](metrics/f-sf-trait-reduction-soy325-04-2026-12-10.md) | historical | 9f4d19ce920c06b0 |
| [`f-testthat-exit-code-2026-12-10.md`](metrics/f-testthat-exit-code-2026-12-10.md) | ROADMAP |  |
| [`f-testthat-exit-code-path-2026-12-10.md`](metrics/f-testthat-exit-code-path-2026-12-10.md) | historical | d678ddc516ffe4d8 |
| [`f-testthat-exit-code-path-roadmap-2026-12-10.md`](metrics/f-testthat-exit-code-path-roadmap-2026-12-10.md) | historical | f197190e8a3d1dd7 |
| [`i2-full-2026-12-08.md`](metrics/i2-full-2026-12-08.md) | ROADMAP |  |
| [`i2-run-id-2026-12-08.md`](metrics/i2-run-id-2026-12-08.md) | ROADMAP |  |
| [`roadmap-2026-12-08.md`](metrics/roadmap-2026-12-08.md) | ROADMAP |  |
| [`roadmap-2026-12-09-dossier-locus.md`](metrics/roadmap-2026-12-09-dossier-locus.md) | ROADMAP |  |
| [`roadmap-2026-12-09-evidence-identity.md`](metrics/roadmap-2026-12-09-evidence-identity.md) | ROADMAP |  |
| [`roadmap-2026-12-09-i2-evidence.md`](metrics/roadmap-2026-12-09-i2-evidence.md) | ROADMAP |  |
| [`roadmap-2026-12-09-marker-checks.md`](metrics/roadmap-2026-12-09-marker-checks.md) | ROADMAP |  |
| [`roadmap-2026-12-09-marker-locus.md`](metrics/roadmap-2026-12-09-marker-locus.md) | ROADMAP |  |
| [`roadmap-2026-12-09-marker-panel.md`](metrics/roadmap-2026-12-09-marker-panel.md) | ROADMAP |  |
| [`roadmap-2026-12-09-row-run-id.md`](metrics/roadmap-2026-12-09-row-run-id.md) | ROADMAP |  |
| [`roadmap-2026-12-09-source-identity.md`](metrics/roadmap-2026-12-09-source-identity.md) | ROADMAP |  |
| [`roadmap-2026-12-09.md`](metrics/roadmap-2026-12-09.md) | ROADMAP |  |
| [`roadmap-field-taxonomy-2026-12-10.md`](metrics/roadmap-field-taxonomy-2026-12-10.md) | ROADMAP |  |
| [`s-chore-2026-12-08.md`](metrics/s-chore-2026-12-08.md) | ROADMAP |  |
| [`s-icc-unbalanced-2026-12-08.md`](metrics/s-icc-unbalanced-2026-12-08.md) | ROADMAP |  |
| [`s1-export-2026-12-08.md`](metrics/s1-export-2026-12-08.md) | ROADMAP |  |
| [`s2-repeatability-2026-12-08.md`](metrics/s2-repeatability-2026-12-08.md) | ROADMAP |  |
| [`s3-qc-2026-12-08.md`](metrics/s3-qc-2026-12-08.md) | ROADMAP |  |
| [`s4-manifest-2026-12-08.md`](metrics/s4-manifest-2026-12-08.md) | ROADMAP |  |
| [`sf-adr-backfill-2026-12-09.md`](metrics/sf-adr-backfill-2026-12-09.md) | ROADMAP |  |
| [`sf-blup-board-claim-guard-2026-12-10.md`](metrics/sf-blup-board-claim-guard-2026-12-10.md) | historical | 122d4aace4f07a07 |
| [`sf-blup-convergence-2026-12-10.md`](metrics/sf-blup-convergence-2026-12-10.md) | ROADMAP |  |
| [`sf-blup-default-lane-claim-guard-2026-12-10.md`](metrics/sf-blup-default-lane-claim-guard-2026-12-10.md) | historical | ec1c43fc3c98d282 |
| [`sf-blup-dr-roadmap-2026-12-09.md`](metrics/sf-blup-dr-roadmap-2026-12-09.md) | ROADMAP |  |
| [`sf-blup-dr-row-stale-2026-12-10.md`](metrics/sf-blup-dr-row-stale-2026-12-10.md) | historical | 1161df7df6a9cd13 |
| [`sf-blup-model-ident-2026-12-10.md`](metrics/sf-blup-model-ident-2026-12-10.md) | scripts |  |
| [`sf-blup-model-ident-row-2026-12-10.md`](metrics/sf-blup-model-ident-row-2026-12-10.md) | historical | 1143aa843336d108 |
| [`sf-blup-soy325-2026-12-10.md`](metrics/sf-blup-soy325-2026-12-10.md) | ROADMAP + scripts |  |
| [`sf-digital-move-2026-12-08.md`](metrics/sf-digital-move-2026-12-08.md) | ROADMAP |  |
| [`sf-re-validator-decide-2026-12-10.md`](metrics/sf-re-validator-decide-2026-12-10.md) | ROADMAP |  |
| [`sf-trait-reduction-k-decide-2026-12-10.md`](metrics/sf-trait-reduction-k-decide-2026-12-10.md) | ROADMAP |  |
| [`sf-trait-reduction-soy325-2026-12-10.md`](metrics/sf-trait-reduction-soy325-2026-12-10.md) | ROADMAP + tests + scripts |  |
| [`signal-2026-12-08-s1-locale.json`](metrics/signal-2026-12-08-s1-locale.json) | historical | d354f7a65786bab3 |
| [`signal-2026-12-08-s2-estimability.json`](metrics/signal-2026-12-08-s2-estimability.json) | historical | 866de1224c9bcbb3 |
| [`signal-2026-12-09-dossier-locus.json`](metrics/signal-2026-12-09-dossier-locus.json) | historical | d9cf342514bd10c9 |
| [`signal-2026-12-09-evidence-identity.json`](metrics/signal-2026-12-09-evidence-identity.json) | historical | 72cba70afbb8f424 |
| [`signal-2026-12-09-i2-evidence.json`](metrics/signal-2026-12-09-i2-evidence.json) | historical | aef2b1702842c01f |
| [`signal-2026-12-09-marker-locus.json`](metrics/signal-2026-12-09-marker-locus.json) | historical | 4b80e8625b5f1692 |
| [`signal-2026-12-09-marker-panel.json`](metrics/signal-2026-12-09-marker-panel.json) | historical | 4f7ea5c60f3f252c |
| [`signal-2026-12-09-row-run-id.json`](metrics/signal-2026-12-09-row-run-id.json) | historical | 2d147d1b92c92ca7 |
| [`signal-2026-12-09-s4-locale.json`](metrics/signal-2026-12-09-s4-locale.json) | historical | 14f6073a9a634848 |
| [`testthat-exit-code-2026-12-10.md`](metrics/testthat-exit-code-2026-12-10.md) | ROADMAP |  |

# SF-TRAIT-REDUCTION-K-DECIDE — the pre-registered stability rule rejects a single sparse k (2026-12-10)

- Task: `SF-TRAIT-REDUCTION-K-DECIDE`, the decision owed by
  `SF-TRAIT-REDUCTION-SOY325` ("until a stable sparse component count is
  chosen").
- Repo: `StatFaRmer`; branch `chore/sf-trait-reduction-k-decide`, cut from
  `main` (`4d5f1b0`, `merge: chore/statfarmer-20261210 into main (steward)`).
- Run: 2026-12-10; single writer on the checkout.
- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`.
- Packages: `sparsepca` 1.0.0, `rsvd` 2.0.0, `psych` 2.6.9 (already in the pin;
  no package installed for this row).
- Model lane: deterministic statistics; no LLM, no LAYA service.
- Seed: `set.seed(20261210)`, called at the top of the script and stated in its
  header. With `decision: dense` no sparse fit is executed, so the seed only
  guards a future sparse branch; it is fixed now so the choice cannot be
  re-rolled later.

## Claim

`SF-TRAIT-REDUCTION-SOY325` shipped dense PCA and deferred sparse on a stable
component count. No queue row owned that choice. The measured k90 differs by
aggregation (mean 11 at cumulative 0.9137, auc 10, peak 16), and
`reduceTraitsPCA()` has no sparse method. This row fixes the decision before
looking at the numbers again, using the rule below.

## Rule

Registered before the measurement, as the named constant `STABILITY_RULE` and
the constants `SPREAD_CEILING <- 1L`, `CONGRUENCE_FLOOR <- 0.85`,
`SPARSE_ALPHA <- 0.0225` in `scripts/verify_trait_reduction_k_choice.R`.
Verbatim, as printed by the script:

```text
stable iff the mean/auc/peak k90 spread is <= 1, k* = ceiling(mean of the three k90 values), and each sparse PC at k* keeps >= 0.85 congruence with its dense counterpart
```

Basis: SP-SPCA (2026), arXiv:2603.13806, an interpretable and stable
sparse-PCA framework — a component count is usable only when it is stable
across the aggregation summaries and the sparse axes still agree with the dense
ones. The 2026 Nordic spring-wheat multi-sensor study
(doi:10.1016/j.atech.2026.102833) supplies the phenotyping redundancy setting
where fewer, stable axes are the goal. The numeric limits (spread 1, congruence
0.85) are the operational encoding of that stability standard; they were fixed
in the script before the measurement and were not tuned to the result.

## Measurement

```sh
/opt/R-4.6.1/bin/Rscript scripts/verify_trait_reduction_k_choice.R
```

Output (exit 0, 1 min 44 s; repo root):

```text
metric mean: k90 11 cum90 0.9137
metric auc: k90 10 cum90 0.9090
metric peak: k90 16 cum90 0.9068
rule: stable iff the mean/auc/peak k90 spread is <= 1, k* = ceiling(mean of the three k90 values), and each sparse PC at k* keeps >= 0.85 congruence with its dense counterpart
spread: 6
decision: dense
```

| metric | k90 | cum90 | n_complete |
|--------|-----|-------|------------|
| mean   | 11  | 0.9137 | 970 |
| auc    | 10  | 0.9090 | 984 |
| peak   | 16  | 0.9068 | 970 |

`n_complete` is measured by the script (`results$n_complete`), quoted from the
one-off check below. The earlier version of this table said 984 for `mean`,
which is the plant count; the mean collapse has 970 complete cases.

```sh
/opt/R-4.6.1/bin/Rscript -e 'source("scripts/verify_trait_reduction_k_choice.R"); for (z in results) cat(sprintf("n_complete %s: %d\n", z$metric, z$n_complete))'
```

```text
n_complete mean: 970
n_complete auc: 984
n_complete peak: 970
```

The mean and peak rows reproduce `docs/metrics/f-sf-trait-reduction-soy325-02-2026-12-10.md`
(11 / 0.9137 and 16 / 0.9068, peak on 970 complete cases). The auc row prints
`0.9090` here versus the rounded `0.91` in that record; the cut is the same
k = 10, and the difference is only the 4-dp print. No data path changed: the
script reads the same merged table
(`data/digital-gwas-2025-07-14/project_2025-07-14_b51-91_soy/project_2025-07-14_b51-91_soy_merged_table.rds`),
collapses all four `dbscan_cluster` values, and calls the shipped
`reduceTraitsPCA()`.

`spread: 6` fails the first conjunct (6 > 1), so the decision is `dense` and
the congruence conjunct is not evaluated (a failing conjunction needs only one
false term). `k* = 13` is the value the rule would use if the spread passed.

## Decision

**Dense stays; outcome (b).** No reducer code changed. Sparse is rejected for
this table because the k90 cut moves from 10 to 16 with the aggregation
summary, so one sparse component count would be a property of one summary, not
of the screen. The earlier 3-PC sparse benchmark (alpha 0.0225, nnz 5/6/5,
pve3 0.6211, congruence 0.982/0.874/0.896) is a 3-component comparison, not a
stable k*, and is not re-run here.

The parent ROADMAP sentence now states the measured decision, the rule and the
three k90 values, and this row records why sparse is deferred. A later trait
set or aggregation may pass the same rule; the rule is the reopening
condition, not a permanent verdict on sparse PCA.

## Verification

```sh
git diff --stat -- shiny
```

```text
(empty)
```

```sh
grep -c 'until a stable sparse component count is chosen' ROADMAP.md
```

```text
0
```

```sh
grep -c '^## SF-TRAIT-REDUCTION-K-DECIDE' ROADMAP.md
```

```text
1
```

```sh
/opt/R-4.6.1/bin/Rscript tests/testthat.R
```

```text
[ FAIL 0 | WARN 1 | SKIP 0 | PASS 549 ]
```

The `WARN 1` is the pre-existing suite warning; 531 is this row's original
count, and 549 is the rework run on a tree that already contains the 18
`SF-RE-VALIDATOR-DECIDE` assertions merged into `main`. `scripts/verify_roadmap_fields.R`
reports 60/60 sections with all four fields.

## Files

```text
 scripts/verify_trait_reduction_k_choice.R                 | new
 docs/metrics/sf-trait-reduction-k-decide-2026-12-10.md    | new
 ROADMAP.md                                                | parent row + decision row
```

## Limit

The rule is a decision gate on the dense k90 and a congruence check that was
not reached. It does not claim sparse PCA is worse: the existing 0.0225 fit
keeps 5/6/5 traits at 95.4% of the dense 3-PC variance. The gap is that a
single sparse k could not be fixed across aggregations with this table, so
shipping one would hide the sensitivity the parent row documented.

# F-SF-TRAIT-REDUCTION-SOY325-01 — sparse l0 PCA is materially more interpretable than the dense default

Date: 2026-12-10. Branch: `docs/sf-trait-reduction-soy325` (from `main`, head
`7c21d7c`). Task: `F-SF-TRAIT-REDUCTION-SOY325-01`. Owner: stats worker.

## Finding

Dense PC1-PC3 on the real soy-325 table are 59-trait blends: the largest
absolute loading on any of the three axes is 0.295, so no trait reaches the
0.4 salience cutoff. Sparse PCA with an l0 penalty at alpha 0.0225 names 5/6/5
traits and still keeps 95.4% of the dense 3-PC variance (0.6211 vs 0.6512),
with sparse-to-dense congruence 0.982/0.874/0.896. Varimax factor analysis
keeps 53 of 59 salient traits, so it is not the more compact answer.

## Measurement

The claim is produced by the committed generator,
`scripts/validate_trait_reduction_soy325.R`, which is the same command that
writes the parent artefact and `tmp/sf-trait-reduction-soy325-results.json`.
This row re-ran it in an isolated root so the merged artefacts were not
rewritten:

```console
$ cd /tmp/opencode/trait-run
$ ln -s /root/development/StatFaRmer/data data
$ ln -s /root/development/StatFaRmer/shiny shiny
$ cp /root/development/StatFaRmer/scripts/validate_trait_reduction_soy325.R scripts/
$ time /opt/R-4.6.1/bin/Rscript scripts/validate_trait_reduction_soy325.R
wrote /tmp/opencode/trait-run/docs/metrics/sf-trait-reduction-soy325-2026-12-10.md
wrote /tmp/opencode/trait-run/tmp/sf-trait-reduction-soy325-results.json
n_traits 59 n_plants 984 k90 11 cum90 0.9137 pca_s 0.19

real    0m34.437s
$ echo $?
0
```

The regenerated values, read back from the JSON:

```console
$ /opt/R-4.6.1/bin/Rscript -e 'j <- jsonlite::fromJSON("tmp/sf-trait-reduction-soy325-results.json"); ...'
n_traits 59 max_abs_dense_loading 0.29496348 pve3 0.65120099
sparse alpha 0.0225 nnz 5/6/5 pve3 0.62107731
sparse congruence 0.98233746 0.87413287 0.89585092
fa salient_traits 53 pve3 0.63720868
ratio sparse/dense 0.95374135 (95.4%)
k90 11 cum90 0.91374846
```

The regenerated markdown matches the merged artefact line for line except the
runtime line:

```console
$ diff -u /root/development/StatFaRmer/docs/metrics/sf-trait-reduction-soy325-2026-12-10.md docs/metrics/sf-trait-reduction-soy325-2026-12-10.md
--- /root/development/StatFaRmer/docs/metrics/sf-trait-reduction-soy325-2026-12-10.md
+++ docs/metrics/sf-trait-reduction-soy325-2026-12-10.md
@@ -27,7 +27,7 @@
-- Runtime: collapse 33.1 s, reducer 0.1 s, whole command 34.3 s.
+- Runtime: collapse 32.0 s, reducer 0.2 s, whole command 34.2 s.
```

Comparison rows, from the same run:

| method | components | salient traits (abs(loading) >= 0.4) | solution traits | 3-PC variance |
|---|---:|---:|---:|---:|
| dense PCA (shipped) | 3 | 0 per PC (max abs loading 0.295) | 59 | 0.6512 |
| sparse PCA, l0/ZeroNet, alpha = 0.0225 | 3 | 5/6/5 per SPC | 16 | 0.6211 |
| factor analysis, 3 factors, varimax | 3 | 53 traits total | 53 | 0.6372 |
| trait clustering, abs(r) >= 0.3, average linkage | - | - | 4 groups + 3 singletons | not scored |

Selection rule (fixed in the generator, not re-tuned here): on alpha =
0.005, 0.01, 0.015, 0.02, 0.0225, 0.025, 0.03 keep the sparsest valid fit
whose 3-PC variance is at least 95% of the dense 3-PC variance; the verdict
additionally requires support <= 8 per component and congruence >= 0.85. The
verdict-sensitivity table already shows the claim survives the 0.85 floor with
caps 6 and 8 and flips at a 4-trait cap or a 0.90 floor. That table is now
pinned by `F-SF-TRAIT-REDUCTION-SOY325-04`; this row does not duplicate it.

## Why a measurement, not a re-derivation

The numbers are deterministic given the table: the re-run reproduces every
statistical value and differs only in runtime. A second sparse-PCA script would
duplicate the generator's `sparse_fits`/`sens` code, so this row records the
finding with the reproduced run and leaves the generator as the single source.
No shipped default changed: dense PCA stays the deterministic default and the
sparse l0 view stays the interpretable companion.

## Files

- `ROADMAP.md` — one new four-field section for this finding.
- `docs/metrics/f-sf-trait-reduction-soy325-01-2026-12-10.md` — this record.
- No code, data or package change; the generator is unchanged.

## Environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript`, R 4.6.1, matching `renv.lock`.
- Packages: `sparsepca` 1.0.0, `rsvd` 2.0.0, `psych` 2.6.9, all already pinned.
- Model lane: deterministic statistics; no LLM and no LAYA service.

## Limit

Plant-level PCA contains non-genetic table/repeat variation; this validates the
reducer, not a genetic ranking. The sparse l0 problem is nonconvex, so the grid
and the 95% variance floor make the selection reproducible, not globally
optimal. Congruence is an absolute correlation with the dense axes; SPC2 at
0.874 is the reason a 0.90 congruence floor flips the verdict, which the
sensitivity table records.

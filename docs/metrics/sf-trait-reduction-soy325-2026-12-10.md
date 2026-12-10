# SF-TRAIT-REDUCTION-SOY325: trait reduction on the real 325-cultivar soybean screen

**Status:** done (2026-12-10). Deterministic statistics; no LLM, no LAYA.

**Reproduce (repo root):** `
/opt/R-4.6.1/bin/Rscript scripts/validate_trait_reduction_soy325.R`

This one command rewrites this file and
`tmp/sf-trait-reduction-soy325-results.json`.

## Environment

- R 4.6.1 (`/opt/R-4.6.1/bin/Rscript`).
- `sparsepca` 1.0.0 (pinned in `renv.lock`), `rsvd` 2.0.0.
- `psych` 2.6.9 (already in `renv.lock`).

## Data and method

- Source: `data/digital-gwas-2025-07-14/project_2025-07-14_b51-91_soy/project_2025-07-14_b51-91_soy_merged_table.rds` (2976 plant x time rows, 76 columns).
- Numeric PlantEye trait columns offered to the reducer: 62.
- After the reducer's zero-variance filter: **59 traits**. Dropped: `lightness_0_0_percent`, `lightness_100_100_percent`, `saturation_0_0_percent`.
- Collapse: `collapsePlantsBySelectedTimes()` over all dbscan clusters `1, 2, 3, 4` with metric `mean`. One row per plant: **984 plants**; complete cases for PCA: 970.
- Reducer: `reduceTraitsPCA(plant_df, trait_cols = NULL)`; unit-variance scaling.
- 90% stopping rule: first component whose cumulative proportion reaches 0.90.

## Results

- **k = 11 components** for at least 90% variance; cumulative variance at k = **0.9137** (PC10 reaches 0.8968).
- PC1 0.3127, PC2 0.1937, PC3 0.1447; PC1-PC3 cumulative 0.6512.
- Runtime: collapse 33.1 s, reducer 0.1 s, whole command 34.3 s.
- Dense loadings are broad: the largest |loading| on PC1-PC3 is 0.2950, so no trait passes 0.30 on any of the three.
- Contract: `out$meta$trait_cols` contains no design IDs (`unit`, `V.T.R`, `v_t_r`, `cultivar`, `treatment`, `repeat`, `table_no`, `dbscan_cluster`, `timestamp`, `timestamp_group`, `genotype`, `g_alias`, `var`, `label`, `sort_name`, `outlier`); `out$plant_df_with_pcs` has 984 rows (one per plant) and keeps `unit` and `cultivar`. Assertions in the command enforce both.

### Variance table

| component | std_dev | prop_var | cum_prop |
|---|---:|---:|---:|
| PC1 | 4.2955 | 0.3127 | 0.3127 |
| PC2 | 3.3809 | 0.1937 | 0.5065 |
| PC3 | 2.9222 | 0.1447 | 0.6512 |
| PC4 | 2.0442 | 0.0708 | 0.7220 |
| PC5 | 1.7789 | 0.0536 | 0.7757 |
| PC6 | 1.3681 | 0.0317 | 0.8074 |
| PC7 | 1.2901 | 0.0282 | 0.8356 |
| PC8 | 1.1547 | 0.0226 | 0.8582 |
| PC9 | 1.0875 | 0.0200 | 0.8782 |
| PC10 | 1.0465 | 0.0186 | 0.8968 |
| PC11 | 1.0000 | 0.0169 | 0.9137 |

### Dense PC1-PC3 top loadings

| component | trait | loading |
|---|---|---:|
| PC1 | `npci_average` | -0.229 |
| PC1 | `hue_average` | 0.223 |
| PC1 | `psri_0_2_0_percent` | 0.223 |
| PC1 | `npci_0_2_0_percent` | 0.221 |
| PC1 | `hue_125_360_percent` | 0.219 |
| PC1 | `npci_0_2_0_4_percent` | -0.217 |
| PC2 | `ndvi_0_0_15_percent` | 0.239 |
| PC2 | `ndvi_average` | -0.238 |
| PC2 | `hue_50_75_percent` | 0.235 |
| PC2 | `hue_25_50_percent` | 0.233 |
| PC2 | `psri_0_2_4_percent` | 0.229 |
| PC2 | `ndvi_1_0_percent` | 0.227 |
| PC3 | `x3d_leaf_area_mm2` | 0.295 |
| PC3 | `convex_hull_circumference_mm` | 0.292 |
| PC3 | `voxel_volume_total_mm3` | 0.291 |
| PC3 | `projected_leaf_area_mm2` | 0.289 |
| PC3 | `convex_hull_area_mm2` | 0.285 |
| PC3 | `digital_biomass_mm3` | 0.281 |

## 2026 SOTA comparison

Sources followed:

1. SP-SPCA (2026), arXiv:2603.13806, 'An Interpretable and Stable Framework for Sparse Principal Component Analysis'.
2. Nordic spring wheat multi-sensor phenotyping (2026), doi:10.1016/j.atech.2026.102833.

The 2026 methods record treats sparse PCA as the interpretable answer to high-dimensional correlated variables; the 2026 phenotyping record shows the same problem as redundant sensor indices and selects a few distinct traits. Both point away from dense PCA with 59-trait blends. The comparison below uses the same complete-case standardized matrix (970 x 59).

| method | components | salient traits (abs(loading) >= 0.4) | solution traits | 3-PC variance |
|---|---:|---:|---:|---:|
| dense PCA (shipped) | 3 | 0 per PC (max abs loading 0.295) | 59 | 0.6512 |
| sparse PCA, l0/ZeroNet, alpha = 0.0225 | 3 | 5/6/5 per SPC | 16 | 0.6211 |
| factor analysis, 3 factors, varimax | 3 | 53 traits total | 53 | 0.6372 |
| trait clustering, abs(r) >= 0.3, average linkage | - | - | 4 groups + 3 singletons | not scored |

- Sparse stopping rule: on the grid alpha = 0.005, 0.01, 0.015, 0.02, 0.0225, 0.025, 0.03, keep the sparsest valid fit whose 3-PC variance is at least 95% of the dense PCA 3-PC variance. Selected alpha = 0.0225, nonzero loadings 5/6/5, 3-PC variance 0.6211 vs dense 0.6512.
- Sparse PC congruence with dense PC1-PC3: 0.982, 0.874, 0.896 (absolute correlation). The sparse axes recover the dense axes while naming 5/6/5 traits.

### Verdict sensitivity

The 95% variance floor is fixed; only the two post-hoc cutoffs move.

| congruence floor | per-PC support cap | sparse verdict |
|---|---:|---|
| 0.80 | 4 | no |
| 0.85 | 4 | no |
| 0.90 | 4 | no |
| 0.80 | 6 | yes |
| 0.85 | 6 | yes |
| 0.90 | 6 | no |
| 0.80 | 8 | yes |
| 0.85 | 8 | yes |
| 0.90 | 8 | no |

- Sparse verdict holds at congruence 0.85 with support caps 6 and 8, and at 0.80; it flips to no at a 4-trait cap or a 0.90 congruence floor (SPC2 congruence 0.874).
- FA stays non-compact at the 0.4 and 0.5 salient cutoffs (53/59 traits); it would only flip at a 0.898 ratio, which is not a compactness claim.

### Sparse PC1-PC3 loadings

| component | trait | loading |
|---|---|---:|
| SPC1 | `saturation_average_percent` | -1.508 |
| SPC1 | `hue_125_360_percent` | 1.183 |
| SPC1 | `psri_0_2_0_percent` | 0.640 |
| SPC1 | `npci_average` | -0.559 |
| SPC1 | `npci_0_2_0_4_percent` | -0.448 |
| SPC2 | `ndvi_average` | -0.911 |
| SPC2 | `hue_50_75_percent` | 0.809 |
| SPC2 | `ndvi_0_0_15_percent` | 0.766 |
| SPC2 | `ndvi_1_0_percent` | 0.538 |
| SPC2 | `hue_25_50_percent` | 0.379 |
| SPC2 | `psri_0_2_4_percent` | 0.284 |
| SPC3 | `digital_biomass_mm3` | 0.928 |
| SPC3 | `convex_hull_circumference_mm` | 0.613 |
| SPC3 | `x3d_leaf_area_mm2` | 0.543 |
| SPC3 | `projected_leaf_area_mm2` | 0.512 |
| SPC3 | `voxel_volume_total_mm3` | 0.448 |

### Trait clusters

| cluster | n_traits | representative |
|---|---:|---|
| 1 | 26 | `hue_125_360_percent` |
| 2 | 11 | `ndvi_1_0_percent` |
| 3 | 10 | `digital_biomass_mm3` |
| 4 | 9 | `ndvi_0_6_1_percent` |

- Singletons: 3 traits.

## Verdict

**yes - sparse PCA (l0/ZeroNet) gives a materially more interpretable set.** Sparse PCA with an l0 penalty keeps 5/6/5 traits for SPC1-SPC3 and retains 95.4% of the dense 3-PC variance, with congruence 0.98/0.87/0.90. Varimax factor analysis is not more compact: 53 of 59 traits load at least 0.4. Trait clustering gives a compact panel (4 groups + 3 singletons) but no plant scores or variance accounting. Recommendation: keep dense PCA as the deterministic default; ship the sparse l0 view as the interpretable companion once a stable component count is chosen.

## Caveats

- Mean over the four time clusters ignores growth-curve shape; AUC/peak are separate summaries, not extra traits.
- Plant-level PCA contains non-genetic (table/repeat) variation; this validates the reducer, not a genetic ranking.
- The sparse l0 problem is nonconvex; the grid and the 95% variance floor make the selection reproducible, not globally optimal.
- k = 11 is borderline: PC10 reaches 0.8968, so a 0.90 threshold lands on PC11.


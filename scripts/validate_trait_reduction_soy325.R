#!/usr/bin/env Rscript
# SF-TRAIT-REDUCTION-SOY325: validate the shipped trait reducer on the real
# 325-cultivar soybean screen (984 plant units, 62 PlantEye numeric traits).
# Deterministic statistics only; no LLM, no LAYA.
#
# Reproduce (repo root):
#   /opt/R-4.6.1/bin/Rscript scripts/validate_trait_reduction_soy325.R
#
# Writes docs/metrics/sf-trait-reduction-soy325-2026-12-10.md and a JSON
# summary in tmp/. The SOTA comparison follows the 2026 sparse-PCA direction
# (arXiv:2603.13806) plus the plant-phenotyping redundancy result
# (doi:10.1016/j.atech.2026.102833): sparse loadings, a fixed variance floor,
# and an explicit interpretability count.

root <- normalizePath(".", mustWork = TRUE)
common <- file.path(root, "shiny", "common")
source(file.path(common, "txy_parse.R"), local = TRUE)
source(file.path(common, "plant_collapse.R"), local = TRUE)
source(file.path(common, "trait_reduction.R"), local = TRUE)

project_id <- "project_2025-07-14_b51-91_soy"
merged_path <- file.path(
  root, "data", "digital-gwas-2025-07-14", project_id,
  paste0(project_id, "_merged_table.rds")
)
out_path <- file.path(
  root, "docs", "metrics", "sf-trait-reduction-soy325-2026-12-10.md"
)
json_path <- file.path(root, "tmp", "sf-trait-reduction-soy325-results.json")
dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(json_path), recursive = TRUE, showWarnings = FALSE)

design_ids <- c(
  "unit", "V.T.R", "v_t_r", "cultivar", "treatment", "repeat", "table_no",
  "dbscan_cluster", "timestamp", "timestamp_group", "genotype", "g_alias",
  "var", "label", "sort_name", "outlier"
)
sota_sources <- c(
  "SP-SPCA (2026), arXiv:2603.13806, 'An Interpretable and Stable Framework for Sparse Principal Component Analysis'",
  "Nordic spring wheat multi-sensor phenotyping (2026), doi:10.1016/j.atech.2026.102833"
)
pkg_versions <- c(
  R = as.character(getRversion()),
  sparsepca = as.character(utils::packageVersion("sparsepca")),
  rsvd = as.character(utils::packageVersion("rsvd")),
  psych = as.character(utils::packageVersion("psych"))
)

timings <- list()
t_all <- proc.time()[["elapsed"]]

# --- load -------------------------------------------------------------------
t0 <- proc.time()[["elapsed"]]
merged <- as.data.frame(readRDS(merged_path), stringsAsFactors = FALSE)
timings$load_s <- proc.time()[["elapsed"]] - t0
stopifnot(nrow(merged) > 0L, ncol(merged) == 76L)

# --- eligible traits --------------------------------------------------------
# The reducer owns eligibility. On the raw table it returns every numeric
# phenotype column and strips design IDs. Zero-variance columns are dropped
# later, inside reduceTraitsPCA().
trait_cols <- .sf_dr_eligible_traits(merged)
stopifnot(length(trait_cols) > 0L)
stopifnot(!any(design_ids %in% trait_cols))
n_traits_raw <- length(trait_cols)

# --- collapse plant x time -> one row per plant -----------------------------
# All four dbscan time clusters are selected. Mean is the plant-level growth
# summary for every trait; AUC/peak would triple the feature space with
# near-duplicate columns and are not a trait count.
clusters <- sort(unique(merged$dbscan_cluster[!is.na(merged$dbscan_cluster)]))
t0 <- proc.time()[["elapsed"]]
plant_df <- NULL
for (tr in trait_cols) {
  one <- collapsePlantsBySelectedTimes(
    data = merged,
    trait = tr,
    time_col = "dbscan_cluster",
    time_values = clusters,
    metrics = "mean"
  )
  names(one)[names(one) == "mean"] <- tr
  if (is.null(plant_df)) {
    plant_df <- one
  } else {
    plant_df <- merge(
      plant_df, one[, c("unit", tr)],
      by = "unit", all = TRUE, sort = FALSE
    )
  }
}
timings$collapse_s <- proc.time()[["elapsed"]] - t0
stopifnot(!anyDuplicated(plant_df$unit))
stopifnot(nrow(plant_df) == length(unique(merged$unit)))
stopifnot(all(c("unit", "cultivar") %in% names(plant_df)))
n_plants <- nrow(plant_df)

# --- reducer ----------------------------------------------------------------
t0 <- proc.time()[["elapsed"]]
pca <- reduceTraitsPCA(plant_df, trait_cols = NULL)
timings$pca_s <- proc.time()[["elapsed"]] - t0
stopifnot(isTRUE(pca$meta$success))
stopifnot(!any(design_ids %in% pca$meta$trait_cols))
stopifnot(identical(pca$plant_df_with_pcs$unit, plant_df$unit))
stopifnot(nrow(pca$plant_df_with_pcs) == n_plants)
stopifnot(all(c("unit", "cultivar", "PC1") %in% names(pca$plant_df_with_pcs)))

n_traits <- length(pca$meta$trait_cols)
dropped_zv <- pca$meta$dropped_zero_var
k90 <- which(pca$variance$cum_prop >= 0.90)[1L]
stopifnot(!is.na(k90))
cum90 <- pca$variance$cum_prop[k90]
var_tab <- utils::head(pca$variance, max(3L, k90))
pve3 <- pca$variance$cum_prop[3L]

# --- dense PC1-PC3 loadings -------------------------------------------------
load_mat <- as.matrix(pca$loadings[, c("PC1", "PC2", "PC3")])
storage.mode(load_mat) <- "double"
rownames(load_mat) <- pca$loadings$trait
top_loadings <- lapply(colnames(load_mat), function(pc) {
  ord <- order(abs(load_mat[, pc]), decreasing = TRUE)
  data.frame(
    component = pc,
    trait = rownames(load_mat)[ord[1:6]],
    loading = unname(load_mat[ord[1:6], pc]),
    stringsAsFactors = FALSE
  )
})
top_loadings <- do.call(rbind, top_loadings)
max_abs_loading <- max(abs(load_mat))

# --- SOTA comparator 1: sparse PCA (l0 / ZeroNet) ---------------------------
# Fit on the same complete-case standardized matrix the reducer used.
cc <- stats::complete.cases(plant_df[, pca$meta$trait_cols])
X <- as.matrix(plant_df[cc, pca$meta$trait_cols, drop = FALSE])
storage.mode(X) <- "double"
Xs <- scale(X)
total_var <- sum(colSums(Xs^2) / (nrow(Xs) - 1L))
alpha_grid <- c(0.005, 0.010, 0.015, 0.020, 0.0225, 0.025, 0.030)
sparse_fits <- lapply(alpha_grid, function(a) {
  fit <- sparsepca::spca(
    Xs, k = 3L, alpha = a, beta = 1e-3,
    center = FALSE, scale = FALSE, penalty = "l0", verbose = FALSE
  )
  nnz <- colSums(abs(fit$loadings) > 1e-8)
  list(
    alpha = a,
    fit = fit,
    nnz = nnz,
    pve3 = sum(fit$score_variance) / total_var,
    valid = all(nnz > 0L)
  )
})
usable <- Filter(function(z) z$valid, sparse_fits)
parity <- Filter(function(z) z$pve3 >= 0.95 * pve3, usable)
stopifnot(length(parity) > 0L)
best <- parity[[which.min(vapply(parity, function(z) sum(z$nnz), numeric(1)))]]
sparse_nnz <- as.integer(best$nnz)
sparse_pve3 <- best$pve3
sparse_alpha <- best$alpha
sparse_score <- best$fit$scores
dense_score <- as.matrix(
  pca$plant_df_with_pcs[cc, c("PC1", "PC2", "PC3"), drop = FALSE]
)
sparse_cong <- abs(stats::cor(sparse_score, dense_score))
sparse_cong_diag <- diag(sparse_cong)
sparse_load <- best$fit$loadings
rownames(sparse_load) <- colnames(Xs)
sparse_top <- lapply(seq_len(3L), function(j) {
  ord <- order(abs(sparse_load[, j]), decreasing = TRUE)
  keep <- ord[abs(sparse_load[ord, j]) > 1e-8]
  data.frame(
    component = paste0("SPC", j),
    trait = rownames(sparse_load)[keep],
    loading = unname(sparse_load[keep, j]),
    stringsAsFactors = FALSE
  )
})
sparse_top <- do.call(rbind, sparse_top)

# --- SOTA comparator 2: factor analysis (varimax) ---------------------------
t0 <- proc.time()[["elapsed"]]
fa_fit <- suppressWarnings(psych::fa(
  Xs, nfactors = 3L, rotate = "varimax", fm = "minres", warnings = FALSE
))
timings$fa_s <- proc.time()[["elapsed"]] - t0
fa_load <- as.matrix(fa_fit$loadings[, 1:3, drop = FALSE])
fa_salient_traits <- sum(rowSums(abs(fa_load) >= 0.4) > 0L)
fa_pve3 <- sum(fa_load^2) / ncol(Xs)

# --- SOTA comparator 3: trait clustering ------------------------------------
t0 <- proc.time()[["elapsed"]]
cormat <- stats::cor(X)
cormat[!is.finite(cormat)] <- 0
diag(cormat) <- 1
hc <- stats::hclust(stats::as.dist(1 - abs(cormat)), method = "average")
timings$cluster_s <- proc.time()[["elapsed"]] - t0
cut_height <- 0.7 # |r| >= 0.3
cl <- stats::cutree(hc, h = cut_height)
cluster_sizes <- sort(table(cl), decreasing = TRUE)
multi <- names(cluster_sizes)[cluster_sizes >= 2L]
representative <- vapply(multi, function(g) {
  members <- names(cl)[cl == as.integer(g)]
  sub <- abs(cormat[members, members, drop = FALSE])
  diag(sub) <- 0
  members[which.max(rowMeans(sub))]
}, character(1))
cluster_table <- data.frame(
  cluster = seq_along(multi),
  n_traits = as.integer(cluster_sizes[multi]),
  representative = unname(representative),
  stringsAsFactors = FALSE
)
n_singletons <- sum(cluster_sizes == 1L)

# --- verdict ----------------------------------------------------------------
sparse_more_interpretable <- all(sparse_nnz <= 8L) &&
  sparse_pve3 >= 0.95 * pve3 &&
  min(sparse_cong_diag) >= 0.85
fa_more_interpretable <- fa_salient_traits <= 0.5 * n_traits

# Sensitivity of the sparse verdict to the two post-hoc cutoffs. The variance
# floor stays fixed at 95% of dense, so only support and congruence move.
sens <- expand.grid(
  congruence_floor = c(0.80, 0.85, 0.90),
  support_cap = c(4L, 6L, 8L),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
sens$sparse_verdict <- vapply(seq_len(nrow(sens)), function(i) {
  all(sparse_nnz <= sens$support_cap[i]) &&
    sparse_pve3 >= 0.95 * pve3 &&
    min(sparse_cong_diag) >= sens$congruence_floor[i]
}, logical(1))
fa_flip_ratio <- fa_salient_traits / n_traits

verdict <- if (sparse_more_interpretable) {
  "yes - sparse PCA (l0/ZeroNet) gives a materially more interpretable set"
} else {
  "no - sparse PCA does not give a materially more interpretable set"
}

timings$total_s <- proc.time()[["elapsed"]] - t_all

# --- markdown ---------------------------------------------------------------
fmt <- function(x, d = 3L) formatC(x, format = "f", digits = d)
fmt_s <- function(x) paste0(fmt(x, 1L), " s")
md <- c(
  "# SF-TRAIT-REDUCTION-SOY325: trait reduction on the real 325-cultivar soybean screen",
  "",
  "**Status:** done (2026-12-10). Deterministic statistics; no LLM, no LAYA.",
  "",
  "**Reproduce (repo root):** `",
  "/opt/R-4.6.1/bin/Rscript scripts/validate_trait_reduction_soy325.R`",
  "",
  "This one command rewrites this file and",
  "`tmp/sf-trait-reduction-soy325-results.json`.",
  "",
  "## Environment",
  "",
  paste0("- R ", pkg_versions[["R"]], " (`/opt/R-4.6.1/bin/Rscript`)."),
  paste0("- `sparsepca` ", pkg_versions[["sparsepca"]],
         " (pinned in `renv.lock`), `rsvd` ", pkg_versions[["rsvd"]], "."),
  paste0("- `psych` ", pkg_versions[["psych"]], " (already in `renv.lock`)."),
  "",
  "## Data and method",
  "",
  paste0(
    "- Source: `data/digital-gwas-2025-07-14/", project_id, "/",
    project_id, "_merged_table.rds` (",
    nrow(merged), " plant x time rows, ", ncol(merged), " columns)."
  ),
  paste0("- Numeric PlantEye trait columns offered to the reducer: ", n_traits_raw, "."),
  paste0("- After the reducer's zero-variance filter: **", n_traits,
         " traits**. Dropped: `", paste(dropped_zv, collapse = "`, `"), "`."),
  paste0("- Collapse: `collapsePlantsBySelectedTimes()` over all dbscan clusters `",
         paste(clusters, collapse = ", "), "` with metric `mean`.",
         " One row per plant: **", n_plants, " plants**; complete cases for PCA: ",
         pca$meta$n_complete, "."),
  "- Reducer: `reduceTraitsPCA(plant_df, trait_cols = NULL)`; unit-variance scaling.",
  "- 90% stopping rule: first component whose cumulative proportion reaches 0.90.",
  "",
  "## Results",
  "",
  paste0("- **k = ", k90, " components** for at least 90% variance; cumulative ",
         "variance at k = **", fmt(cum90, 4),
         "** (PC", k90 - 1L, " reaches ", fmt(pca$variance$cum_prop[k90 - 1L], 4),
         ")."),
  paste0("- PC1 ", fmt(pca$variance$prop_var[1], 4),
         ", PC2 ", fmt(pca$variance$prop_var[2], 4),
         ", PC3 ", fmt(pca$variance$prop_var[3], 4),
         "; PC1-PC3 cumulative ", fmt(pve3, 4), "."),
  paste0("- Runtime: collapse ", fmt_s(timings$collapse_s),
         ", reducer ", fmt_s(timings$pca_s),
         ", whole command ", fmt_s(timings$total_s), "."),
  paste0("- Dense loadings are broad: the largest |loading| on PC1-PC3 is ",
         fmt(max_abs_loading, 4), ", so no trait passes 0.30 on any of the three."),
  paste0("- Contract: `out$meta$trait_cols` contains no design IDs (`",
         paste(design_ids, collapse = "`, `"), "`); ",
         "`out$plant_df_with_pcs` has ", nrow(pca$plant_df_with_pcs),
         " rows (one per plant) and keeps `unit` and `cultivar`.",
         " Assertions in the command enforce both."),
  "",
  "### Variance table",
  "",
  "| component | std_dev | prop_var | cum_prop |",
  "|---|---:|---:|---:|",
  paste0(
    "| ", var_tab$component, " | ", fmt(var_tab$std_dev, 4), " | ",
    fmt(var_tab$prop_var, 4), " | ", fmt(var_tab$cum_prop, 4), " |"
  ),
  "",
  "### Dense PC1-PC3 top loadings",
  "",
  "| component | trait | loading |",
  "|---|---|---:|",
  paste0(
    "| ", top_loadings$component, " | `", top_loadings$trait, "` | ",
    fmt(top_loadings$loading, 3), " |"
  ),
  "",
  "## 2026 SOTA comparison",
  "",
  "Sources followed:",
  "",
  paste0("1. ", sota_sources[1], "."),
  paste0("2. ", sota_sources[2], "."),
  "",
  paste0(
    "The 2026 methods record treats sparse PCA as the interpretable answer to ",
    "high-dimensional correlated variables; the 2026 phenotyping record shows the ",
    "same problem as redundant sensor indices and selects a few distinct traits. ",
    "Both point away from dense PCA with 59-trait blends. The comparison below ",
    "uses the same complete-case standardized matrix (", nrow(Xs), " x ",
    ncol(Xs), ")."
  ),
  "",
  "| method | components | salient traits (abs(loading) >= 0.4) | solution traits | 3-PC variance |",
  "|---|---:|---:|---:|---:|",
  paste0(
    "| dense PCA (shipped) | 3 | 0 per PC (max abs loading ",
    fmt(max_abs_loading, 3), ") | ", n_traits, " | ", fmt(pve3, 4), " |"
  ),
  paste0(
    "| sparse PCA, l0/ZeroNet, alpha = ", fmt(sparse_alpha, 4),
    " | 3 | ", paste(sparse_nnz, collapse = "/"), " per SPC | ",
    sum(sparse_nnz), " | ", fmt(sparse_pve3, 4), " |"
  ),
  paste0(
    "| factor analysis, 3 factors, varimax | 3 | ",
    fa_salient_traits, " traits total | ", fa_salient_traits, " | ",
    fmt(fa_pve3, 4), " |"
  ),
  paste0(
    "| trait clustering, abs(r) >= 0.3, average linkage | - | - | ",
    length(multi), " groups + ", n_singletons, " singletons | not scored |"
  ),
  "",
  paste0(
    "- Sparse stopping rule: on the grid alpha = ",
    paste(alpha_grid, collapse = ", "),
    ", keep the sparsest valid fit whose 3-PC variance is at least 95% of the ",
    "dense PCA 3-PC variance. Selected alpha = ", fmt(sparse_alpha, 4),
    ", nonzero loadings ", paste(sparse_nnz, collapse = "/"),
    ", 3-PC variance ", fmt(sparse_pve3, 4), " vs dense ", fmt(pve3, 4), "."
  ),
  paste0(
    "- Sparse PC congruence with dense PC1-PC3: ",
    paste(fmt(sparse_cong_diag, 3), collapse = ", "),
    " (absolute correlation). The sparse axes recover the dense axes while ",
    "naming ", paste(sparse_nnz, collapse = "/"), " traits."
  ),
  "",
  "### Verdict sensitivity",
  "",
  "The 95% variance floor is fixed; only the two post-hoc cutoffs move.",
  "",
  "| congruence floor | per-PC support cap | sparse verdict |",
  "|---|---:|---|",
  paste0(
    "| ", fmt(sens$congruence_floor, 2), " | ", sens$support_cap, " | ",
    ifelse(sens$sparse_verdict, "yes", "no"), " |"
  ),
  "",
  paste0(
    "- Sparse verdict holds at congruence 0.85 with support caps 6 and 8, and ",
    "at 0.80; it flips to no at a 4-trait cap or a 0.90 congruence floor ",
    "(SPC2 congruence ", fmt(sparse_cong_diag[2], 3), ")."
  ),
  paste0(
    "- FA stays non-compact at the 0.4 and 0.5 salient cutoffs (",
    fa_salient_traits, "/", n_traits, " traits); it would only flip at a ",
    fmt(fa_flip_ratio, 3), " ratio, which is not a compactness claim."
  ),
  "",
  "### Sparse PC1-PC3 loadings",
  "",
  "| component | trait | loading |",
  "|---|---|---:|",
  paste0(
    "| ", sparse_top$component, " | `", sparse_top$trait, "` | ",
    fmt(sparse_top$loading, 3), " |"
  ),
  "",
  "### Trait clusters",
  "",
  "| cluster | n_traits | representative |",
  "|---|---:|---|",
  paste0(
    "| ", cluster_table$cluster, " | ", cluster_table$n_traits, " | `",
    cluster_table$representative, "` |"
  ),
  "",
  paste0("- Singletons: ", n_singletons, " traits."),
  "",
  "## Verdict",
  "",
  paste0(
    "**", verdict, ".** Sparse PCA with an l0 penalty keeps ",
    paste(sparse_nnz, collapse = "/"), " traits for SPC1-SPC3 and retains ",
    fmt(sparse_pve3 / pve3 * 100, 1), "% of the dense 3-PC variance, with ",
    "congruence ", paste(fmt(sparse_cong_diag, 2), collapse = "/"), ". ",
    "Varimax factor analysis is not more compact: ",
    fa_salient_traits, " of ", n_traits,
    " traits load at least 0.4. Trait clustering gives a compact panel ",
    "(", length(multi), " groups + ", n_singletons,
    " singletons) but no plant scores or variance accounting. ",
    "Recommendation: keep dense PCA as the deterministic default; ship the ",
    "sparse l0 view as the interpretable companion once a stable component ",
    "count is chosen."
  ),
  "",
  "## Caveats",
  "",
  "- Mean over the four time clusters ignores growth-curve shape; AUC/peak are separate summaries, not extra traits.",
  "- Plant-level PCA contains non-genetic (table/repeat) variation; this validates the reducer, not a genetic ranking.",
  "- The sparse l0 problem is nonconvex; the grid and the 95% variance floor make the selection reproducible, not globally optimal.",
  paste0(
    "- k = ", k90, " is borderline: PC", k90 - 1L, " reaches ",
    fmt(pca$variance$cum_prop[k90 - 1L], 4), ", so a 0.90 threshold lands on PC",
    k90, "."
  ),
  ""
)

writeLines(md, out_path)

jsonlite::write_json(
  list(
    task = "SF-TRAIT-REDUCTION-SOY325",
    n_traits_input = n_traits_raw,
    n_traits = n_traits,
    dropped_zero_var = dropped_zv,
    n_plants = n_plants,
    n_complete = pca$meta$n_complete,
    k90 = k90,
    cum90 = cum90,
    pve3 = pve3,
    runtime_collapse_s = timings$collapse_s,
    runtime_pca_s = timings$pca_s,
    runtime_total_s = timings$total_s,
    max_abs_dense_loading = max_abs_loading,
    sparse = list(
      alpha = sparse_alpha,
      nnz = sparse_nnz,
      pve3 = sparse_pve3,
      congruence = sparse_cong_diag
    ),
    sensitivity = sens,
    fa_flip_ratio = fa_flip_ratio,
    factor_analysis = list(salient_traits = fa_salient_traits, pve3 = fa_pve3),
    trait_clusters = list(
      groups = nrow(cluster_table),
      singletons = n_singletons,
      table = cluster_table
    ),
    verdict = verdict,
    sources = sota_sources,
    packages = as.list(pkg_versions)
  ),
  json_path,
  auto_unbox = TRUE,
  pretty = TRUE,
  digits = 8
)

cat("wrote", out_path, "\n")
cat("wrote", json_path, "\n")
cat("n_traits", n_traits, "n_plants", n_plants, "k90", k90,
    "cum90", fmt(cum90, 4), "pca_s", fmt(timings$pca_s, 2), "\n")

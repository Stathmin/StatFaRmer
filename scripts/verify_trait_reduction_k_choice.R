#!/usr/bin/env Rscript
# SF-TRAIT-REDUCTION-K-DECIDE: choose the sparse trait-reduction component
# count with a rule fixed before the measurement.
#
# Reproduce (repo root):
#   /opt/R-4.6.1/bin/Rscript scripts/verify_trait_reduction_k_choice.R
#
# Deterministic statistics only; no LLM, no LAYA. Dense reduceTraitsPCA() is
# run on the same merged soy-325 table collapsed three ways (mean/auc/peak),
# then the pre-registered rule decides dense or sparse. Any sparse fit uses
# set.seed(20261210), stated in the header and printed by the script.
#
# Rule basis: SP-SPCA (2026), arXiv:2603.13806, an interpretable and stable
# sparse-PCA framework: a component count is only usable when it does not
# depend on the aggregation summary and when the sparse axes still agree with
# the dense ones; the 2026 Nordic wheat multi-sensor study
# (doi:10.1016/j.atech.2026.102833) supplies the phenotyping redundancy setting
# where fewer, stable axes are the goal.

set.seed(20261210)

# Pre-registered rule. Do not edit after seeing the measurement.
STABILITY_RULE <- paste0(
  "stable iff the mean/auc/peak k90 spread is <= 1, ",
  "k* = ceiling(mean of the three k90 values), ",
  "and each sparse PC at k* keeps >= 0.85 congruence with its dense counterpart"
)
CONGRUENCE_FLOOR <- 0.85
SPREAD_CEILING <- 1L
SPARSE_ALPHA <- 0.0225  # sparse l0 alpha benchmarked on this table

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
merged <- as.data.frame(readRDS(merged_path), stringsAsFactors = FALSE)
stopifnot(nrow(merged) > 0L)

trait_cols <- .sf_dr_eligible_traits(merged)
clusters <- sort(unique(merged$dbscan_cluster[!is.na(merged$dbscan_cluster)]))

collapse_one <- function(metric) {
  plant_df <- NULL
  for (tr in trait_cols) {
    one <- collapsePlantsBySelectedTimes(
      data = merged,
      trait = tr,
      time_col = "dbscan_cluster",
      time_values = clusters,
      metrics = metric
    )
    names(one)[names(one) == metric] <- tr
    if (is.null(plant_df)) {
      plant_df <- one
    } else {
      plant_df <- merge(
        plant_df, one[, c("unit", tr)],
        by = "unit", all = TRUE, sort = FALSE
      )
    }
  }
  plant_df
}

measure <- function(metric) {
  plant_df <- collapse_one(metric)
  pca <- reduceTraitsPCA(plant_df, trait_cols = NULL)
  stopifnot(isTRUE(pca$meta$success))
  k90 <- which(pca$variance$cum_prop >= 0.90)[1L]
  stopifnot(!is.na(k90))
  list(
    metric = metric,
    plant_df = plant_df,
    pca = pca,
    k90 = k90,
    cum90 = pca$variance$cum_prop[k90],
    n_complete = pca$meta$n_complete
  )
}

results <- lapply(c("mean", "auc", "peak"), measure)
k90s <- vapply(results, `[[`, integer(1), "k90")
spread <- max(k90s) - min(k90s)

# Rule part 2 is only evaluated when part 1 passes; with a wider spread the
# decision is already dense and no sparse refit is needed.
congruence <- NULL
k_star <- as.integer(ceiling(mean(k90s)))
if (spread <= SPREAD_CEILING) {
  ref <- results[[which.min(abs(k90s - k_star))]]
  cc <- stats::complete.cases(ref$plant_df[, ref$pca$meta$trait_cols])
  X <- as.matrix(ref$plant_df[cc, ref$pca$meta$trait_cols, drop = FALSE])
  storage.mode(X) <- "double"
  Xs <- scale(X)
  fit <- sparsepca::spca(
    Xs, k = k_star, alpha = SPARSE_ALPHA, beta = 1e-3,
    center = FALSE, scale = FALSE, penalty = "l0", verbose = FALSE
  )
  dense <- as.matrix(ref$pca$loadings[, paste0("PC", seq_len(k_star))])
  sparse <- as.matrix(fit$loadings[, seq_len(k_star)])
  congruence <- vapply(seq_len(k_star), function(j) {
    a <- sparse[, j]
    b <- dense[, j]
    abs(sum(a * b)) / (sqrt(sum(a^2)) * sqrt(sum(b^2)))
  }, numeric(1))
}

decision <- if (spread <= SPREAD_CEILING && all(congruence >= CONGRUENCE_FLOOR)) {
  sprintf("sparse k %d", k_star)
} else {
  "dense"
}

for (z in results) {
  cat(sprintf(
    "metric %s: k90 %d cum90 %.4f\n", z$metric, z$k90, z$cum90
  ))
}
cat(sprintf("rule: %s\n", STABILITY_RULE))
cat(sprintf("spread: %d\n", as.integer(spread)))
if (!is.null(congruence)) {
  cat(sprintf("congruence: %s\n", paste(sprintf("%.4f", congruence), collapse = " ")))
}
cat(sprintf("decision: %s\n", decision))
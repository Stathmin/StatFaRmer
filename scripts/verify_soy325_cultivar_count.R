#!/usr/bin/env Rscript
# F-SF-BLUP-SOY325-01: measure the cultivar count in the real merged soy-325
# table. Deterministic statistics only; no LLM, no LAYA.
#
# Reproduce (repo root):
#   /opt/R-4.6.1/bin/Rscript scripts/verify_soy325_cultivar_count.R
#
# Prints the counts used by docs/metrics/f-sf-blup-soy325-01-2026-12-10.md.

root <- normalizePath(".", mustWork = TRUE)
common <- file.path(root, "shiny", "common")
source(file.path(common, "txy_parse.R"), local = TRUE)
source(file.path(common, "plant_collapse.R"), local = TRUE)
source(file.path(common, "blup_ranking.R"), local = TRUE)

project_id <- "project_2025-07-14_b51-91_soy"
merged_path <- file.path(
  root, "data", "digital-gwas-2025-07-14", project_id,
  paste0(project_id, "_merged_table.rds")
)

merged <- as.data.frame(readRDS(merged_path), stringsAsFactors = FALSE)

# Empty wells: no cultivar, no repeat, no table and a zero height.
empty <- is.na(merged$cultivar) &
  is.na(merged[["repeat"]]) &
  is.na(merged$table_no) &
  merged$plant_height_averaged_mm == 0
empty_plants <- sort(unique(merged$unit[empty]))

clusters <- sort(unique(merged$dbscan_cluster[!is.na(merged$dbscan_cluster)]))
plants <- collapsePlantsBySelectedTimes(
  data = merged,
  trait = "plant_height_averaged_mm",
  time_col = "dbscan_cluster",
  time_values = clusters,
  metrics = c("mean", "auc", "peak")
)

named <- stats::na.omit(plants$cultivar)
model_df <- data.frame(
  .y = plants$mean,
  .g = plants$cultivar,
  .rep = plants[["repeat"]],
  .tab = plants$table_no
)
complete <- stats::complete.cases(model_df)

cat("merged rows:", nrow(merged), "\n")
cat("merged rows with NA cultivar:", sum(is.na(merged$cultivar)), "\n")
cat("empty-well rows:", sum(empty), "\n")
cat("empty-well plants:", length(empty_plants), "\n")
cat("empty-well plant ids:", paste(empty_plants, collapse = " "), "\n")
cat("empty-well rows per plant:", paste(unique(table(merged$unit[empty])), collapse = " "), "\n")
cat("collapsed plant rows:", nrow(plants), "\n")
cat("collapsed rows with NA cultivar:", sum(is.na(plants$cultivar)), "\n")
cat("collapsed NA-cultivar rows with mean 0:",
    sum(is.na(plants$cultivar) & plants$mean == 0), "\n")
cat("distinct cultivar values (incl NA):", length(unique(plants$cultivar)), "\n")
cat("named cultivars:", length(unique(named)), "\n")
cat("blank cultivar names:",
    sum(trimws(unique(named)) == ""), "\n")
cat("distinct values that are not named:",
    paste(setdiff(unique(plants$cultivar), unique(named)), collapse = " "), "\n")
cat("complete-case model rows:", sum(complete), "\n")
cat("genotypes in complete-case model:", nlevels(droplevels(factor(model_df$.g[complete]))), "\n")

fit <- fitBlupModels(
  data = plants,
  trait = "mean",
  genotype_var = "cultivar",
  treatment_var = "treatment",
  repeat_var = "repeat",
  table_var = "table_no",
  apply_spatial = FALSE,
  checks = NULL,
  top_k = 0
)
stopifnot(isTRUE(fit$success))
cat("nrow(genotype_table):", nrow(fit$genotype_table), "\n")
cat("genotype_table has NA level:", anyNA(fit$genotype_table$level), "\n")
cat("genotype_table rows == named cultivars:",
    nrow(fit$genotype_table) == length(unique(named)), "\n")

#!/usr/bin/env Rscript
# SF-BLUP-MODEL-IDENT: re-run the 325-cultivar soy screen under the identified
# model. fitBlupModels() drops (1|table_no) when genotype is nested in table, so
# the re-run must show rho 1.0000 against the BLUE, 20/20 top-20 overlap, no
# table variance component, and an entry-mean H2 computed from the remaining
# cultivar+batch variance. Two lanes are measured: apply_spatial = FALSE (the
# design comparison used by the SF row) and apply_spatial = TRUE (the BLUP tab
# default). Deterministic statistics only; no LLM, no LAYA.
#
# Reproduce (repo root):
#   /opt/R-4.6.1/bin/Rscript scripts/verify_blup_model_ident_soy325.R
#
# Prints the numbers used by
# docs/metrics/f-sf-blup-model-ident-01-2026-12-10.md (the F-row record) and the
# earlier docs/metrics/sf-blup-model-ident-2026-12-10.md, and stops with
# stopifnot() if the identified-model behaviour drifts.

root <- normalizePath(".", mustWork = TRUE)
common <- file.path(root, "shiny", "common")
source(file.path(common, "txy_parse.R"), local = TRUE)
source(file.path(common, "plant_collapse.R"), local = TRUE)
source(file.path(common, "spatial_residualize.R"), local = TRUE)
source(file.path(common, "blup_ranking.R"), local = TRUE)

project_id <- "project_2025-07-14_b51-91_soy"
merged_path <- file.path(
  root, "data", "digital-gwas-2025-07-14", project_id,
  paste0(project_id, "_merged_table.rds")
)
metric_fit <- "mean"
top_k <- 20L

merged <- as.data.frame(readRDS(merged_path), stringsAsFactors = FALSE)
clusters <- sort(unique(merged$dbscan_cluster[!is.na(merged$dbscan_cluster)]))
plants <- collapsePlantsBySelectedTimes(
  data = merged,
  trait = "plant_height_averaged_mm",
  time_col = "dbscan_cluster",
  time_values = clusters,
  metrics = c("mean", "auc", "peak")
)

fit <- fitBlupModels(
  data = plants,
  trait = metric_fit,
  genotype_var = "cultivar",
  treatment_var = "treatment",
  repeat_var = "repeat",
  table_var = "table_no",
  apply_spatial = FALSE,
  checks = NULL,
  top_k = 0
)
stopifnot(isTRUE(fit$success))

model_df <- data.frame(
  .y = as.numeric(plants[[metric_fit]]),
  .g = factor(plants$cultivar),
  .rep = factor(plants[["repeat"]]),
  .tab = factor(plants$table_no)
)
model_df <- model_df[stats::complete.cases(model_df), , drop = FALSE]

# BLUE on the same identified design: genotype fixed, replicate block random.
ctrl <- lme4::lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
blue_fit <- suppressWarnings(lme4::lmer(
  .y ~ .g + (1 | .rep), data = model_df, REML = TRUE, control = ctrl
))
fe <- lme4::fixef(blue_fit)
gterms <- fe[startsWith(names(fe), ".g")]
names(gterms) <- sub("^\\.g", "", names(gterms))
lev <- levels(model_df$.g)
blue <- c(
  stats::setNames(fe[["(Intercept)"]], lev[[1L]]),
  stats::setNames(fe[["(Intercept)"]] + gterms, names(gterms))
)

blup <- stats::setNames(fit$genotype_table$blup, fit$genotype_table$level)
common_g <- intersect(names(blup), names(blue))
blup <- blup[common_g]
blue <- blue[common_g]

rho_all <- stats::cor(blup, blue, method = "spearman")
top_blup <- names(sort(-blup))[seq_len(top_k)]
top_blue <- names(sort(-blue))[seq_len(top_k)]
overlap <- length(intersect(top_blup, top_blue))
var_ratio <- stats::var(blup) / stats::var(blue - mean(blue))

# Within-table rank agreement: a table main effect cannot reorder cultivars
# inside a table, so every within-table rho must stay 1.
tab_of <- tapply(as.character(model_df$.tab), as.character(model_df$.g), `[`, 1L)
within_rho <- vapply(split(common_g, tab_of[common_g]), function(g) {
  if (length(g) < 3L) {
    return(NA_real_)
  }
  stats::cor(blup[g], blue[g], method = "spearman")
}, numeric(1))
tables <- names(within_rho)

varcomp <- fit$varcomp
vg <- varcomp$vcov[varcomp$grp == "cultivar"]
ve <- varcomp$vcov[varcomp$grp == "Residual"]

fmt <- function(x, d = 3L) formatC(x, format = "f", digits = d)

cat("== lane A: apply_spatial = FALSE ==\n")
cat("formula:", fit$formula, "\n")
cat("geno_nested_in_table:", isTRUE(fit$meta$geno_nested_in_table),
    " include_table_re:", isTRUE(fit$meta$include_table_re), "\n")
cat("table_re_note:", fit$meta$table_re_note, "\n")
cat("model rows:", nrow(model_df), " genotypes:", nlevels(model_df$.g),
    " tables:", length(tables), "\n")
cat("\n== variance components ==\n")
print(varcomp, row.names = FALSE)
cat("\n== heritability ==\n")
cat("r_bar:", fmt(fit$r_bar, 6), "\n")
cat("h2 plot basis:", fmt(fit$h2, 6), "\n")
cat("h2 entry mean:", fmt(fit$h2_entry, 6), "\n")
cat("\n== BLUP vs BLUE ==\n")
cat("rho all 325:", fmt(rho_all, 4), "\n")
cat("top-20 overlap:", overlap, "/", top_k, "\n")
cat("var(BLUP)/var(BLUE):", fmt(var_ratio, 4), "\n")
cat("within-table rho: mean", fmt(mean(within_rho, na.rm = TRUE), 4),
    " min", fmt(min(within_rho, na.rm = TRUE), 4),
    " over", length(tables), "tables\n")

stopifnot(isTRUE(fit$meta$geno_nested_in_table))
stopifnot(!isTRUE(fit$meta$include_table_re))
stopifnot(!("table_no" %in% varcomp$grp))
stopifnot(nrow(model_df) == 975L, nlevels(model_df$.g) == 325L,
          length(tables) == 41L)
stopifnot(abs(vg - 851.013) < 5e-3)
stopifnot(abs(fit$r_bar - 3) < 1e-12)
stopifnot(abs(fit$h2 - 0.820504) < 5e-4)
stopifnot(abs(fit$h2_entry - 0.932) < 5e-4)
stopifnot(abs(rho_all - 1) < 1e-4, overlap == top_k)
stopifnot(abs(var_ratio - 0.869) < 5e-4)
stopifnot(all(abs(within_rho - 1) < 1e-9))

# Lane B: the BLUP tab default (apply_spatial = TRUE). Spatial residualize is
# per-table X/Y detrending; genotype is still nested in table, so the term is
# still omitted, but the remaining cultivar component is a within-table
# cultivar+batch quantity, not genetic variance.
fit_sp <- fitBlupModels(
  data = plants,
  trait = metric_fit,
  genotype_var = "cultivar",
  treatment_var = "treatment",
  repeat_var = "repeat",
  table_var = "table_no",
  apply_spatial = TRUE,
  checks = NULL,
  top_k = 0
)
stopifnot(isTRUE(fit_sp$success))
vcs <- fit_sp$varcomp
vgs <- vcs$vcov[vcs$grp == "cultivar"]
ves <- vcs$vcov[vcs$grp == "Residual"]

cat("\n== lane B: apply_spatial = TRUE (shipped app default) ==\n")
cat("formula:", fit_sp$formula, "\n")
cat("spatial_applied:", isTRUE(fit_sp$meta$spatial_applied),
    " include_table_re:", isTRUE(fit_sp$meta$include_table_re), "\n")
print(vcs, row.names = FALSE)
cat("h2 plot basis:", fmt(fit_sp$h2, 6), "\n")
cat("h2 entry mean:", fmt(fit_sp$h2_entry, 6), "\n")

stopifnot(isTRUE(fit_sp$meta$spatial_applied))
stopifnot(!isTRUE(fit_sp$meta$include_table_re))
stopifnot(!("table_no" %in% vcs$grp))
stopifnot(abs(vgs - 243.138) < 5e-3)
stopifnot(abs(ves - 166.321) < 5e-3)
stopifnot(abs(fit_sp$h2 - 0.5938) < 5e-4)
stopifnot(abs(fit_sp$h2_entry - 0.814319) < 5e-4)

cat("\nALL CHECKS PASSED\n")

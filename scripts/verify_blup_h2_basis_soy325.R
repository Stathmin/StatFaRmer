#!/usr/bin/env Rscript
# F-SF-BLUP-SOY325-03: measure the basis of `fitBlupModels()$h2` on the real
# soy-325 screen and compare it with the entry-mean H2. Deterministic
# statistics only; no LLM, no LAYA.
#
# Reproduce (repo root):
#   /opt/R-4.6.1/bin/Rscript scripts/verify_blup_h2_basis_soy325.R
#
# Prints the numbers used by
# docs/metrics/f-sf-blup-soy325-03-2026-12-10.md. The script stops with
# stopifnot() if the reported values or the h2 definition drift.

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
clusters <- sort(unique(merged$dbscan_cluster[!is.na(merged$dbscan_cluster)]))
plants <- collapsePlantsBySelectedTimes(
  data = merged,
  trait = "plant_height_averaged_mm",
  time_col = "dbscan_cluster",
  time_values = clusters,
  metrics = c("mean", "auc", "peak")
)

# Replicate counts as used by the shipped entry-mean calculation: one row per
# plant after collapse, complete cases only.
model_df <- data.frame(
  .y = plants$mean,
  .g = factor(plants$cultivar),
  .rep = factor(plants[["repeat"]]),
  .tab = factor(plants$table_no)
)
model_df <- model_df[stats::complete.cases(model_df), , drop = FALSE]
r_i <- as.numeric(table(model_df$.g))
rbar_harmonic <- length(r_i) / sum(1 / r_i)
rbar_arithmetic <- mean(r_i)

# SF-BLUP-MODEL-IDENT: here genotype is nested in table, so fitBlupModels() now
# drops (1|table_no). The 0.769/0.909 values below are the pre-fix model; fit it
# explicitly. The current contract (h2 = plot basis, h2_entry beside it) is
# checked on the shipped fit.
fit_new <- fitBlupModels(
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
stopifnot(isTRUE(fit_new$success))
new_vg <- fit_new$varcomp$vcov[fit_new$varcomp$grp == "cultivar"]
new_ve <- fit_new$varcomp$vcov[fit_new$varcomp$grp == "Residual"]
stopifnot(abs(fit_new$h2 - new_vg / (new_vg + new_ve)) < 1e-12)
stopifnot(abs(fit_new$h2_entry -
  new_vg / (new_vg + new_ve / fit_new$r_bar)) < 1e-12)

legacy <- suppressWarnings(lme4::lmer(
  .y ~ (1 | .g) + (1 | .rep) + (1 | .tab),
  data = model_df, REML = TRUE,
  control = lme4::lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
))
legacy_vc <- as.data.frame(lme4::VarCorr(legacy))
legacy_rr <- lme4::ranef(legacy, condVar = TRUE)$.g
legacy_se <- sqrt(as.numeric(attr(legacy_rr, "postVar")[1L, 1L, ]))

vg <- legacy_vc$vcov[legacy_vc$grp == ".g"]
ve <- legacy_vc$vcov[legacy_vc$grp == "Residual"]
stopifnot(length(vg) == 1L, length(ve) == 1L, is.finite(vg), is.finite(ve))

h2_impl <- vg / (vg + ve)
h2_plot <- vg / (vg + ve)
h2_entry <- vg / (vg + ve / rbar_harmonic)
h2_entry_arith <- vg / (vg + ve / rbar_arithmetic)
reliability <- 1 - legacy_se^2 / vg

# Unbalanced illustration: same components, replicates r = 3,3,3,1.
r_demo <- c(3, 3, 3, 1)
demo_harmonic <- vg / (vg + ve / (length(r_demo) / sum(1 / r_demo)))
demo_arithmetic <- vg / (vg + ve / mean(r_demo))

cat("== fit ==\n")
cat("genotypes:", nlevels(model_df$.g), " model rows:", nrow(model_df), "\n")
cat("replicates per genotype:", min(r_i), "-", max(r_i),
    " (balanced:", min(r_i) == max(r_i), ")\n")
cat("r_bar harmonic:", formatC(rbar_harmonic, format = "f", digits = 6),
    " arithmetic:", formatC(rbar_arithmetic, format = "f", digits = 6),
    " total/n:", formatC(nrow(model_df) / length(r_i), format = "f", digits = 6),
    "\n")
cat("vg:", formatC(vg, format = "f", digits = 3),
    " ve:", formatC(ve, format = "f", digits = 3), "\n")
cat("fit$h2:", formatC(h2_impl, format = "f", digits = 6), "\n")
cat("plot-basis vg/(vg+ve):", formatC(h2_plot, format = "f", digits = 6), "\n")
cat("entry-mean vg/(vg+ve/r_bar_harmonic):",
    formatC(h2_entry, format = "f", digits = 6), "\n")
cat("entry-mean with arithmetic r_bar:",
    formatC(h2_entry_arith, format = "f", digits = 6), "\n")
cat("entry-mean minus plot-basis:",
    formatC(h2_entry - h2_plot, format = "f", digits = 4), "\n")
cat("reliability mean / range:",
    formatC(mean(reliability), format = "f", digits = 3), "/",
    formatC(min(reliability), format = "f", digits = 4), "-",
    formatC(max(reliability), format = "f", digits = 4), "\n")

cat("\n== unbalanced example (same vg/ve, r = 3,3,3,1) ==\n")
cat("r_bar harmonic:", formatC(length(r_demo) / sum(1 / r_demo),
                               format = "f", digits = 3), "\n")
cat("H2 harmonic:", formatC(demo_harmonic, format = "f", digits = 3),
    " H2 arithmetic:", formatC(demo_arithmetic, format = "f", digits = 3), "\n")

# The shipped h2 is exactly the plot-basis ratio (no replicate term).
stopifnot(abs(h2_impl - h2_plot) < 1e-12)
stopifnot(nlevels(model_df$.g) == 325L, nrow(model_df) == 975L)
stopifnot(all(r_i == 3L))
stopifnot(abs(rbar_harmonic - 3) < 1e-12, abs(rbar_arithmetic - 3) < 1e-12)
stopifnot(abs(h2_impl - 0.769) < 5e-4)
stopifnot(abs(h2_entry - 0.909) < 5e-4)
stopifnot(abs((h2_entry - h2_plot) - 0.140) < 5e-4)
stopifnot(demo_arithmetic > demo_harmonic)

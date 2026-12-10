#!/usr/bin/env Rscript
# F-SF-BLUP-SOY325-02: measure where the 6/20 BLUP-vs-BLUE top-20 change comes
# from on the real soy-325 screen. Deterministic statistics only; no LLM.
#
# Reproduce (repo root):
#   /opt/R-4.6.1/bin/Rscript scripts/verify_blup_edge_shrinkage_soy325.R
#
# Prints the numbers used by
# docs/metrics/f-sf-blup-soy325-02-2026-12-10.md. The script stops with
# stopifnot() if the source-artefact numbers stop reproducing or if the
# design/rank behaviour asserted in the artefact changes.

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
trait_raw <- "plant_height_averaged_mm"
metric_fit <- "mean"
top_k <- 20L

merged <- as.data.frame(readRDS(merged_path), stringsAsFactors = FALSE)
clusters <- sort(unique(merged$dbscan_cluster[!is.na(merged$dbscan_cluster)]))
plants <- collapsePlantsBySelectedTimes(
  data = merged,
  trait = trait_raw,
  time_col = "dbscan_cluster",
  time_values = clusters,
  metrics = c("mean", "auc", "peak")
)

model_df <- data.frame(
  .y = plants[[metric_fit]],
  .g = factor(plants$cultivar),
  .rep = factor(plants[["repeat"]]),
  .tab = factor(plants$table_no)
)
model_df <- model_df[stats::complete.cases(model_df), , drop = FALSE]

# --- pre-fix shipped path: BLUP with (1|cultivar)+(1|repeat)+(1|table_no) ----
# fitBlupModels() now drops (1|table_no) when genotype is nested in table (this
# finding's design). The historical numbers below describe that pre-fix model,
# so fit it explicitly: BLUP via lme4, BLUE via genotype fixed.
legacy <- suppressWarnings(lme4::lmer(
  .y ~ (1 | .g) + (1 | .rep) + (1 | .tab),
  data = model_df, REML = TRUE,
  control = lme4::lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
))
legacy_vc <- as.data.frame(lme4::VarCorr(legacy))
legacy_rr <- lme4::ranef(legacy, condVar = TRUE)$.g
blup <- stats::setNames(as.numeric(legacy_rr[, 1L]), rownames(legacy_rr))
legacy_se <- sqrt(as.numeric(attr(legacy_rr, "postVar")[1L, 1L, ]))
names(legacy_se) <- rownames(legacy_rr)

ctrl <- lme4::lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
blue_fit <- suppressWarnings(lme4::lmer(
  .y ~ .g + (1 | .rep) + (1 | .tab),
  data = model_df, REML = TRUE, control = ctrl
))
fe <- lme4::fixef(blue_fit)
gterms <- fe[startsWith(names(fe), ".g")]
names(gterms) <- sub("^\\.g", "", names(gterms))
lev <- levels(model_df$.g)
blue <- c(
  stats::setNames(fe[["(Intercept)"]], lev[[1L]]),
  stats::setNames(fe[["(Intercept)"]] + gterms, names(gterms))
)

vg <- legacy_vc$vcov[legacy_vc$grp == ".g"]
vt <- legacy_vc$vcov[legacy_vc$grp == ".tab"]
ve <- legacy_vc$vcov[legacy_vc$grp == "Residual"]
reliability <- 1 - legacy_se^2 / vg

g <- names(blup)
blue_c <- blue[g] - mean(blue[g])
var_ratio <- stats::var(blup[g]) / stats::var(blue_c)
rho_all <- stats::cor(blup[g], blue[g], method = "spearman")

top_blup <- names(sort(-blup))[seq_len(top_k)]
top_blue <- names(sort(-blue))[seq_len(top_k)]
union_top <- union(top_blup, top_blue)
rho_top_blup <- stats::cor(blup[top_blup], blue[top_blup], method = "spearman")
rho_union <- stats::cor(blup[union_top], blue[union_top], method = "spearman")
overlap <- length(intersect(top_blup, top_blue))

rank_blup <- rank(-blup[g])
rank_blue <- rank(-blue[g])
mean_abs_shift <- mean(abs(rank_blup - rank_blue))

cat("== source numbers (SF-BLUP-SOY325) ==\n")
cat("named cultivars:", length(g), " model rows:", nrow(model_df), "\n")
cat("rho all 325:", formatC(rho_all, format = "f", digits = 3), "\n")
cat("rho BLUP top-20:", formatC(rho_top_blup, format = "f", digits = 3), "\n")
cat("rho union of top-20 lists (n=", length(union_top), "):",
    formatC(rho_union, format = "f", digits = 3), "\n", sep = "")
cat("top-20 overlap:", overlap, "/", top_k, "\n")
cat("var(BLUP)/var(BLUE):", formatC(var_ratio, format = "f", digits = 3), "\n")
cat("reliability mean / range:",
    formatC(mean(reliability), format = "f", digits = 3), "/",
    formatC(range(reliability)[[1L]], format = "f", digits = 4), "-",
    formatC(range(reliability)[[2L]], format = "f", digits = 4), "\n")
cat("mean / max |rank shift|:",
    formatC(mean_abs_shift, format = "f", digits = 1), "/",
    formatC(max(abs(rank_blup - rank_blue)), format = "f", digits = 1), "\n")
stopifnot(length(g) == 325L, nrow(model_df) == 975L)
stopifnot(abs(rho_all - 0.888) < 5e-4)
stopifnot(abs(rho_top_blup - 0.716) < 5e-4)
stopifnot(abs(rho_union - 0.439) < 5e-4)
stopifnot(overlap == 14L)
stopifnot(abs(var_ratio - 0.560) < 5e-4)

# --- design census: genotype is nested in table -----------------------------
tab_of <- tapply(as.character(model_df$.tab), as.character(model_df$.g), `[`, 1L)
plants_per_g <- as.numeric(table(model_df$.g))
tables_per_g <- tapply(as.character(model_df$.tab), as.character(model_df$.g),
                       function(x) length(unique(x)))
tab_sizes <- as.numeric(table(model_df$.tab))

cat("\n== design ==\n")
cat("table levels: collapsed", length(unique(plants$table_no)),
    " model rows", length(tab_sizes), "\n")
cat("tables:", length(tab_sizes), " table sizes:", min(tab_sizes), "-",
    max(tab_sizes), " mean", formatC(mean(tab_sizes), format = "f", digits = 2), "\n")
cat("plants per cultivar:", min(plants_per_g), "-", max(plants_per_g), "\n")
cat("tables per cultivar: max", max(tables_per_g), "\n")
stopifnot(max(tables_per_g) == 1L)
stopifnot(all(plants_per_g == 3L))

x_fixed <- stats::model.matrix(~ .g + .tab, data = model_df)
rank_fixed <- qr(x_fixed)$rank
cat("fixed design ~ cultivar + table: ncol", ncol(x_fixed), " rank", rank_fixed,
    " deficiency", ncol(x_fixed) - rank_fixed, "\n")
stopifnot(ncol(x_fixed) - rank_fixed == length(tab_sizes) - 1L)  # 40 = tables - 1

alias_msg <- character(0)
alias_handler <- function(cnd) {
  txt <- conditionMessage(cnd)
  if (grepl("rank deficient", txt)) alias_msg <<- txt
  if (inherits(cnd, "message")) {
    invokeRestart("muffleMessage")
  } else {
    invokeRestart("muffleWarning")
  }
}
invisible(withCallingHandlers(
  lme4::lmer(.y ~ .g + .tab + (1 | .rep),
             data = model_df, REML = TRUE, control = ctrl),
  message = alias_handler, warning = alias_handler
))
cat("fixed .g + .tab fit:", sub("\n$", "", alias_msg), "\n")
stopifnot(length(alias_msg) > 0L, grepl("rank deficient", alias_msg),
          grepl("dropping 40 columns", alias_msg, fixed = TRUE))

# --- identifiability of the two variance components -------------------------
vg_nest <- as.numeric(lme4::VarCorr(
  suppressWarnings(lme4::lmer(.y ~ (1 | .tab) + (1 | .tab:.g) + (1 | .rep),
                              data = model_df, REML = TRUE, control = ctrl))
)$`.tab:.g`)
vt_nest <- as.numeric(lme4::VarCorr(
  suppressWarnings(lme4::lmer(.y ~ (1 | .tab) + (1 | .tab:.g) + (1 | .rep),
                              data = model_df, REML = TRUE, control = ctrl))
)$.tab)
fit_notab <- suppressWarnings(lme4::lmer(
  .y ~ (1 | .g) + (1 | .rep), data = model_df, REML = TRUE, control = ctrl
))
vg_notab <- as.numeric(lme4::VarCorr(fit_notab)$.g)
cat("\n== variance split ==\n")
cat("shipped (1|cultivar)+(1|table_no): vg", formatC(vg, format = "f", digits = 3),
    " vt", formatC(vt, format = "f", digits = 3),
    " sum", formatC(vg + vt, format = "f", digits = 3), "\n")
cat("nested (1|table)+(1|table:cultivar): vg", formatC(vg_nest, format = "f", digits = 3),
    " vt", formatC(vt_nest, format = "f", digits = 3), "\n")
cat("no-table (1|cultivar)+(1|repeat):    vg", formatC(vg_notab, format = "f", digits = 3), "\n")
cat("relative gap between sum and no-table vg:",
    formatC(abs((vg + vt) - vg_notab) / vg_notab * 100, format = "f", digits = 2), "%\n")
stopifnot(abs(vg_nest - vg) < 1e-2, abs(vt_nest - vt) < 1e-2)
stopifnot(abs((vg + vt) - vg_notab) / vg_notab < 0.02)

# --- no-table BLUP: pure shrinkage, no cross-table re-ranking ---------------
blup_notab <- lme4::ranef(fit_notab)$.g[, 1L]
names(blup_notab) <- rownames(lme4::ranef(fit_notab)$.g)
rho_notab <- stats::cor(blup_notab[g], blue[g], method = "spearman")
overlap_notab <- length(intersect(
  names(sort(-blup_notab))[seq_len(top_k)], top_blue
))
var_ratio_notab <- stats::var(blup_notab[g]) / stats::var(blue_c)
cat("\n== no-table BLUP ==\n")
cat("rho:", formatC(rho_notab, format = "f", digits = 4),
    " top-20 overlap:", overlap_notab, "/", top_k,
    " var(BLUP)/var(BLUE):", formatC(var_ratio_notab, format = "f", digits = 3), "\n")
stopifnot(abs(rho_notab - 1) < 1e-4, overlap_notab == top_k)
stopifnot(var_ratio_notab > 0.85)

# --- where the disagreement lives ------------------------------------------
tre <- lme4::ranef(
  suppressWarnings(lme4::lmer(.y ~ (1 | .g) + (1 | .rep) + (1 | .tab),
                              data = model_df, REML = TRUE, control = ctrl))
)$.tab[, 1L]
names(tre) <- rownames(lme4::ranef(
  suppressWarnings(lme4::lmer(.y ~ (1 | .g) + (1 | .rep) + (1 | .tab),
                              data = model_df, REML = TRUE, control = ctrl))
)$.tab)
within_rho <- tapply(g, tab_of[g], function(gs) {
  stats::cor(blup[gs], blue[gs], method = "spearman")
})
cat("\n== rank behaviour ==\n")
cat("within-table rho: mean", formatC(mean(within_rho), format = "f", digits = 4),
    " min", formatC(min(within_rho), format = "f", digits = 4),
    " over", length(within_rho), "tables\n")
cat("cor(BLUP-BLUE, table ranef):",
    formatC(stats::cor(blup[g] - blue[g], tre[tab_of[g]]), format = "f", digits = 4), "\n")
stopifnot(all(abs(within_rho - 1) < 1e-9))
stopifnot(abs(stats::cor(blup[g] - blue[g], tre[tab_of[g]]) + 0.987) < 5e-3)

tab_mean_dev <- tapply(model_df$.y, model_df$.tab, mean) - mean(model_df$.y)
cat("cor(table ranef, table mean - grand mean):",
    formatC(stats::cor(tre, tab_mean_dev[names(tre)]), format = "f", digits = 4), "\n")
stopifnot(stats::cor(tre, tab_mean_dev[names(tre)]) > 0.99)

bands <- list(`1-20` = 1:20, `21-50` = 21:50, `51-100` = 51:100,
              `101-200` = 101:200, `201-325` = 201:325)
cat("\nband     n  mean|shift| max|shift| rho   (bands are BLUP rank positions)\n")
for (nm in names(bands)) {
  ix <- bands[[nm]]
  sel <- names(which(rank_blup >= min(ix) & rank_blup <= max(ix)))
  cat(sprintf("%-8s %3d %10.1f %10.0f %s\n", nm, length(sel),
              mean(abs(rank_blup[sel] - rank_blue[sel])),
              max(abs(rank_blup[sel] - rank_blue[sel])),
              formatC(stats::cor(blup[sel], blue[sel], method = "spearman"),
                      format = "f", digits = 3)))
}

cat("\ntop-k overlap:")
for (k in c(5L, 10L, 20L, 30L, 50L)) {
  cat(" ", k, "=", length(intersect(names(sort(-blup))[seq_len(k)],
                                   names(sort(-blue))[seq_len(k)])), sep = "")
}
cat("\n")

entrants <- setdiff(top_blup, top_blue)
leavers <- setdiff(top_blue, top_blup)
blue_order <- order(-blue)
cat("\nBLUE rank 20 / 21 values:",
    formatC(blue[blue_order[20L]], format = "f", digits = 2), "/",
    formatC(blue[blue_order[21L]], format = "f", digits = 2),
    " gap", formatC(blue[blue_order[20L]] - blue[blue_order[21L]], format = "f", digits = 3),
    "=", formatC((blue[blue_order[20L]] - blue[blue_order[21L]]) / stats::sd(blue),
                 format = "f", digits = 3), "SD\n")
cat("entrants (BLUP top-20 only):",
    paste(sprintf("%s[r%d,BLUE %.1f,tab %s,RE %.1f]", entrants,
                  rank_blue[match(entrants, g)], blue[entrants],
                  tab_of[entrants], tre[tab_of[entrants]]), collapse = "; "), "\n")
cat("leavers (BLUE top-20 only): ",
    paste(sprintf("%s[r%d,BLUE %.1f,tab %s,RE %.1f]", leavers,
                  rank_blue[match(leavers, g)], blue[leavers],
                  tab_of[leavers], tre[tab_of[leavers]]), collapse = "; "), "\n")
stopifnot(length(entrants) == 6L, length(leavers) == 6L)
stopifnot(all(rank_blue[match(entrants, g)] > 20L))

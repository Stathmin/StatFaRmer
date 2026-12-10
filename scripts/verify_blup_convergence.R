#!/usr/bin/env Rscript
# F-SF-BLUP-CONVERGENCE-1: independently verify the SF-BLUP-CONVERGENCE fix.
# The checks path must not return Satterthwaite df = 0 from a non-converged
# lmer: a zero-boundary residual variance (or a failed optimizer) falls back to
# a fixed-effects lm and is reported in meta$dunnett_message / dunnett_model.
# Deterministic statistics only; no LLM, no LAYA service.
#
# Reproduce (repo root):
#   /opt/R-4.6.1/bin/Rscript scripts/verify_blup_convergence.R
#
# Prints the numbers used by
# docs/metrics/f-sf-blup-convergence-1-2026-12-10.md. Stops with stopifnot()
# if the fixed behaviour or the untouched BLUP ranking changes.

root <- normalizePath(".", mustWork = TRUE)
common <- file.path(root, "shiny", "common")
for (f in c("txy_parse.R", "spatial_residualize.R", "plant_collapse.R",
            "blup_ranking.R")) {
  source(file.path(common, f), local = TRUE)
}

cat(R.version.string, "\n")
for (p in c("lme4", "lmerTest", "emmeans", "estimability")) {
  cat(sprintf("  %-12s %s\n", p, as.character(utils::packageVersion(p))))
}

# Run an expression, collecting warnings and muffling messages (lme4 prints
# "boundary (singular) fit" as a message, not a warning).
capture_fit <- function(expr) {
  ws <- character()
  val <- withCallingHandlers(
    suppressMessages(expr),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = val, warnings = ws)
}

# ---------------------------------------------------------------------------
# 1. Mini fixture: the boundary fit the fix must detect.
# ---------------------------------------------------------------------------
cat("\n== mini fixture: boundary Dunnett fit ==\n")
fix <- readRDS(file.path(root, "tests", "testthat", "fixtures",
                         "plant_curve_mini.rds"))
collapsed <- collapsePlantsBySelectedTimes(
  data = fix,
  trait = "height",
  time_col = "dbscan_cluster",
  time_values = c(1L, 2L),
  metrics = c("mean", "auc", "peak")
)
md <- data.frame(
  .y = collapsed$mean,
  .g = factor(collapsed$cultivar),
  .rep = factor(collapsed[["repeat"]]),
  .tab = factor(collapsed$table_no)
)
stopifnot(nrow(md) == 12L, nlevels(md$.g) == 4L, nlevels(md$.tab) == 3L)

# The frame .sf_blup_dunnett() fits before any fallback.
ctrl <- lme4::lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
fit_lmm <- suppressMessages(suppressWarnings(
  lme4::lmer(.y ~ .g + (1 | .rep) + (1 | .tab), data = md,
             REML = TRUE, control = ctrl)
))
vc <- as.data.frame(lme4::VarCorr(fit_lmm))
resid <- vc$vcov[vc$grp == "Residual"]
total <- sum(vc$vcov)
cat(sprintf("residual variance      : %.9e\n", resid))
cat(sprintf("total variance         : %.9e\n", total))
cat(sprintf("residual / total       : %.3e\n", resid / total))
cat(sprintf("optimizer code         : %d\n", fit_lmm@optinfo$conv$opt))
cat(sprintf(".sf_blup_boundary_fit  : %s\n", .sf_blup_boundary_fit(fit_lmm)))
stopifnot(
  .sf_blup_boundary_fit(fit_lmm),
  resid / total <= 1e-6,
  fit_lmm@optinfo$conv$opt == 0L
)

# ---------------------------------------------------------------------------
# 2. Pre-fix behaviour: lmerTest Satterthwaite on that fitted lmer.
#    Three convergence warnings, df collapses to ~0, p indistinguishable.
# ---------------------------------------------------------------------------
cat("\n== pre-fix path: emmeans + lmerTest Satterthwaite on the same lmer ==\n")
# lmerTest signals the convergence warnings from as.data.frame(<contrast>),
# not from contrast() itself, so keep the conversion inside the capture.
old <- capture_fit({
  emm <- emmeans::emmeans(fit_lmm, specs = ".g", lmer.df = "satterthwaite")
  ctr <- emmeans::contrast(emm, method = "dunnett", ref = 1L, adjust = "fdr")
  as.data.frame(ctr)
})
old_df <- old$value
print(old_df[, c("contrast", "estimate", "SE", "df", "t.ratio", "p.value")])
cat(sprintf("warnings: %d\n", length(old$warnings)))
cat(paste0("  ", old$warnings, collapse = "\n"), "\n")
stopifnot(
  length(old$warnings) == 3L,
  all(grepl("Model failed to converge", old$warnings, fixed = TRUE)),
  all(old_df$df < 0.01),
  abs(old_df$p.value[[1L]] - 0.959091) < 1e-5
)

# ---------------------------------------------------------------------------
# 3. Shipped path: no warnings, explicit lm fallback and message.
# ---------------------------------------------------------------------------
cat("\n== shipped path: fitBlupModels(checks = 'cvA') ==\n")
res <- capture_fit(fitBlupModels(
  data = collapsed, trait = "mean", apply_spatial = FALSE, checks = "cvA"
))
out <- res$value
d <- out$meta$dunnett
cat(sprintf("warnings               : %d\n", length(res$warnings)))
cat(sprintf("success                : %s\n", out$success))
cat(sprintf("dunnett_model          : %s\n", out$meta$dunnett_model))
cat(sprintf("dunnett_formula        : %s\n",
            attr(d, "dunnett_formula")))
cat(sprintf("dunnett_message        : %s\n", out$meta$dunnett_message))
print(d[, c("contrast", "estimate", "SE", "df", "t.ratio", "p.value")])
stopifnot(
  length(res$warnings) == 0L,
  isTRUE(out$success),
  identical(out$meta$dunnett_model, "fixed_genotype_lm"),
  grepl("fixed-effects lm", out$meta$dunnett_message, fixed = TRUE),
  all(d$df == 8L),
  max(abs(d$SE - 0.2357023)) < 1e-6,
  all(d$p.value < 1e-4)
)

# ---------------------------------------------------------------------------
# 4. The BLUP ranking fit is untouched.
# ---------------------------------------------------------------------------
cat("\n== BLUP ranking invariance ==\n")
expected <- readRDS(file.path(root, "tests", "testthat", "fixtures",
                              "blup_geno_mini.expected.rds"))
max_diff <- max(abs(out$genotype_table$blup - expected$blup))
cat(sprintf("max(abs(BLUP - expected RDS)): %.3e\n", max_diff))
cat(sprintf("levels identical       : %s\n",
            identical(out$genotype_table$level, expected$level)))
cat(sprintf("ranks identical        : %s\n",
            identical(out$genotype_table$rank, expected$rank)))
stopifnot(
  max_diff == 0,
  identical(out$genotype_table$level, expected$level),
  identical(out$genotype_table$rank, expected$rank)
)

# ---------------------------------------------------------------------------
# 5. Real data guard: project_NO3 is singular but not boundary; the
#    fallback must NOT fire and Satterthwaite stays in use.
# ---------------------------------------------------------------------------
cat("\n== project_NO3: singular RE, positive Hessian, lmer branch ==\n")
merged <- as.data.frame(readRDS(file.path(
  root, "data", "project_NO3", "project_NO3_merged_table.rds"
)))
clusters <- sort(unique(merged$dbscan_cluster[!is.na(merged$dbscan_cluster)]))
plants <- collapsePlantsBySelectedTimes(
  data = merged, trait = "height_mm", time_col = "dbscan_cluster",
  time_values = clusters, metrics = c("mean", "auc", "peak")
)
no3 <- capture_fit(fitBlupModels(
  plants, trait = "mean", apply_spatial = FALSE, checks = "Afina"
))
out3 <- no3$value
d3 <- out3$meta$dunnett
cat(sprintf("warnings               : %d\n", length(no3$warnings)))
cat(sprintf("dunnett_model          : %s\n", out3$meta$dunnett_model))
cat(sprintf("dunnett_message        : %s\n",
            if (is.null(out3$meta$dunnett_message)) "NULL" else
              out3$meta$dunnett_message))
cat(sprintf("singular / converged   : %s / %s\n",
            out3$meta$singular, out3$meta$converged))
cat(sprintf("contrast rows          : %d\n", nrow(d3)))
cat(sprintf("df range               : %.4f .. %.4f\n",
            min(d3$df), max(d3$df)))
stopifnot(
  length(no3$warnings) == 0L,
  identical(out3$meta$dunnett_model, "fixed_genotype_lmer"),
  is.null(out3$meta$dunnett_message),
  isTRUE(out3$meta$singular),
  isTRUE(out3$meta$converged),
  nrow(d3) == 34L,
  abs(min(d3$df) - 170.0203) < 1e-3,
  abs(max(d3$df) - 171.0796) < 1e-3
)

# Rebuild the exact lmer the helper used and show why it is not a failure:
# repeat variance is zero, residual variance is not at the boundary.
md3 <- data.frame(
  .y = as.numeric(plants$mean),
  .g = factor(plants$cultivar),
  .trt = factor(plants$treatment),
  .rep = factor(plants[["repeat"]]),
  .tab = factor(plants$table_no)
)
fit3 <- suppressMessages(suppressWarnings(lme4::lmer(
  stats::as.formula(attr(d3, "dunnett_formula")),
  data = md3, REML = TRUE, control = ctrl
)))
vc3 <- as.data.frame(lme4::VarCorr(fit3))
cat(sprintf("residual variance      : %.4f\n",
            vc3$vcov[vc3$grp == "Residual"]))
cat(sprintf("repeat variance        : %.4f\n",
            vc3$vcov[vc3$grp == ".rep"]))
cat(sprintf("isSingular             : %s\n", lme4::isSingular(fit3)))
cat(sprintf(".sf_blup_boundary_fit  : %s\n", .sf_blup_boundary_fit(fit3)))

# lmerTest's Satterthwaite df needs a positive Hessian of the
# variance-parameter deviance. Measure it at the fitted optimum; the singular
# repeat variance (theta = 0) is harmless, so no warning is emitted.
devfun3 <- lme4::lmer(
  stats::as.formula(attr(d3, "dunnett_formula")),
  data = md3, REML = TRUE, control = ctrl, devFunOnly = TRUE
)
h3 <- numDeriv::hessian(lmerTest:::devfun_vp, lmerTest:::getVarPar(fit3),
                        devfun = devfun3, reml = TRUE)
ev3 <- eigen(h3, symmetric = TRUE)$values
cat(sprintf("hessian eigenvalues    : %s\n",
            paste(sprintf("%.4e", ev3), collapse = " ")))
cat(sprintf("min eigenvalue         : %.4e\n", min(ev3)))
# An earlier draft keyed on isSingular() alone; it would move this harmless fit
# to the lm fallback (df 173) instead of keeping the lmer branch.
cat(sprintf("draft isSingular trigger: %s\n",
            isTRUE(lme4::isSingular(fit3) || fit3@optinfo$conv$opt != 0)))
stopifnot(
  isTRUE(lme4::isSingular(fit3)),
  !.sf_blup_boundary_fit(fit3),
  all(ev3 > 0),
  isTRUE(lme4::isSingular(fit3) || fit3@optinfo$conv$opt != 0)
)

# ---------------------------------------------------------------------------
# 6. Orchestrator's selection: time_values = 1:6. In this table only
#    dbscan_cluster 4 matches, and the shipped path returns the range quoted by
#    SF-BLUP-CONVERGENCE (df 169.9961 .. 171.1799). The all-cluster selection
#    above gives 170.0203 .. 171.0796; both keep the lmer branch.
# ---------------------------------------------------------------------------
cat("\n== project_NO3, time_values = 1:6 ==\n")
matched6 <- intersect(clusters, 1:6)
cat(sprintf("matched clusters       : %s\n",
            paste(matched6, collapse = ",")))
stopifnot(length(matched6) == 1L, matched6 == 4L)
plants6 <- collapsePlantsBySelectedTimes(
  data = merged, trait = "height_mm", time_col = "dbscan_cluster",
  time_values = 1:6, metrics = c("mean", "auc", "peak")
)
no6 <- capture_fit(fitBlupModels(
  plants6, trait = "mean", apply_spatial = FALSE, checks = "Afina"
))
out6 <- no6$value
d6 <- out6$meta$dunnett
cat(sprintf("warnings               : %d\n", length(no6$warnings)))
cat(sprintf("dunnett_model          : %s\n", out6$meta$dunnett_model))
cat(sprintf("dunnett_message        : %s\n",
            if (is.null(out6$meta$dunnett_message)) "NULL" else
              out6$meta$dunnett_message))
cat(sprintf("contrast rows          : %d\n", nrow(d6)))
cat(sprintf("df range               : %.4f .. %.4f\n",
            min(d6$df), max(d6$df)))
stopifnot(
  length(no6$warnings) == 0L,
  identical(out6$meta$dunnett_model, "fixed_genotype_lmer"),
  is.null(out6$meta$dunnett_message),
  nrow(d6) == 34L,
  abs(min(d6$df) - 169.9961) < 1e-3,
  abs(max(d6$df) - 171.1799) < 1e-3
)

cat("\nALL CHECKS PASSED\n")

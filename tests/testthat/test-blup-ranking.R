# Task 5: fitBlupModels (genotype BLUP helper)

sf_source_common("txy_parse.R")
sf_source_common("spatial_residualize.R")
sf_source_common("plant_collapse.R")
sf_source_common("blup_ranking.R")

.sf_collapsed_mini <- function() {
  fix <- readRDS(sf_fixture_path("plant_curve_mini.rds"))
  collapsePlantsBySelectedTimes(
    data = fix,
    trait = "height",
    time_col = "dbscan_cluster",
    time_values = c(1L, 2L),
    metrics = c("mean", "auc", "peak")
  )
}

test_that("genotype ranks length equals n genotypes on collapsed mini", {
  skip_if_not_installed("lme4")
  collapsed <- .sf_collapsed_mini()
  n_g <- length(unique(collapsed$cultivar))
  out <- fitBlupModels(
    data = collapsed,
    trait = "mean",
    apply_spatial = FALSE
  )
  expect_true(isTRUE(out$success) || is.null(out$success) || !isFALSE(out$success))
  expect_equal(nrow(out$genotype_table), n_g)
  expect_equal(length(out$genotype_table$rank), n_g)
  expect_equal(sort(out$genotype_table$rank), seq_len(n_g))
  expect_true(all(c("level", "blup", "rank") %in% names(out$genotype_table)))
})

test_that("1-level treatment yields empty treatment_table + message", {
  skip_if_not_installed("lme4")
  collapsed <- .sf_collapsed_mini()
  expect_equal(length(unique(collapsed$treatment)), 1L)
  out <- fitBlupModels(
    data = collapsed,
    trait = "mean",
    apply_spatial = FALSE
  )
  expect_equal(nrow(out$treatment_table), 0L)
  expect_true(is.character(out$meta$treatment_message) || is.character(out$meta$message))
  msg <- if (!is.null(out$meta$treatment_message)) {
    out$meta$treatment_message
  } else {
    out$meta$message
  }
  expect_match(msg, "treatment|level", ignore.case = TRUE)
})

test_that("multi-time raw input is blocked with success=FALSE", {
  fix <- readRDS(sf_fixture_path("plant_curve_mini.rds"))
  out <- fitBlupModels(
    data = fix,
    trait = "height",
    apply_spatial = FALSE
  )
  expect_false(isTRUE(out$success))
  expect_true(is.character(out$reason) || is.character(out$meta$reason))
  expect_true(isTRUE(out$meta$n_time_per_plant > 1) ||
    isTRUE(max(out$meta$n_time_per_plant, na.rm = TRUE) > 1))
})

test_that("genotype_table matches committed expected RDS", {
  skip_if_not_installed("lme4")
  collapsed <- .sf_collapsed_mini()
  out <- fitBlupModels(
    data = collapsed,
    trait = "mean",
    apply_spatial = FALSE,
    top_k = 20L
  )
  expected_path <- sf_fixture_path("blup_geno_mini.expected.rds")
  expect_true(file.exists(expected_path))
  expected <- readRDS(expected_path)
  actual <- out$genotype_table
  expect_equal(actual$level, expected$level)
  expect_equal(actual$rank, expected$rank)
  expect_equal(actual$blup, expected$blup, tolerance = 1e-6)
  if ("se" %in% names(expected) && "se" %in% names(actual)) {
    expect_equal(actual$se, expected$se, tolerance = 1e-6)
  }
})

test_that("nested genotype design drops the table term instead of splitting variance", {
  skip_if_not_installed("lme4")
  # 2 tables x 3 cultivars x 3 plants: every cultivar occurs on one table only,
  # so a table effect is aliased with genotype and cannot take its own variance.
  df <- expand.grid(
    plant = 1:3,
    cultivar = paste0("cv", 1:6),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  df$table_no <- ifelse(as.integer(sub("cv", "", df$cultivar)) <= 3L, 1L, 2L)
  df$mean <- 100 +
    c(0, 40)[df$table_no] +
    rep(c(0, 12, -9, 25, -15, 3), each = 3L) +
    stats::rnorm(nrow(df), sd = 2)
  df[["repeat"]] <- df$plant
  df$treatment <- "ctrl"

  out <- fitBlupModels(df, trait = "mean", apply_spatial = FALSE, top_k = 0)
  expect_true(isTRUE(out$success))
  expect_true(isTRUE(out$meta$geno_nested_in_table))
  expect_false(isTRUE(out$meta$include_table_re))
  expect_false("table_no" %in% out$varcomp$grp)
  expect_false(grepl("table_no", out$formula, fixed = TRUE))
  expect_match(out$meta$table_re_note, "aliased")

  # Dropping the column from the data gives the same fit: no variance was split.
  no_tab <- df[, setdiff(names(df), "table_no"), drop = FALSE]
  out_notab <- fitBlupModels(no_tab, trait = "mean", apply_spatial = FALSE, top_k = 0)
  vg <- function(x) x$varcomp$vcov[x$varcomp$grp == "cultivar"]
  ve <- function(x) x$varcomp$vcov[x$varcomp$grp == "Residual"]
  expect_equal(vg(out), vg(out_notab))
  expect_equal(ve(out), ve(out_notab))
  expect_equal(out$genotype_table$blup, out_notab$genotype_table$blup)

  # Entry-mean H2 is reported beside the plot-basis h2.
  expect_equal(out$r_bar, 3)
  expect_equal(out$h2, vg(out) / (vg(out) + ve(out)))
  expect_equal(out$h2_entry, vg(out) / (vg(out) + ve(out) / 3))
  expect_gt(out$h2_entry, out$h2)
})

test_that("checks non-NULL yields Dunnett contrast data.frame", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("emmeans")
  collapsed <- .sf_collapsed_mini()
  out <- NULL
  expect_no_warning(
    out <- fitBlupModels(
      data = collapsed,
      trait = "mean",
      apply_spatial = FALSE,
      checks = "cvA"
    )
  )
  expect_true(isTRUE(out$success))
  expect_true(is.data.frame(out$meta$dunnett))
  expect_gt(nrow(out$meta$dunnett), 0L)
  expect_true(any(grepl("p.?value|p.value|pvalue", names(out$meta$dunnett), ignore.case = TRUE)))
  # mini fixture: residual variance collapses to ~0 (variance partition is
  # unidentified), so the Dunnett fit falls back to a fixed-effects lm
  # instead of a non-converged lmer.
  expect_equal(attr(out$meta$dunnett, "dunnett_model"), "fixed_genotype_lm")
  expect_match(out$meta$dunnett_message, "fixed-effects lm")
})

.sf_zero_re_frame <- function() {
  # Four identical replicate blocks: the (1|.rep) variance is unidentified,
  # so lmerTest pins it at 0 while the residual variance stays healthy.
  set.seed(11)
  base <- expand.grid(.g = factor(1:6), k = 1:3)
  base$.y <- 10 + as.numeric(base$.g) * 0.4 + stats::rnorm(nrow(base), sd = 1)
  do.call(rbind, lapply(1:4, function(r) {
    block <- base
    block$.rep <- factor(r, levels = 1:4)
    block
  }))
}

.sf_fit_zero_re <- function(df, rhs = ".y ~ .g + (1 | .rep)") {
  ctrl <- lme4::lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
  suppressMessages(suppressWarnings(
    lme4::lmer(stats::as.formula(rhs), data = df, REML = TRUE, control = ctrl)
  ))
}

test_that("boundary trigger keeps lmer when only a random-effect variance is zero", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("emmeans")
  df <- .sf_zero_re_frame()
  fit <- .sf_fit_zero_re(df)
  vc <- as.data.frame(lme4::VarCorr(fit))
  resid <- vc$vcov[vc$grp == "Residual"]
  total <- sum(vc$vcov)

  # singular RE alone (project_NO3 shape): variance 0, residual far from 0
  expect_equal(vc$vcov[vc$grp == ".rep"], 0)
  expect_true(lme4::isSingular(fit))
  expect_gt(resid / total, 0.99)
  expect_false(.sf_blup_boundary_fit(fit))

  # ...and the Dunnett path keeps the Satterthwaite lmer branch
  out <- NULL
  expect_no_warning(
    out <- .sf_blup_dunnett(
      df, checks = "1", genotype_var = "cultivar",
      has_trt = FALSE, has_rep = TRUE
    )
  )
  expect_equal(attr(out, "dunnett_model"), "fixed_genotype_lmer")
  expect_null(attr(out, "dunnett_note"))
  expect_true(all(is.finite(out$df)))
  expect_gt(min(out$df), 50)
})

test_that("boundary trigger fires on residual boundary, non-convergence, non-lmer", {
  skip_if_not_installed("lme4")
  df <- .sf_zero_re_frame()

  # residual variance at the zero boundary with a healthy RE variance
  df_boundary <- df
  df_boundary$.y <- 10 + as.numeric(df_boundary$.g) * 0.4 +
    5 * as.numeric(df_boundary$.rep)
  fit_boundary <- .sf_fit_zero_re(df_boundary)
  vc <- as.data.frame(lme4::VarCorr(fit_boundary))
  resid <- vc$vcov[vc$grp == "Residual"]
  expect_lt(resid / sum(vc$vcov), 1e-6)
  expect_true(.sf_blup_boundary_fit(fit_boundary))

  # optimizer failure is a boundary signal even with a clean variance surface
  fit_opt <- .sf_fit_zero_re(df)
  fit_opt@optinfo$conv$opt <- 1L
  expect_true(.sf_blup_boundary_fit(fit_opt))

  # non-lmer fits never reach the fallback
  expect_false(.sf_blup_boundary_fit(stats::lm(.y ~ .g, data = df)))
})

test_that("skipped spatial keeps original trait in formula and meta$y_col", {
  skip_if_not_installed("lme4")
  # No X/Y → residualizeSpatial identity; must not rename response to *_spat_resid
  raw <- data.frame(
    mean = c(10, 12, 14, 16, 11, 13, 15, 17),
    cultivar = rep(c("cvA", "cvB", "cvC", "cvD"), each = 2L),
    treatment = "ctrl",
    `repeat` = rep(1:2, 4L),
    table_no = rep(1:2, each = 4L),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  out <- fitBlupModels(
    data = raw,
    trait = "mean",
    apply_spatial = TRUE
  )
  expect_true(isTRUE(out$success))
  expect_false(isTRUE(out$meta$spatial_applied))
  expect_equal(out$meta$y_col, "mean")
  expect_match(out$formula, "^mean ~")
  expect_false(grepl("_spat_resid", out$formula, fixed = TRUE))
})

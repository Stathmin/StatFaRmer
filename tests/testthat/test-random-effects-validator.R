# CHORE-STATFARMER-20261210-DEAD-RE-VALIDATOR
# The validator is wired through shiny/common/stats.R, so the drop/disable
# cases below are the model selection the app now actually runs.

sf_source_common("random_effects_validator.R")

.sf_re_frame <- function(levels_n, per_level) {
  block <- rep(paste0("b", seq_len(levels_n)), times = per_level)
  data.frame(
    value = rnorm(length(block)),
    block = factor(block),
    stringsAsFactors = FALSE
  )
}

test_that("a supported blocking factor is kept as a random intercept", {
  dat <- .sf_re_frame(4L, 5L)
  res <- buildValidatedRandomEffects(dat, "block", include_unit = FALSE)
  expect_equal(res$formula, "(1|block)")
  expect_equal(res$included, "block")
  expect_length(res$excluded, 0L)
})

test_that("fewer than three levels drops the term", {
  dat <- .sf_re_frame(2L, 5L)
  res <- buildValidatedRandomEffects(dat, "block", include_unit = FALSE)
  expect_null(res$formula)
  expect_match(res$excluded$block, "too few levels \\(2 < 3\\)")
})

test_that("50%+ tiny levels drops the term", {
  # 4 levels, 3 of them with one observation: tiny share 0.75
  dat <- data.frame(
    value = rnorm(13L),
    block = factor(c(rep("b1", 10L), "b2", "b3", "b4"))
  )
  res <- buildValidatedRandomEffects(dat, "block", include_unit = FALSE)
  expect_null(res$formula)
  expect_match(res$excluded$block, "50%\\+ levels have <3 observations")
})

test_that("a single dominant level drops the term", {
  dat <- data.frame(
    value = rnorm(102L),
    block = factor(c(rep("b1", 100L), "b2", "b3"))
  )
  res <- buildValidatedRandomEffects(dat, "block", include_unit = FALSE)
  expect_null(res$formula)
  expect_match(res$excluded$block, "95%\\+ observations in single level")
})

test_that("unit is never a random effect", {
  dat <- .sf_re_frame(4L, 5L)
  dat$unit <- paste0("u", seq_len(nrow(dat)))
  res <- buildValidatedRandomEffects(dat, "unit", include_unit = TRUE)
  expect_null(res$formula)
  expect_match(res$excluded$unit, "unit random effect disabled by design")
})

# The resolver only considers time-like high-cardinality factors as candidates.
# 11 levels, one holding 96% of the rows: the term must be dropped. A continuous
# time_numeric keeps the forced spline/lmer path non-singular.
.sf_re_resolver_data <- function() {
  block <- factor(c(rep("b1", 500L), rep(paste0("b", 2:11), each = 2L)))
  set.seed(20261210)
  data.frame(
    value = rnorm(length(block)),
    dbscan_cluster = block,
    time_numeric = seq(0, 10, length.out = length(block)),
    stringsAsFactors = FALSE
  )
}

test_that("no valid random term disables lmer in auto mode", {
  sf_source_common("anova.R")
  sf_source_common("spline.R")
  sf_source_common("model_resolver.R")
  dat <- .sf_re_resolver_data()
  res <- resolveModel(dat, "value ~ dbscan_cluster", "value")
  expect_true(res$success)
  expect_false(identical(res$model_type, "lmer"))
  expect_s3_class(res$model, "aov")
  expect_length(res$blocking_factors, 0L)
})

test_that("forced lmer still fits when no valid random term remains", {
  sf_source_common("anova.R")
  sf_source_common("spline.R")
  sf_source_common("model_resolver.R")
  dat <- .sf_re_resolver_data()
  res <- suppressWarnings(
    resolveModel(dat, "value ~ dbscan_cluster", "value", force_method = "lmer")
  )
  expect_true(res$success)
  expect_equal(res$model_type, "lmer")
  expect_true(".batch" %in% names(lme4::getME(res$model, "flist")))
})

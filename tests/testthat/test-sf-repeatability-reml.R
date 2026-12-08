# S-ICC-UNBALANCED: REML/bootstrap ICC keeps single-scan units.

sf_source_r("sf_repeatability.R")
sf_source_r("sf_repeatability_reml.R")

.sf_unbalanced_project <- function(dir) {
  proj <- file.path(dir, "project_unbalanced")
  dir.create(proj, recursive = TRUE, showWarnings = FALSE)
  raw <- utils::read.csv(
    sf_fixture_path("icc-unbalanced", "icc_unbalanced_raw.csv"),
    stringsAsFactors = FALSE
  )
  raw$timestamp_group <- as.POSIXct(raw$timestamp_group, tz = "UTC")
  raw$timestamp <- as.POSIXct(raw$timestamp, tz = "UTC")
  processed <- raw[!duplicated(paste(raw$unit, raw$timestamp_group)), ]
  saveRDS(processed, file.path(proj, "project_unbalanced_merged_table.rds"))
  saveRDS(raw, file.path(proj, "project_unbalanced_raw_merged_table.rds"))
  jsonlite::write_json(
    list(outlier_detection = list(
      outlier_detection_variables = "height"
    )),
    file.path(proj, "config.json"),
    auto_unbox = TRUE
  )
  proj
}

test_that("REML counts every unit while psych drops incomplete units", {
  root <- tempfile("sf-reml-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  proj <- .sf_unbalanced_project(root)

  psych_tab <- sf_repeatability(proj, traits = "height", scans = 2L)
  reml_tab <- sf_repeatability_reml(proj, traits = "height", boot = 50L,
                                    seed = 1L)

  expect_equal(names(reml_tab), c("trait", "date", "ICC", "lower", "upper", "n"))
  expect_equal(nrow(reml_tab), 2L)
  expect_equal(nrow(psych_tab), 2L)
  expect_equal(reml_tab$n, c(8L, 8L))
  # Date 1 has 6 complete units under psych; date 2 only 2, so psych is NA.
  expect_equal(psych_tab$n, c(6L, 2L))
  expect_true(is.na(psych_tab$ICC[[2L]]))
  expect_true(all(is.finite(reml_tab$ICC)))
  expect_true(all(is.na(reml_tab$lower) == is.na(reml_tab$upper)))
  finite <- !is.na(reml_tab$lower)
  expect_true(any(finite))
  expect_true(all(reml_tab$lower[finite] <= reml_tab$upper[finite]))

  diag <- attr(reml_tab, "diagnostics")
  expect_equal(names(diag),
               c("trait", "date", "status", "n_units", "n_obs", "n_multi"))
  expect_true(all(diag$n_units == 8L))
  expect_false(any(diag$status %in% c("insufficient", "constant")))
  expect_equal(diag$status[[2L]], "singular")
  expect_true(all(is.na(unlist(reml_tab[2L, c("lower", "upper")]))))
})

test_that("REML is deterministic and boot = 0 yields NA bounds", {
  root <- tempfile("sf-reml-det-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  proj <- .sf_unbalanced_project(root)

  first <- sf_repeatability_reml(proj, traits = "height", scans = 2L,
                                 boot = 40L, seed = 7L)
  second <- sf_repeatability_reml(proj, traits = "height", scans = 2L,
                                  boot = 40L, seed = 7L)
  expect_equal(first, second)

  no_boot <- sf_repeatability_reml(proj, traits = "height", scans = 2L,
                                   boot = 0L)
  expect_equal(no_boot$ICC, first$ICC)
  expect_true(all(is.na(no_boot$lower)))
  expect_true(all(is.na(no_boot$upper)))
  expect_equal(no_boot$n, c(8L, 8L))
})

test_that("REML keeps the six-column contract on data/project_NO3", {
  proj <- file.path(sf_repo_root(), "data", "project_NO3")

  tab <- sf_repeatability_reml(proj, boot = 0L, scans = 2L)

  expect_equal(names(tab), c("trait", "date", "ICC", "lower", "upper", "n"))
  expect_equal(nrow(tab), 616L)
  expect_false(anyDuplicated(paste(tab$trait, tab$date)) > 0L)
  expect_true(all(is.na(tab$lower)))
  expect_true(all(is.na(tab$upper)))
  expect_true(all(tab$n >= 0L))
  estimable <- !is.na(tab$ICC)
  expect_equal(sum(estimable), 560L)
  expect_true(all(is.finite(tab$ICC[estimable])))
  expect_true(all(tab$ICC[estimable] >= 0 & tab$ICC[estimable] <= 1))
})

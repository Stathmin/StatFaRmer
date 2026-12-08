# S1 digital export: trait table, ILR shape, manifest roundtrip.

source(file.path(sf_repo_root(), "R", "digital_phenotype.R"))

sf_test_digital_measurements <- function() {
  grid <- expand.grid(
    code = c("1", "2", "3"),
    plant = c("1", "2"),
    date = as.Date(c("2025-07-16", "2025-07-21", "2025-07-24")),
    stringsAsFactors = FALSE
  )
  grid$cultivar <- c("1" = "A", "2" = "B", "3" = "C")[grid$code]
  grid$unit <- paste(1L, grid$code, grid$plant, sep = ":")
  grid$table_no <- 1L
  grid[["repeat"]] <- as.integer(grid$code)
  grid$dbscan_cluster <- 1L
  grid$timestamp <- as.POSIXct(grid$date, tz = "UTC")
  grid$timestamp_group <- grid$date
  grid$trait_a <- 1 + as.integer(grid$plant) +
    as.numeric(grid$date - min(grid$date))
  grid$trait_b <- 2 + as.integer(grid$plant) +
    as.numeric(grid$date - min(grid$date))
  grid$cultivar_raw <- grid$cultivar
  grid$seed_source <- "test"

  # Two database clusters on one plant-date collapse with the config median.
  extra <- grid[1L, , drop = FALSE]
  extra$dbscan_cluster <- 2L
  extra$trait_a <- grid$trait_a[[1L]] + 4
  extra$trait_b <- grid$trait_b[[1L]] + 4
  rbind(grid, extra)
}

test_that("trait table keeps one row per unit, date and trait", {
  traits <- sf_digital_trait_table(
    sf_test_digital_measurements(),
    list(tech_agg = "median", use_iqr = FALSE, use_logit = FALSE,
         outlier_method = "iqr")
  )
  expect_equal(nrow(traits), 6L * 3L * 2L)
  expect_equal(dplyr::n_distinct(traits$unit), 6L)
  expect_equal(dplyr::n_distinct(traits$date), 3L)
  expect_equal(sort(unique(traits$tp)), c(0, 5, 8))
  expect_false(anyNA(traits$value))

  first <- dplyr::filter(traits, .data$unit == "1:1:1", .data$trait == "trait_a")
  expect_equal(nrow(first), 3L)
  expect_equal(first$n_clusters[[1L]], 2L)
  expect_equal(first$value[[1L]], median(c(2, 6)))
})

test_that("ILR basis matches the compositions Helmert basis", {
  expected <- matrix(
    c(-1 / sqrt(2), 1 / sqrt(2), 0,
      -1 / sqrt(6), -1 / sqrt(6), 2 / sqrt(6)),
    nrow = 3L, ncol = 2L
  )
  expect_equal(sf_digital_ilr_basis(3L), expected)
})

test_that("curves have unique keys and no missing estimates", {
  traits <- sf_digital_trait_table(
    sf_test_digital_measurements(),
    list(tech_agg = "median", use_iqr = FALSE, use_logit = FALSE,
         outlier_method = "iqr")
  )
  curves <- sf_digital_curves(traits)
  expect_gt(nrow(curves), 0L)
  expect_true(all(curves$estimator %in% c("lmer", "lmer_table", "lm", "ilr")))
  expect_true("ilr" %in% curves$estimator)
  expect_equal(anyDuplicated(curves[, c(
    "trait", "cultivar", "coefficient", "estimator"
  )]), 0L)
  expect_false(anyNA(curves$value))
})

test_that("export tables and manifest roundtrip", {
  traits <- sf_digital_trait_table(
    sf_test_digital_measurements(),
    list(tech_agg = "median", use_iqr = FALSE, use_logit = FALSE,
         outlier_method = "iqr")
  )
  curves <- sf_digital_curves(traits)
  units <- tibble::tibble(
    trait = c("trait_a", "trait_b"), unit = c("mm", "percent")
  )
  out <- tempfile("sf-digital-export-")
  on.exit(unlink(out, recursive = TRUE), add = TRUE)

  manifest <- sf_export_digital_tables(
    traits, curves, units, out, run_id = "test-run", version = "1.0.0"
  )
  expect_equal(manifest$counts$observations, 36L)
  expect_equal(manifest$counts$curves, nrow(curves))
  expect_equal(manifest$counts$traits, 2L)
  expect_equal(manifest$counts$plant_units, 6L)
  expect_equal(manifest$counts$dates, 3L)
  expect_equal(manifest$units$trait_a, "mm")
  expect_length(manifest$files, 4L)

  back <- sf_read_gwas_export(out)
  expect_equal(nrow(back$observations), 36L)
  expect_equal(nrow(back$curves), nrow(curves))
  expect_true(all(c("unit", "date", "tp", "trait") %in%
                    names(back$observations)))
  expect_s3_class(back$observations$date, "Date")
  expect_equal(back$manifest$run_id, "test-run")
  expect_equal(attr(back$curves, "year"), attr(traits, "year"))
})

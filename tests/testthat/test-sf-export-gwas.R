# S1: tidy unit x trait x time x value export + checksummed manifest.

sf_source_r("sf_export_gwas.R")

.sf_mini_project <- function(dir) {
  proj <- file.path(dir, "project_mini")
  dir.create(proj, recursive = TRUE, showWarnings = FALSE)
  times <- as.POSIXct(
    c("2024-01-01 10:00:00", "2024-01-02 10:00:00"), tz = "UTC"
  )
  df <- data.frame(
    unit = rep(c("1:1:1", "1:1:2"), each = 2L),
    dbscan_cluster = factor(rep(c("1", "2"), times = 2L)),
    timestamp_group = rep(times, times = 2L),
    cultivar = rep(c("A", "B"), each = 2L),
    height_mm = c(10, 12, 11, 13),
    ndvi_average = c(0.50, 0.60, 0.40, 0.55),
    stringsAsFactors = FALSE
  )
  saveRDS(df, file.path(proj, "project_mini_merged_table.rds"))
  jsonlite::write_json(
    list(processing_parameters = list(tech_agg = "mean")),
    file.path(proj, "config.json"),
    auto_unbox = TRUE
  )
  proj
}

test_that("sf_export_gwas writes the tidy contract and a checksummed manifest", {
  root <- tempfile("sf-export-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  proj <- .sf_mini_project(root)
  out <- file.path(root, "export")

  manifest <- sf_export_gwas(proj, out, run_id = "sf-test", version = "1.0.0")

  csv <- file.path(out, "phenotypes.csv")
  expect_true(file.exists(csv))
  expect_true(file.exists(file.path(out, "manifest.json")))

  tidy <- utils::read.csv(csv, stringsAsFactors = FALSE)
  expect_equal(
    names(tidy),
    c("run_id", "schema_version", "unit", "trait", "time", "value")
  )
  expect_equal(nrow(tidy), 8L)
  expect_equal(unique(tidy$run_id), "sf-test")
  expect_equal(unique(tidy$schema_version), "1.0.0")
  expect_equal(sort(unique(tidy$trait)), c("height_mm", "ndvi_average"))
  expect_equal(sort(unique(tidy$unit)), c("1:1:1", "1:1:2"))
  expect_equal(
    tidy$value[tidy$unit == "1:1:1" & tidy$trait == "height_mm"],
    c(10, 12)
  )

  expect_equal(manifest$run_id, "sf-test")
  expect_equal(manifest$version, "1.0.0")
  expect_equal(manifest$units$height_mm, "mm")
  expect_equal(manifest$units$ndvi_average, "unitless")
  expect_equal(manifest$files[[1L]]$sha256,
               digest::digest(file = csv, algo = "sha256"))
})

test_that("sf_export_gwas is byte-stable for unchanged inputs and run id", {
  root <- tempfile("sf-export-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  proj <- .sf_mini_project(root)

  first <- file.path(root, "a")
  second <- file.path(root, "b")
  sf_export_gwas(proj, first, run_id = "sf-test")
  sf_export_gwas(proj, second, run_id = "sf-test")

  expect_equal(
    digest::digest(file = file.path(first, "phenotypes.csv"), algo = "sha256"),
    digest::digest(file = file.path(second, "phenotypes.csv"), algo = "sha256")
  )
})

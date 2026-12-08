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
  expect_equal(manifest$contract, "S1 tidy phenotype export")
  expect_equal(manifest$producer, "StatFaRmer::sf_export_gwas")
  expect_equal(manifest$filters$trait_source, "numeric")
  expect_equal(manifest$filters$n_traits, 2L)
  expect_equal(manifest$filters$time_column, "timestamp_group")
  expect_equal(manifest$counts$observations, 8L)
  expect_equal(manifest$counts$units, 2L)
  expect_equal(manifest$counts$traits, 2L)
  expect_equal(manifest$counts$times, 2L)
  expect_setequal(names(manifest$units), unique(tidy$trait))
  expect_equal(manifest$units$height_mm, "mm")
  expect_equal(manifest$units$ndvi_average, "unitless")
  expect_equal(manifest$files[[1L]]$rows, 8L)
  expect_equal(manifest$files[[1L]]$sha256,
               digest::digest(file = csv, algo = "sha256"))

  # Round-trip: the ISO-8601 time column parses without a manual rebuild.
  parsed_time <- as.POSIXct(
    tidy$time, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"
  )
  expect_false(anyNA(parsed_time))
  expect_equal(
    sort(unique(parsed_time)),
    as.POSIXct(c("2024-01-01 10:00:00", "2024-01-02 10:00:00"), tz = "UTC")
  )
})

test_that("trait units follow the documented suffix contract", {
  traits <- c(
    "leaf_area_index_mm2_mm2", "digital_biomass_mm3", "leaf_area_mm2",
    "height_mm", "greenness_bin0_percent", "leaf_angle", "ndvi_average"
  )
  units <- sf_trait_units(traits)
  expect_equal(
    units$unit,
    c("ratio", "mm^3", "mm^2", "mm", "percent", "degree", "unitless")
  )
})

test_that("sf_export_gwas is byte-stable for unchanged inputs and run id", {
  root <- tempfile("sf-export-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  proj <- .sf_mini_project(root)

  first <- file.path(root, "a")
  second <- file.path(root, "b")
  sf_export_gwas(proj, first, run_id = "sf-test")
  sf_export_gwas(proj, second, run_id = "sf-test")

  for (name in c("phenotypes.csv", "manifest.json")) {
    expect_equal(
      digest::digest(file = file.path(first, name), algo = "sha256"),
      digest::digest(file = file.path(second, name), algo = "sha256"),
      info = name
    )
  }
})

test_that("sf_export_gwas row order and hash are locale-independent", {
  root <- tempfile("sf-export-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  proj <- .sf_mini_project(root)
  table_path <- file.path(proj, "project_mini_merged_table.rds")
  df <- readRDS(table_path)
  # Case and punctuation sort differently under C and en_US collation.
  df$unit <- c("B1", "a1", "A1", "b_1")
  saveRDS(df, table_path)

  original <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", original), add = TRUE)

  Sys.setlocale("LC_COLLATE", "C")
  c_dir <- file.path(root, "c")
  sf_export_gwas(proj, c_dir, run_id = "sf-test")

  tidy <- utils::read.csv(
    file.path(c_dir, "phenotypes.csv"), stringsAsFactors = FALSE
  )
  expect_equal(
    order(tidy$unit, tidy$trait, tidy$time, method = "radix"),
    seq_len(nrow(tidy))
  )

  other <- suppressWarnings(Sys.setlocale("LC_COLLATE", "en_US.UTF-8"))
  skip_if(!nzchar(other), "en_US.UTF-8 collation unavailable")
  en_dir <- file.path(root, "en")
  sf_export_gwas(proj, en_dir, run_id = "sf-test")
  for (name in c("phenotypes.csv", "manifest.json")) {
    expect_equal(
      digest::digest(file = file.path(c_dir, name), algo = "sha256"),
      digest::digest(file = file.path(en_dir, name), algo = "sha256"),
      info = name
    )
  }
})

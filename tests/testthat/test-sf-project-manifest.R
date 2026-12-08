# S4: reproducible project manifest with filters, package versions and hashes.

sf_source_r("sf_project_manifest.R")

.sf_manifest_project <- function(dir) {
  proj <- file.path(dir, "project_manifest")
  dir.create(proj, recursive = TRUE, showWarnings = FALSE)
  df <- data.frame(
    unit = c("1:1:1", "1:1:2"),
    dbscan_cluster = factor(c("1", "2")),
    height_mm = c(10, 11)
  )
  saveRDS(df, file.path(proj, "project_manifest_merged_table.rds"))
  writeLines("unit,treatment\n1:1:1,T0", file.path(proj, "handmade.csv"))
  jsonlite::write_json(
    list(
      processing_parameters = list(use_iqr = TRUE, tech_agg = "mean"),
      outlier_settings = list(outlier_method = "keep")
    ),
    file.path(proj, "config.json"),
    auto_unbox = TRUE
  )
  proj
}

test_that("project manifest records filters, versions and hashes", {
  root <- tempfile("sf-manifest-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  proj <- .sf_manifest_project(root)

  manifest <- sf_project_manifest(proj, out = file.path(root, "manifest.json"),
                                  run_id = "sf-run")

  expect_equal(manifest$run_id, "sf-run")
  expect_equal(manifest$project, "project_manifest")
  expect_equal(manifest$filters$processing_parameters$use_iqr, TRUE)
  expect_equal(manifest$filters$outlier_settings$outlier_method, "keep")
  expect_true(length(manifest$packages) > 0L)
  expect_true(!is.null(manifest$packages$digest))
  expect_equal(nrow(manifest$files), 3L)
  expect_true(all(c("path", "bytes", "sha256") %in% names(manifest$files)))
  config_row <- manifest$files[manifest$files$path == "config.json", ]
  expect_equal(config_row$sha256,
               digest::digest(file = file.path(proj, "config.json"),
                              algo = "sha256"))
})

test_that("a second manifest run on unchanged inputs is byte-identical", {
  root <- tempfile("sf-manifest-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  proj <- .sf_manifest_project(root)

  first <- sf_project_manifest(proj, out = file.path(root, "first.json"),
                               run_id = "sf-run")
  second <- sf_project_manifest(proj, out = file.path(root, "second.json"),
                                run_id = "sf-run")

  expect_equal(
    digest::digest(file = file.path(root, "first.json"), algo = "sha256"),
    digest::digest(file = file.path(root, "second.json"), algo = "sha256")
  )
  expect_equal(first$files, second$files)
})

test_that("project manifest file order and hash are locale-independent", {
  root <- tempfile("sf-manifest-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  proj <- .sf_manifest_project(root)
  # Case sorts differently under C and en_US collation.
  writeLines("x", file.path(proj, "Zeta.csv"))
  writeLines("x", file.path(proj, "alpha.csv"))

  original <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", original), add = TRUE)

  Sys.setlocale("LC_COLLATE", "C")
  c_manifest <- sf_project_manifest(
    proj, out = file.path(root, "c.json"), run_id = "sf-run"
  )
  expect_equal(
    c_manifest$files$path,
    sort(c_manifest$files$path, method = "radix")
  )

  other <- suppressWarnings(Sys.setlocale("LC_COLLATE", "en_US.UTF-8"))
  skip_if(!nzchar(other), "en_US.UTF-8 collation unavailable")
  sf_project_manifest(proj, out = file.path(root, "en.json"), run_id = "sf-run")
  expect_equal(
    digest::digest(file = file.path(root, "c.json"), algo = "sha256"),
    digest::digest(file = file.path(root, "en.json"), algo = "sha256")
  )
})

test_that("project manifest writes one documented JSON output", {
  root <- tempfile("sf-manifest-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  proj <- .sf_manifest_project(root)
  out <- file.path(root, "manifest.json")

  sf_project_manifest(proj, out = out, run_id = "sf-run")

  expect_true(file.exists(out))
  parsed <- jsonlite::read_json(out, simplifyVector = FALSE)
  expect_equal(parsed$run_id, "sf-run")
  expect_true(!is.null(parsed$filters))
  expect_true(!is.null(parsed$packages))
})

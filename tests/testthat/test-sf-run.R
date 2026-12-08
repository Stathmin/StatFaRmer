# I2: one run_id and one run manifest across the plant-to-primer chain.

sf_source_r("sf_run.R")

.sf_run_fixture <- function(dir) {
  proj <- file.path(dir, "project_run")
  dir.create(proj, recursive = TRUE, showWarnings = FALSE)
  writeLines("unit,trait\n1:1:1,height_mm", file.path(proj, "table.csv"))
  export <- file.path(dir, "export")
  dir.create(export, showWarnings = FALSE)
  jsonlite::write_json(
    list(run_id = "sf-test-run", files = "phenotypes.csv"),
    file.path(export, "manifest.json"), auto_unbox = TRUE
  )
  writeLines("run_id,unit,trait,time,value",
             file.path(export, "phenotypes.csv"))
  list(project = proj, export = export, root = dir)
}

.sf_run_chain <- function(fixture) {
  run_file <- file.path(fixture$root, "run.json")
  sf_run_start(
    fixture$project, "sf-test-run", date = "2026-12-08", out = run_file,
    inputs = list.files(fixture$project, full.names = TRUE), root = fixture$root
  )
  gwas <- file.path(fixture$root, "gwas-locus.tsv")
  marker <- file.path(fixture$root, "marker-bundle.json")
  writeLines("run_id\tlocus_id\nsf-test-run\tall:oil_pct:L01", gwas)
  writeLines('{"run_id":"sf-test-run"}', marker)
  sf_run_add_stage(
    run_file, "phenotype", "StatFaRmer::sf_export_gwas", "1.0.0",
    inputs = list.files(fixture$project, full.names = TRUE),
    outputs = list.files(fixture$export, full.names = TRUE)
  )
  sf_run_add_stage(
    run_file, "gwas", "GWASILIY", "test",
    inputs = list.files(fixture$export, full.names = TRUE),
    outputs = gwas
  )
  sf_run_add_stage(
    run_file, "marker", "tidymarkers", "0.4.0",
    inputs = gwas, outputs = marker
  )
  run_file
}

test_that("a run joins three stages under one run_id", {
  root <- tempfile("sf-run-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  fixture <- .sf_run_fixture(root)
  run_file <- .sf_run_chain(fixture)

  run <- sf_run_read(run_file)
  expect_equal(run$run_id, "sf-test-run")
  expect_equal(vapply(run$stages, function(x) x$stage, character(1)),
               c("phenotype", "gwas", "marker"))
  checks <- sf_run_verify(run_file, stop_on_error = FALSE)
  expect_true(all(checks$ok), info = paste(checks$detail[!checks$ok],
                                           collapse = "; "))
  expect_true(any(checks$check == "chain_link" & checks$ok))
})

test_that("a changed file is a visible broken link", {
  root <- tempfile("sf-run-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  fixture <- .sf_run_fixture(root)
  run_file <- .sf_run_chain(fixture)
  writeLines("tampered", file.path(fixture$root, "gwas-locus.tsv"))

  checks <- sf_run_verify(run_file, stop_on_error = FALSE)
  expect_false(all(checks$ok))
  expect_true(any(checks$stage == "gwas" & checks$check == "sha256" &
                    !checks$ok))
  expect_error(sf_run_verify(run_file), "run chain is broken")
})

test_that("a stage that does not carry the run id fails", {
  root <- tempfile("sf-run-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  fixture <- .sf_run_fixture(root)
  run_file <- .sf_run_chain(fixture)
  stage_file <- file.path(dirname(run_file), "stages", "gwas.json")
  stage <- jsonlite::read_json(stage_file, simplifyVector = FALSE)
  stage$run_id <- "another-run"
  jsonlite::write_json(stage, stage_file, auto_unbox = TRUE, pretty = TRUE)

  checks <- sf_run_verify(run_file, stop_on_error = FALSE)
  expect_false(all(checks$ok))
  expect_true(any(checks$stage == "gwas" & checks$check == "stage_run_id" &
                    !checks$ok))
})

test_that("a stage that does not consume the upstream output fails", {
  root <- tempfile("sf-run-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  fixture <- .sf_run_fixture(root)
  run_file <- .sf_run_chain(fixture)
  other <- file.path(fixture$root, "other.tsv")
  writeLines("run_id\nsf-test-run", other)
  sf_run_add_stage(
    run_file, "marker", "tidymarkers", "0.4.0",
    inputs = other, outputs = file.path(fixture$root, "marker-bundle.json")
  )

  checks <- sf_run_verify(run_file, stop_on_error = FALSE)
  link <- checks[checks$stage == "marker" & checks$check == "chain_link", ]
  expect_false(link$ok)
})

test_that("run ids are single tokens", {
  root <- tempfile("sf-run-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  fixture <- .sf_run_fixture(root)
  expect_error(
    sf_run_start(fixture$project, "bad/id", out = file.path(root, "run.json")),
    "run_id must be one non-empty token"
  )
})

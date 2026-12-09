# I2: one run_id and one run manifest across the plant-to-primer chain.

sf_source_r("sf_run.R")
sf_source_r("sf_rocrate.R")

.sf_run_assay <- "all:PC5@ilr2:L02"
.sf_run_seqs <- c(
  AS_ref = "AACAATGATGTATGAAAGAAGCAGC",
  AS_alt = "AACAATGATGTATGAAAGAAGCAGA",
  COM = "TGTCAGAAATTCGCCACCCTTTACT",
  AS_ref_tailed = "GAAGGTGACCAAGTTCATGCTAACAATGATGTATGAAAGAAGCAGC",
  AS_alt_tailed = "GAAGGTCGGAGTCAACGGATTAACAATGATGTATGAAAGAAGCAGA"
)

.sf_run_fixture <- function(dir, phenotype_run_id = "sf-test-run") {
  proj <- file.path(dir, "project_run")
  dir.create(proj, recursive = TRUE, showWarnings = FALSE)
  writeLines("unit,trait\n1:1:1,height_mm", file.path(proj, "table.csv"))
  export <- file.path(dir, "export")
  dir.create(export, showWarnings = FALSE)
  jsonlite::write_json(
    list(run_id = "sf-test-run", files = "phenotypes.csv"),
    file.path(export, "manifest.json"), auto_unbox = TRUE
  )
  writeLines(c("run_id,unit,trait,time,value",
               paste(phenotype_run_id, "1:1:1,height_mm",
                     "2026-01-01T00:00:00Z,12.5", sep = ",")),
             file.path(export, "phenotypes.csv"))
  writeLines(
    c(paste(c("index_snp", "locus", names(.sf_run_seqs)), collapse = ","),
      paste(c("NC_1_1_A_T", .sf_run_assay, .sf_run_seqs), collapse = ",")),
    file.path(dir, "panel.csv")
  )
  jsonlite::write_json(
    list(run_id = "soya-field-2026-12-01",
         locus = list(locus_id = "all:oil_pct:L01",
                      index_snp = "NC_1_1_A_T")),
    file.path(dir, "dossier-source.json"), auto_unbox = TRUE
  )
  list(project = proj, export = export, root = dir)
}

.sf_run_chain <- function(fixture, stages = sf_run_stage_order,
                          gwas_locus = "all:oil_pct:L01",
                          dossier_locus = gwas_locus,
                          gwas_snp = "NC_1_1_A_T",
                          dossier_snp = gwas_snp,
                          marker_locus = gwas_locus,
                          marker_snp = gwas_snp,
                          marker_assay = .sf_run_assay,
                          marker_panel_locus = marker_assay,
                          marker_as_ref = .sf_run_seqs[["AS_ref"]],
                          gwas_run_id = "sf-test-run") {
  run_file <- file.path(fixture$root, "run.json")
  sf_run_start(
    fixture$project, "sf-test-run", date = "2026-12-08", out = run_file,
    inputs = list.files(fixture$project, full.names = TRUE), root = fixture$root
  )
  gwas <- file.path(fixture$root, "gwas-locus.tsv")
  dossier_src <- file.path(fixture$root, "dossier-source.json")
  dossier <- file.path(fixture$root, "dossier.json")
  sidecar <- file.path(fixture$root, "dossier-provenance.json")
  marker <- file.path(fixture$root, "marker-bundle.json")
  panel <- file.path(fixture$root, "panel.csv")
  writeLines(
    c("run_id\tlocus_id\tindex_snp",
      paste(gwas_run_id, gwas_locus, gwas_snp, sep = "\t")),
    gwas
  )
  file.copy(dossier_src, dossier, overwrite = TRUE)
  jsonlite::write_json(
    list(
      run_id = "sf-test-run",
      locus_id = dossier_locus,
      index_snp = dossier_snp,
      source_sha256 = digest::digest(file = dossier_src, algo = "sha256"),
      dossier_sha256 = digest::digest(file = dossier, algo = "sha256")
    ),
    sidecar, auto_unbox = TRUE
  )
  jsonlite::write_json(
    list(run_id = "sf-test-run",
         assay_id = marker_assay,
         locus = list(locus_id = marker_locus, index_snp = marker_snp),
         source = list(path = panel, panel_locus = marker_panel_locus),
         sequences = list(
           AS_ref = marker_as_ref,
           AS_alt = .sf_run_seqs[["AS_alt"]],
           COM = .sf_run_seqs[["COM"]],
           AS_ref_tailed = .sf_run_seqs[["AS_ref_tailed"]],
           AS_alt_tailed = .sf_run_seqs[["AS_alt_tailed"]]
         )),
    marker, auto_unbox = TRUE
  )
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
  if ("dossier" %in% stages) {
    sf_run_add_stage(
      run_file, "dossier", "Merovingen", "test",
      inputs = c(gwas, dossier_src), outputs = c(dossier, sidecar)
    )
  }
  sf_run_add_stage(
    run_file, "marker", "tidymarkers", "0.4.0",
    inputs = c(panel, gwas, dossier, sidecar), outputs = marker
  )
  run_file
}

test_that("a run joins four stages under one run_id", {
  root <- tempfile("sf-run-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  fixture <- .sf_run_fixture(root)
  run_file <- .sf_run_chain(fixture)

  run <- sf_run_read(run_file)
  expect_equal(run$run_id, "sf-test-run")
  expect_equal(vapply(run$stages, function(x) x$stage, character(1)),
               c("phenotype", "gwas", "dossier", "marker"))
  checks <- sf_run_verify(run_file, stop_on_error = FALSE)
  expect_true(all(checks$ok), info = paste(checks$detail[!checks$ok],
                                           collapse = "; "))
  expect_true(any(checks$check == "chain_link" & checks$ok))
  expect_true(any(checks$check == "artifact_run_id" & checks$ok))
  expect_true(any(checks$stage == "dossier" & checks$check == "dossier_run_id"
                  & checks$ok))
})

test_that("a legacy three-stage run still verifies when asked", {
  root <- tempfile("sf-run-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  fixture <- .sf_run_fixture(root)
  run_file <- .sf_run_chain(fixture,
                            stages = c("phenotype", "gwas", "marker"))
  checks <- sf_run_verify(
    run_file, expected = c("phenotype", "gwas", "marker"),
    stop_on_error = FALSE
  )
  expect_true(all(checks$ok), info = paste(checks$detail[!checks$ok],
                                           collapse = "; "))
  expect_false(all(sf_run_verify(run_file, stop_on_error = FALSE)$ok))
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

test_that("a mutated dossier hash is named with the dossier file", {
  root <- tempfile("sf-run-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  fixture <- .sf_run_fixture(root)
  run_file <- .sf_run_chain(fixture)
  dossier <- file.path(fixture$root, "dossier.json")
  cat("\n{\"tampered\":true}\n", file = dossier, append = TRUE)

  checks <- sf_run_verify(run_file, stop_on_error = FALSE)
  broken <- checks[checks$stage == "dossier" & !checks$ok, , drop = FALSE]
  expect_true(nrow(broken) >= 1L)
  expect_true(any(broken$check %in% c("sha256", "dossier_source_hash")))
  expect_true(any(grepl("dossier.json", broken$detail)))
})

test_that("a missing marker input is named", {
  root <- tempfile("sf-run-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  fixture <- .sf_run_fixture(root)
  run_file <- .sf_run_chain(fixture)
  unlink(file.path(fixture$root, "panel.csv"))

  checks <- sf_run_verify(run_file, stop_on_error = FALSE)
  broken <- checks[checks$stage == "marker" & !checks$ok, , drop = FALSE]
  expect_true(any(broken$check == "file_exists"))
  expect_true(any(grepl("panel.csv", broken$detail)))
})

test_that("the RO-Crate repeats the plain manifest hashes", {
  root <- tempfile("sf-run-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  fixture <- .sf_run_fixture(root)
  run_file <- .sf_run_chain(fixture)
  crate <- sf_rocrate_write(run_file)

  checks <- sf_run_verify(run_file, stop_on_error = FALSE)
  expect_true(any(checks$stage == "ro-crate" &
                    checks$check == "hash_parity" & checks$ok))

  doc <- jsonlite::read_json(crate, simplifyVector = FALSE)
  graph <- doc$`@graph`
  file_node <- which(vapply(graph, function(node) {
    identical(node$`@id`, "gwas-locus.tsv")
  }, logical(1)))[[1L]]
  graph[[file_node]]$sha256 <- strrep("0", 64)
  doc$`@graph` <- graph
  jsonlite::write_json(doc, crate, auto_unbox = TRUE, pretty = TRUE)

  checks <- sf_run_verify(run_file, stop_on_error = FALSE)
  parity <- checks[checks$stage == "ro-crate" &
                     checks$check == "hash_parity", , drop = FALSE]
  expect_false(parity$ok)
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

test_that("locus evidence is joined by locus id and pinned by hash", {
  root <- tempfile("sf-run-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  dir.create(root, recursive = TRUE)
  evidence <- file.path(root, "locus-evidence.tsv")
  writeLines(
    c(paste(c("locus_id", sf_run_evidence_fields), collapse = "\t"),
      paste(c("all:trait:L03", "0.1000888", "none", "NA", "NA",
              "validated_some", "dense", "3", "not_estimable"),
            collapse = "\t")),
    evidence
  )

  row <- sf_run_locus_evidence(evidence, "all:trait:L03")
  expect_equal(names(row), sf_run_evidence_fields)
  expect_equal(row$h2_locus, 0.1000888)
  expect_equal(row$replication_status, "validated_some")
  expect_error(sf_run_locus_evidence(evidence, "all:trait:L99"),
               "no row for locus")
  expect_error(sf_run_locus_evidence(file.path(root, "missing.tsv"), "x"),
               "locus-evidence table is missing")
})

test_that("a dossier for another locus fails the cross-stage identity check", {
  for (mismatch in list(
    list(dossier_locus = "all:oil_pct:L02"),
    list(dossier_snp = "NC_1_2_A_T")
  )) {
    root <- tempfile("sf-run-")
    on.exit(unlink(root, recursive = TRUE), add = TRUE)
    fixture <- .sf_run_fixture(root)
    run_file <- do.call(.sf_run_chain, c(list(fixture), mismatch))

    checks <- sf_run_verify(run_file, stop_on_error = FALSE)
    identity <- checks[checks$stage == "dossier" &
                         checks$check == "dossier_locus_identity", , drop = FALSE]
    expect_true(nrow(identity) >= 1L)
    expect_true(any(!identity$ok))
    expect_false(all(checks$ok))
    # Every other link in the chain still verifies: only identity differs.
    expect_true(all(checks$ok[checks$check != "dossier_locus_identity"]))
    expect_error(sf_run_verify(run_file), "run chain is broken")
  }
})

test_that("a dossier and GWAS row for the same locus pass the identity check", {
  root <- tempfile("sf-run-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  fixture <- .sf_run_fixture(root)
  run_file <- .sf_run_chain(fixture)

  checks <- sf_run_verify(run_file, stop_on_error = FALSE)
  identity <- checks[checks$stage == "dossier" &
                       checks$check == "dossier_locus_identity", , drop = FALSE]
  expect_equal(nrow(identity), 2L)
  expect_true(all(identity$ok))
  marker_identity <- checks[checks$stage == "marker" &
                              checks$check == "marker_locus_identity", ,
                            drop = FALSE]
  expect_equal(nrow(marker_identity), 2L)
  expect_true(all(marker_identity$ok))
  panel_identity <- checks[checks$check == "marker_panel_identity", ,
                           drop = FALSE]
  expect_equal(nrow(panel_identity), 3L)
  expect_true(all(panel_identity$ok))
  panel_sequence <- checks[checks$check == "marker_panel_sequence", ,
                           drop = FALSE]
  expect_equal(nrow(panel_sequence), 5L)
  expect_true(all(panel_sequence$ok))
  row_ids <- checks[checks$check == "row_run_id", , drop = FALSE]
  expect_equal(nrow(row_ids), 2L)
  expect_true(all(row_ids$ok))
})

test_that("a marker bundle for another locus fails the cross-stage identity check", {
  for (mismatch in list(
    list(marker_locus = "all:oil_pct:L02"),
    list(marker_snp = "NC_1_2_A_T")
  )) {
    root <- tempfile("sf-run-")
    on.exit(unlink(root, recursive = TRUE), add = TRUE)
    fixture <- .sf_run_fixture(root)
    run_file <- do.call(.sf_run_chain, c(list(fixture), mismatch))

    checks <- sf_run_verify(run_file, stop_on_error = FALSE)
    identity <- checks[checks$stage == "marker" &
                         checks$check == "marker_locus_identity", , drop = FALSE]
    expect_equal(nrow(identity), 2L)
    expect_true(any(!identity$ok))
    expect_false(all(checks$ok))
    # Every other link in the chain still verifies: only identity differs.
    expect_true(all(checks$ok[!checks$check %in%
                                c("marker_locus_identity",
                                  "marker_panel_identity")]))
    expect_error(sf_run_verify(run_file), "run chain is broken")
  }
})

test_that("a marker bundle that disagrees with its cited panel row fails", {
  for (mismatch in list(
    list(marker_assay = "all:PC5@ilr2:L09",
         marker_panel_locus = .sf_run_assay),
    list(marker_as_ref = "TTTTTTTTTTTTTTTTTTTTTTTTT")
  )) {
    root <- tempfile("sf-run-")
    on.exit(unlink(root, recursive = TRUE), add = TRUE)
    fixture <- .sf_run_fixture(root)
    run_file <- do.call(.sf_run_chain, c(list(fixture), mismatch))

    checks <- sf_run_verify(run_file, stop_on_error = FALSE)
    panel <- checks[checks$check %in% c("marker_panel_identity",
                                        "marker_panel_sequence"), ,
                    drop = FALSE]
    expect_true(any(!panel$ok))
    expect_false(all(checks$ok))
    # Every other link in the chain still verifies: only the panel copy differs.
    expect_true(all(checks$ok[!checks$check %in%
                                c("marker_panel_identity",
                                  "marker_panel_sequence")]))
    expect_error(sf_run_verify(run_file), "run chain is broken")
  }
})

test_that("a foreign run_id row in a tabular output fails the run id check", {
  for (case in list(
    list(phenotype_run_id = "other-run", gwas_run_id = "sf-test-run"),
    list(phenotype_run_id = "sf-test-run", gwas_run_id = "other-run")
  )) {
    root <- tempfile("sf-run-")
    on.exit(unlink(root, recursive = TRUE), add = TRUE)
    fixture <- do.call(.sf_run_fixture, c(list(root), case["phenotype_run_id"]))
    run_file <- do.call(.sf_run_chain, c(list(fixture), case["gwas_run_id"]))

    checks <- sf_run_verify(run_file, stop_on_error = FALSE)
    rows <- checks[checks$check == "row_run_id", , drop = FALSE]
    expect_equal(nrow(rows), 2L)
    expect_equal(sum(!rows$ok), 1L)
    expect_false(all(checks$ok))
    # Every other link in the chain still verifies: only the row id differs.
    expect_true(all(checks$ok[checks$check != "row_run_id"]))
    expect_error(sf_run_verify(run_file), "run chain is broken")
  }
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

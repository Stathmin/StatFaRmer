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

.sf_run_evidence <- c(
  h2_locus = "0.1", cs_source = "none", cs_size = NA, cs_pip = NA,
  replication_status = "validated_some", validate_scan = "dense",
  validate_n_years = "3", loo_status = "not_estimable"
)

.sf_run_failed_checks <- "AS Tm (C) (54.4); AS GC (0.36)"
.sf_run_panel_checks <- list(
  as_gc = 0.36, as_tm = NA, com_tm = 59.35, discrimination = 0.95,
  amplicon_ref_bp = 85, pcr_allele_specific = TRUE,
  pcr_ref_products = 1, pcr_alt_products = 1,
  pcr_ref_bp = 85, pcr_alt_bp = 85,
  pcr_ref_cross_products = 1, pcr_alt_cross_products = 1,
  genome_hits_max = 2, genome_primers_multihit = 3
)
.sf_run_panel_power <- list(
  alpha_bonf = 0.000495, n96_d015 = 0.0783, n96_d020 = 0.2338,
  n288_d015 = 0.5502, n288_d020 = 0.9106
)
.sf_run_panel_tiers <- c(
  selection_tier = "A", design_tier = "A", tier = "A",
  design_verdict = "designed"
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
  evidence <- data.frame(locus_id = paste0("all:oil_pct:L0", 1:2),
                         stringsAsFactors = FALSE)
  for (field in sf_run_evidence_fields) {
    evidence[[field]] <- rep(unname(.sf_run_evidence[[field]]), 2)
  }
  utils::write.table(evidence, file.path(dir, "locus-evidence.tsv"),
                     sep = "\t", quote = FALSE, row.names = FALSE)
  loci <- data.frame(
    locus_id = paste0("all:oil_pct:L0", 1:2),
    set = "all", trait = "oil_pct",
    index_snp = c("NC_1_1_A_T", "NC_1_2_A_T"),
    chr = "1", bp = c(1L, 2L),
    p = c(0.01, 0.02), q = c(0.02, 0.04),
    effect = c(0.5, 0.6), se = c(0.1, 0.2), maf = c(0.2, 0.3),
    tier = c("bonferroni", "suggestive"), credible_set = NA_character_,
    genes = c("Glyma.01G000100", "Glyma.01G000200"),
    nearest_gene = c("Glyma.01G000050", "Glyma.01G000250"),
    gene_assembly = "Wm82.a4.v1",
    stringsAsFactors = FALSE
  )
  utils::write.table(loci, file.path(dir, "gwas-loci.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE)
  annot <- data.frame(
    locus_id = paste0("all:oil_pct:L0", 1:2),
    annotation_status = "ok",
    gene_test_top_gene = loci$genes,
    gene_test_top_p = c(0.001, 0.002),
    pathway_status = "unavailable",
    stringsAsFactors = FALSE
  )
  utils::write.table(annot, file.path(dir, "gwas-annotation.tsv"), sep = "\t",
                     quote = FALSE, row.names = FALSE)
  panel <- data.frame(
    index_snp = "NC_1_1_A_T", locus = .sf_run_assay,
    trait = "oil_pct", chr = "1", bp = 1L,
    t(.sf_run_seqs), check.names = FALSE, stringsAsFactors = FALSE
  )
  panel[names(.sf_run_panel_tiers)] <- as.list(.sf_run_panel_tiers)
  panel$failed_checks <- .sf_run_failed_checks
  panel[names(.sf_run_panel_checks)] <- .sf_run_panel_checks
  panel[paste0("power_", names(.sf_run_panel_power))] <- .sf_run_panel_power
  utils::write.csv(panel, file.path(dir, "panel.csv"), row.names = FALSE,
                   na = "NA")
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
                          marker_trait = "oil_pct",
                          marker_chr = "1",
                          marker_bp = 1L,
                          marker_assay = .sf_run_assay,
                          marker_panel_locus = marker_assay,
                          marker_as_ref = .sf_run_seqs[["AS_ref"]],
                          marker_tiers = .sf_run_panel_tiers,
                          marker_failed_checks = .sf_run_failed_checks,
                          marker_checks = .sf_run_panel_checks,
                          marker_power = .sf_run_panel_power,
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
  evidence_file <- file.path(fixture$root, "locus-evidence.tsv")
  loci_file <- file.path(fixture$root, "gwas-loci.tsv")
  annot_file <- file.path(fixture$root, "gwas-annotation.tsv")
  evidence <- utils::read.delim(evidence_file, check.names = FALSE,
                                stringsAsFactors = FALSE, na.strings = NULL)
  cite <- evidence[evidence$locus_id == gwas_locus, , drop = FALSE]
  if (!nrow(cite)) cite <- evidence[1L, , drop = FALSE]
  loci <- utils::read.delim(loci_file, check.names = FALSE,
                            stringsAsFactors = FALSE)
  src <- loci[loci$locus_id == gwas_locus, , drop = FALSE]
  if (!nrow(src)) src <- loci[1L, , drop = FALSE]
  annot <- utils::read.delim(annot_file, check.names = FALSE,
                             stringsAsFactors = FALSE)
  note <- annot[annot$locus_id == gwas_locus, , drop = FALSE]
  if (!nrow(note)) note <- annot[1L, , drop = FALSE]
  gwas_row <- cbind(
    data.frame(run_id = gwas_run_id, locus_id = gwas_locus,
               index_snp = gwas_snp, stringsAsFactors = FALSE),
    cite[sf_run_evidence_fields],
    data.frame(evidence_source = evidence_file,
               evidence_sha256 = digest::digest(file = evidence_file,
                                                algo = "sha256"),
               stringsAsFactors = FALSE),
    src[setdiff(sf_run_locus_fields, "index_snp")],
    data.frame(source_table = loci_file,
               source_sha256 = digest::digest(file = loci_file,
                                              algo = "sha256"),
               annotation_source = annot_file,
               annotation_sha256 = digest::digest(file = annot_file,
                                                  algo = "sha256"),
               stringsAsFactors = FALSE),
    note[sf_run_annotation_fields]
  )
  utils::write.table(gwas_row, gwas, sep = "\t", quote = FALSE,
                     row.names = FALSE)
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
         locus = list(locus_id = marker_locus, trait = marker_trait,
                      index_snp = marker_snp, chr = marker_chr,
                      bp = marker_bp),
         source = c(list(path = panel, panel_locus = marker_panel_locus),
                    as.list(marker_tiers)),
         sequences = list(
           AS_ref = marker_as_ref,
           AS_alt = .sf_run_seqs[["AS_alt"]],
           COM = .sf_run_seqs[["COM"]],
           AS_ref_tailed = .sf_run_seqs[["AS_ref_tailed"]],
           AS_alt_tailed = .sf_run_seqs[["AS_alt_tailed"]]
         ),
         checks = c(list(failed_checks = marker_failed_checks), marker_checks),
         power = marker_power),
    marker, auto_unbox = TRUE, digits = NA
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
  expect_equal(nrow(marker_identity), 5L)
  expect_true(all(marker_identity$ok))
  panel_identity <- checks[checks$check == "marker_panel_identity", ,
                           drop = FALSE]
  expect_equal(nrow(panel_identity), 3L)
  expect_true(all(panel_identity$ok))
  panel_sequence <- checks[checks$check == "marker_panel_sequence", ,
                           drop = FALSE]
  expect_equal(nrow(panel_sequence), 5L)
  expect_true(all(panel_sequence$ok))
  panel_check <- checks[checks$check == "marker_panel_check", , drop = FALSE]
  expect_equal(nrow(panel_check), 24L)
  expect_true(all(panel_check$ok))
  row_ids <- checks[checks$check == "row_run_id", , drop = FALSE]
  expect_equal(nrow(row_ids), 2L)
  expect_true(all(row_ids$ok))
  evidence <- checks[checks$check == "gwas_evidence_identity", , drop = FALSE]
  expect_equal(nrow(evidence), 8L)
  expect_true(all(evidence$ok))
  expect_true(any(checks$check == "gwas_evidence_hash" & checks$ok))
  source <- checks[checks$check == "gwas_source_identity", , drop = FALSE]
  expect_equal(nrow(source), 15L)
  expect_true(all(source$ok))
  expect_true(any(checks$check == "gwas_source_hash" & checks$ok))
  annotation <- checks[checks$check == "gwas_annotation_identity", ,
                       drop = FALSE]
  expect_equal(nrow(annotation), 4L)
  expect_true(all(annotation$ok))
  expect_true(any(checks$check == "gwas_annotation_hash" & checks$ok))
})

test_that("a GWAS row that disagrees with its cited locus evidence fails", {
  for (case in list(
    list(field = "h2_locus", value = "0.999"),
    list(field = "evidence_sha256", value = strrep("0", 64))
  )) {
    root <- tempfile("sf-run-")
    on.exit(unlink(root, recursive = TRUE), add = TRUE)
    fixture <- .sf_run_fixture(root)
    run_file <- .sf_run_chain(fixture)
    gwas <- file.path(fixture$root, "gwas-locus.tsv")
    tab <- utils::read.delim(gwas, check.names = FALSE, stringsAsFactors = FALSE,
                             na.strings = NULL)
    tab[[case$field]] <- case$value
    utils::write.table(tab, gwas, sep = "\t", quote = FALSE, row.names = FALSE)
    # Re-record the file hash in every stage that lists it, as a row copied
    # from another source with its hashes re-recorded would have.
    stages <- file.path(dirname(run_file), "stages")
    for (stage in c("gwas", "dossier", "marker")) {
      stage_file <- file.path(stages, paste0(stage, ".json"))
      if (!file.exists(stage_file)) next
      rec <- jsonlite::read_json(stage_file, simplifyVector = FALSE)
      resolve <- function(x) {
        path <- as.character(x$path)
        if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(fixture$root, path)
      }
      sf_run_add_stage(
        run_file, stage, rec$tool, rec$tool_version,
        inputs = vapply(rec$inputs, resolve, character(1)),
        outputs = vapply(rec$outputs, resolve, character(1))
      )
    }

    checks <- sf_run_verify(run_file, stop_on_error = FALSE)
    evidence <- checks[grepl("^gwas_evidence", checks$check), , drop = FALSE]
    expect_true(any(!evidence$ok))
    expect_false(all(checks$ok))
    # Every other link still verifies: only the cited evidence differs.
    expect_true(all(checks$ok[!grepl("^gwas_evidence", checks$check)]))
    expect_error(sf_run_verify(run_file), "run chain is broken")
  }
})

test_that("a GWAS row that disagrees with its cited locus tables fails", {
  for (case in list(
    list(field = "genes", value = "Glyma.99G999999"),
    list(field = "gene_test_top_gene", value = "Glyma.99G999999"),
    list(field = "source_sha256", value = strrep("0", 64))
  )) {
    root <- tempfile("sf-run-")
    on.exit(unlink(root, recursive = TRUE), add = TRUE)
    fixture <- .sf_run_fixture(root)
    run_file <- .sf_run_chain(fixture)
    gwas <- file.path(fixture$root, "gwas-locus.tsv")
    tab <- utils::read.delim(gwas, check.names = FALSE, stringsAsFactors = FALSE,
                             na.strings = NULL)
    tab[[case$field]] <- case$value
    utils::write.table(tab, gwas, sep = "\t", quote = FALSE, row.names = FALSE)
    # Re-record every stage hash, as an edited row would have.
    stages <- file.path(dirname(run_file), "stages")
    for (stage in c("gwas", "dossier", "marker")) {
      stage_file <- file.path(stages, paste0(stage, ".json"))
      if (!file.exists(stage_file)) next
      rec <- jsonlite::read_json(stage_file, simplifyVector = FALSE)
      resolve <- function(x) {
        path <- as.character(x$path)
        if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(fixture$root, path)
      }
      sf_run_add_stage(
        run_file, stage, rec$tool, rec$tool_version,
        inputs = vapply(rec$inputs, resolve, character(1)),
        outputs = vapply(rec$outputs, resolve, character(1))
      )
    }

    checks <- sf_run_verify(run_file, stop_on_error = FALSE)
    source <- checks[grepl("^gwas_(source|annotation)", checks$check), ,
                     drop = FALSE]
    expect_true(any(!source$ok))
    expect_false(all(checks$ok))
    # Every other link still verifies: only the cited table copy differs.
    expect_true(all(checks$ok[!grepl("^gwas_(source|annotation)",
                                     checks$check)]))
    expect_error(sf_run_verify(run_file), "run chain is broken")
  }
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
    expect_equal(nrow(identity), 5L)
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

test_that("a marker bundle that upgrades its cited panel checks fails", {
  for (mismatch in list(
    list(marker_trait = "other_trait"),
    list(marker_chr = "9"),
    list(marker_bp = 999L),
    list(marker_tiers = c(selection_tier = "A", design_tier = "C",
                          tier = "A", design_verdict = "designed")),
    list(marker_tiers = c(selection_tier = "A", design_tier = "A",
                          tier = "C", design_verdict = "designed")),
    list(marker_tiers = c(selection_tier = "A", design_tier = "A",
                          tier = "A", design_verdict = "rejected")),
    list(marker_failed_checks = "none"),
    list(marker_checks = utils::modifyList(.sf_run_panel_checks,
                                           list(discrimination = 0.11)))
  )) {
    root <- tempfile("sf-run-")
    on.exit(unlink(root, recursive = TRUE), add = TRUE)
    fixture <- .sf_run_fixture(root)
    run_file <- do.call(.sf_run_chain, c(list(fixture), mismatch))

    checks <- sf_run_verify(run_file, stop_on_error = FALSE)
    expect_equal(sum(!checks$ok), 1L,
                 info = paste(checks$detail[!checks$ok], collapse = "; "))
    expect_false(all(checks$ok))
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

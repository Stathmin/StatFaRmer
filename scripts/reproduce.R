#!/usr/bin/env Rscript
# I2: one run_id from StatFaRmer export through a GWAS locus to a KASP primer.
#
# Usage (normally through scripts/reproduce.sh):
#   Rscript scripts/reproduce.R [--run-id sf-i2-2026-12-08] [--date YYYY-MM-DD]
#
# Every stage is read from a published artifact, never rebuilt by hand:
#   StatFaRmer export -> GWAS locus table -> tidymarkers primer design.
# The run registry and its stage JSONs record tool versions, dates and hashes.

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  at <- match(name, args)
  if (is.na(at) || at == length(args)) return(default)
  args[[at + 1L]]
}
root <- normalizePath(".", mustWork = TRUE)
if (!file.exists(file.path("R", "sf_export_gwas.R"))) {
  stop("run scripts/reproduce.R from the StatFaRmer repository root",
       call. = FALSE)
}
source(file.path("R", "sf_export_gwas.R"))
source(file.path("R", "sf_project_manifest.R"))
source(file.path("R", "sf_run.R"))

project <- get_arg("--project", "data/project_NO3")
run_id <- get_arg("--run-id", Sys.getenv("SF_RUN_ID", "sf-i2-2026-12-08"))
date <- get_arg("--date", Sys.getenv("SF_RUN_DATE", format(Sys.Date())))
gwas_dir <- get_arg("--gwas-dir", Sys.getenv("GWAS_DIR", file.path("..", "GWASILIY")))
target_snp <- get_arg("--snp", Sys.getenv("GWAS_SNP", "NC_016091.4_49314955_T_C"))
region_fa <- get_arg(
  "--region", file.path("tests", "testthat", "fixtures", "i2", "soy-region.fa")
)
fixture_dir <- file.path("tests", "testthat", "fixtures", "i2")

rel <- function(path) sf_run_rel_path(path, root)
message("run_id: ", run_id, "  date: ", date)

# --- stage 1: phenotype export ----------------------------------------------
export_dir <- file.path("results", "exports", basename(project))
manifest <- sf_export_gwas(project, export_dir, run_id = run_id, version = "1.0.0")
s4_path <- file.path("results", "manifests",
                     paste0(basename(project), "-phenotype-manifest.json"))
sf_project_manifest(project, out = s4_path, run_id = run_id)
export_files <- list.files(export_dir, full.names = TRUE)
run_file <- file.path("results", "runs", run_id, "run.json")
sf_run_start(
  project, run_id, date = date, out = run_file,
  inputs = c(list.files(project, full.names = TRUE), export_files, s4_path),
  root = root
)
sf_run_add_stage(
  run_file, "phenotype", "StatFaRmer::sf_export_gwas", "1.0.0",
  inputs = list.files(project, full.names = TRUE),
  outputs = c(export_files, s4_path),
  notes = c(
    paste("observations", manifest$counts$observations),
    paste("units", manifest$counts$units),
    paste("traits", manifest$counts$traits),
    paste("times", manifest$counts$times)
  )
)
message("phenotype: ", rel(file.path(export_dir, "manifest.json")))

# --- stage 2: GWAS locus -----------------------------------------------------
gwas_table <- file.path(gwas_dir, "results", "tables", "gwas-susie.tsv")
if (!file.exists(gwas_table)) {
  gwas_table <- file.path(fixture_dir, "gwas-susie.tsv")
}
finemap_table <- file.path(gwas_dir, "results", "tables", "gwas-finemap-coloc.tsv")
if (!file.exists(finemap_table)) {
  finemap_table <- file.path(fixture_dir, "gwas-finemap-coloc.tsv")
}
loci <- utils::read.delim(gwas_table, check.names = FALSE,
                          stringsAsFactors = FALSE)
locus <- loci[loci$index_snp == target_snp, , drop = FALSE]
if (!nrow(locus)) {
  stop("GWAS table has no row for ", target_snp, call. = FALSE)
}
locus <- locus[1L, , drop = FALSE]
parts <- strsplit(target_snp, "_", fixed = TRUE)[[1L]]
if (length(parts) < 4L) stop("cannot parse SNP id: ", target_snp, call. = FALSE)
alt <- parts[[length(parts)]]
ref <- parts[[length(parts) - 1L]]
finemap <- utils::read.delim(finemap_table, check.names = FALSE,
                             stringsAsFactors = FALSE)
fine <- finemap[finemap$index_snp == target_snp, , drop = FALSE]
locus_id <- if (nrow(fine)) fine$locus_id[[1L]] else
  paste0(locus$set, ":", locus$trait, ":L01")
gene <- if (nrow(fine)) fine$nearest_gene[[1L]] else NA_character_
candidate_genes <- if (nrow(fine)) fine$genes[[1L]] else NA_character_

gwas_out <- file.path("results", "runs", run_id, "gwas-locus.tsv")
dir.create(dirname(gwas_out), recursive = TRUE, showWarnings = FALSE)
utils::write.table(
  data.frame(
    run_id = run_id,
    locus_id = locus_id,
    set = locus$set,
    trait = locus$trait,
    index_snp = target_snp,
    chr = locus$chr,
    bp = locus$bp,
    ref = ref,
    alt = alt,
    pip = locus$pip,
    nearest_gene = gene,
    genes = candidate_genes,
    source_table = rel(gwas_table),
    source_sha256 = digest::digest(file = gwas_table, algo = "sha256"),
    stringsAsFactors = FALSE
  ),
  gwas_out, sep = "\t", quote = FALSE, row.names = FALSE
)
gwas_version <- tryCatch({
  sha <- system2("git", c("-C", gwas_dir, "rev-parse", "--short", "HEAD"),
                 stdout = TRUE, stderr = FALSE)
  if (length(sha) && !is.na(sha[[1L]])) paste0("GWASILIY@", sha[[1L]]) else
    "GWASILIY@working-tree"
}, error = function(e) "GWASILIY@working-tree")
sf_run_add_stage(
  run_file, "gwas", "GWASILIY", gwas_version,
  inputs = c(file.path(export_dir, "manifest.json"), gwas_table, finemap_table),
  outputs = gwas_out,
  notes = c(paste("locus", locus_id), paste("snv", target_snp),
            paste("source", rel(gwas_table)))
)
message("gwas: ", rel(gwas_out), "  (", locus_id, ")")

# --- stage 3: marker design --------------------------------------------------
if (!requireNamespace("tidymarkers", quietly = TRUE)) {
  stop("tidymarkers is required for the marker stage", call. = FALSE)
}
genome <- tidymarkers::read_genome_fasta(region_fa)
window <- tidymarkers::snp_template(genome, names(genome)[1L], 500L, flank = 400L)
sequence <- as.character(window$seq)
if (!identical(substr(sequence, window$snp_i, window$snp_i), ref)) {
  stop("region fixture does not carry the GWAS reference allele", call. = FALSE)
}
as_primers <- tidymarkers::design_as_primers(
  window$seq, window$snp_i, ref, alt, strands = c("+", "-")
)
if (!nrow(as_primers)) stop("no allele-specific primer was designed", call. = FALSE)
best_as <- as_primers[which.max(as_primers$discrimination), , drop = FALSE]
common <- tidymarkers::design_common_primers(
  window$seq, window$snp_i, strand = best_as$strand[[1L]], n = 5L
)
common <- common[1L, , drop = FALSE]
product <- tidymarkers::in_silico_pcr(
  if (identical(best_as$strand[[1L]], "-")) common$com else best_as$ref_primer,
  if (identical(best_as$strand[[1L]], "-")) best_as$ref_primer else common$com,
  genome, max_mismatch = 0L
)
marker_dir <- file.path("results", "runs", run_id, "marker")
dir.create(marker_dir, recursive = TRUE, showWarnings = FALSE)
bundle_path <- file.path(marker_dir, "marker-bundle.json")
bundle <- list(
  schema = "StatFaRmer/marker@1",
  run_id = run_id,
  date = date,
  stage = "marker",
  tool = "tidymarkers",
  tool_version = as.character(utils::packageVersion("tidymarkers")),
  locus = list(
    locus_id = locus_id, trait = locus$trait, index_snp = target_snp,
    chr = locus$chr, bp = locus$bp, ref = ref, alt = alt
  ),
  assay = list(
    chemistry = "KASP",
    as_strand = best_as$strand[[1L]],
    as_ref_primer = best_as$ref_primer[[1L]],
    as_alt_primer = best_as$alt_primer[[1L]],
    as_tm = best_as$tm[[1L]],
    as_gc = best_as$gc[[1L]],
    discrimination = best_as$discrimination[[1L]],
    common_primer = common$com[[1L]],
    common_tm = common$com_tm[[1L]],
    common_gc = common$com_gc[[1L]],
    amplicon_start = if (nrow(product)) product$start[[1L]] else NA_integer_,
    amplicon_end = if (nrow(product)) product$end[[1L]] else NA_integer_,
    amplicon_width = if (nrow(product)) product$width[[1L]] else NA_integer_,
    in_silico_mismatches = if (nrow(product)) product$n_mismatch[[1L]] else NA
  ),
  sequence_hashes = list(
    region = digest::digest(file = region_fa, algo = "sha256"),
    as_ref_primer = digest::digest(best_as$ref_primer[[1L]], algo = "sha256",
                                   serialize = FALSE),
    as_alt_primer = digest::digest(best_as$alt_primer[[1L]], algo = "sha256",
                                   serialize = FALSE),
    common_primer = digest::digest(common$com[[1L]], algo = "sha256",
                                   serialize = FALSE)
  ),
  inputs = sf_run_files(c(region_fa, gwas_out), root = root)
)
jsonlite::write_json(bundle, bundle_path, auto_unbox = TRUE, pretty = TRUE)
sf_run_add_stage(
  run_file, "marker", "tidymarkers", bundle$tool_version,
  inputs = c(region_fa, gwas_out),
  outputs = bundle_path,
  notes = c(
    paste("KASP", bundle$assay$as_ref_primer, "/", bundle$assay$common_primer),
    paste("amplicon", bundle$assay$amplicon_width, "bp"),
    paste("discrimination", signif(bundle$assay$discrimination, 4))
  )
)
message("marker: ", rel(bundle_path))

# --- verify ------------------------------------------------------------------
checks <- sf_run_verify(run_file, stop_on_error = FALSE)
print(checks, row.names = FALSE)
if (any(!checks$ok)) {
  stop("run chain is broken; see the failed checks above", call. = FALSE)
}
cat("\nrun", run_id, "verified: export -> gwas -> marker\n")
cat("export  ", rel(file.path(export_dir, "manifest.json")), "\n")
cat("gwas    ", rel(gwas_out), "\n")
cat("marker  ", rel(bundle_path), "\n")

#!/usr/bin/env Rscript
# I2: one run_id from StatFaRmer export through a GWAS locus and a Merovingen
# dossier to a tidymarkers marker bundle.
#
# Usage (normally through scripts/reproduce.sh):
#   Rscript scripts/reproduce.R [--run-id sf-i2-2026-12-08] [--date YYYY-MM-DD]
#
# Every stage is read from a published artifact, never rebuilt by hand:
#   StatFaRmer export -> GWAS locus table (+ annotation) -> Merovingen dossier
#   -> tidymarkers validation-panel marker.
# The run registry and its stage JSONs record tool versions, dates and hashes;
# the RO-Crate envelope repeats them with typed PROV-O entities and activities.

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
source(file.path("R", "sf_rocrate.R"))

project <- get_arg("--project", "data/project_NO3")
run_id <- get_arg("--run-id", Sys.getenv("SF_RUN_ID", "sf-i2-2026-12-08"))
date <- get_arg("--date", Sys.getenv("SF_RUN_DATE", format(Sys.Date())))
gwas_dir <- get_arg("--gwas-dir", Sys.getenv("GWAS_DIR", file.path("..", "GWASILIY")))
locus_id <- get_arg(
  "--locus",
  Sys.getenv("SF_LOCUS", "all:days_flowering_end_to_ripening_start:L03")
)
dossier_src <- get_arg(
  "--dossier",
  Sys.getenv("SF_DOSSIER", file.path(
    "..", "Merovingen", "data", "dossiers", "gwas",
    "soya-field-2026-12-01", "all-days_flowering_end_to_ripening_start-L03.json"
  ))
)
panel_path <- get_arg(
  "--panel",
  Sys.getenv("SF_PANEL", file.path(
    "..", "tidymarkers", "docs", "metrics",
    "validation-panel-2026-12-01", "loci.csv"
  ))
)

rel <- function(path) sf_run_rel_path(path, root)
message("run_id: ", run_id, "  date: ", date, "  locus: ", locus_id)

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

# --- stage 2: GWAS locus + annotation ---------------------------------------
loci_path <- file.path(gwas_dir, "results", "tables", "gwas-loci.tsv")
annot_path <- file.path(gwas_dir, "results", "tables", "locus-annotation-v2.tsv")
evidence_path <- file.path(gwas_dir, "results", "tables", "locus-evidence.tsv")
if (!file.exists(loci_path)) {
  stop("GWAS locus table is missing: ", loci_path, call. = FALSE)
}
if (!file.exists(annot_path)) {
  stop("GWAS annotation table is missing: ", annot_path, call. = FALSE)
}
if (!file.exists(evidence_path)) {
  stop("GWAS locus-evidence table is missing: ", evidence_path, call. = FALSE)
}
loci <- utils::read.delim(loci_path, check.names = FALSE,
                          stringsAsFactors = FALSE)
locus <- loci[loci$locus_id == locus_id, , drop = FALSE]
if (!nrow(locus)) {
  stop("GWAS table has no row for locus ", locus_id, call. = FALSE)
}
locus <- locus[1L, , drop = FALSE]
annot <- utils::read.delim(annot_path, check.names = FALSE,
                           stringsAsFactors = FALSE)
note <- annot[annot$locus_id == locus_id, , drop = FALSE]
note <- if (nrow(note)) note[1L, , drop = FALSE] else NULL

target_snp <- as.character(locus$index_snp)
parts <- strsplit(target_snp, "_", fixed = TRUE)[[1L]]
if (length(parts) < 4L) stop("cannot parse SNP id: ", target_snp, call. = FALSE)
alt <- parts[[length(parts)]]
ref <- parts[[length(parts) - 1L]]
loci_sha <- digest::digest(file = loci_path, algo = "sha256")
annot_sha <- digest::digest(file = annot_path, algo = "sha256")
evidence <- sf_run_locus_evidence(evidence_path, locus_id)
evidence_sha <- digest::digest(file = evidence_path, algo = "sha256")
pick <- function(x) if (is.null(x)) NA else as.character(x)
gwas_out <- file.path("results", "runs", run_id, "gwas-locus.tsv")
dir.create(dirname(gwas_out), recursive = TRUE, showWarnings = FALSE)
gwas_row <- data.frame(
  run_id = run_id,
  locus_id = locus_id,
  set = locus$set,
  trait = locus$trait,
  index_snp = target_snp,
  chr = locus$chr,
  bp = locus$bp,
  ref = ref,
  alt = alt,
  p = locus$p,
  q = locus$q,
  effect = locus$effect,
  se = locus$se,
  maf = locus$maf,
  tier = locus$tier,
  credible_set = pick(locus$credible_set),
  genes = locus$genes,
  nearest_gene = locus$nearest_gene,
  gene_assembly = locus$gene_assembly,
  annotation_status = pick(note$annotation_status),
  gene_test_top_gene = pick(note$gene_test_top_gene),
  gene_test_top_p = pick(note$gene_test_top_p),
  pathway_status = pick(note$pathway_status),
  source_table = rel(loci_path),
  source_sha256 = loci_sha,
  annotation_source = rel(annot_path),
  annotation_sha256 = annot_sha,
  stringsAsFactors = FALSE
)
gwas_row <- cbind(
  gwas_row, evidence,
  evidence_source = rel(evidence_path), evidence_sha256 = evidence_sha
)
utils::write.table(
  gwas_row, gwas_out, sep = "\t", quote = FALSE, row.names = FALSE
)
gwas_version <- tryCatch({
  sha <- system2("git", c("-C", gwas_dir, "rev-parse", "--short", "HEAD"),
                 stdout = TRUE, stderr = FALSE)
  if (length(sha) && !is.na(sha[[1L]])) paste0("GWASILIY@", sha[[1L]]) else
    "GWASILIY@working-tree"
}, error = function(e) "GWASILIY@working-tree")
sf_run_add_stage(
  run_file, "gwas", "GWASILIY", gwas_version,
  inputs = c(file.path(export_dir, "manifest.json"), loci_path, annot_path,
             evidence_path),
  outputs = gwas_out,
  notes = c(paste("locus", locus_id), paste("snv", target_snp),
            paste("source", rel(loci_path)),
            paste("annotation", rel(annot_path)),
            paste("evidence", rel(evidence_path)),
            paste("h2_locus", evidence$h2_locus),
            paste("credible_set", evidence$cs_source),
            paste("replication", evidence$replication_status))
)
message("gwas: ", rel(gwas_out), "  (", locus_id, ")")

# --- stage 3: Merovingen dossier --------------------------------------------
if (!file.exists(dossier_src)) {
  stop("Merovingen dossier is missing: ", dossier_src, call. = FALSE)
}
dossier <- jsonlite::read_json(dossier_src, simplifyVector = FALSE)
dossier_dir <- file.path("results", "runs", run_id, "dossier")
dir.create(dossier_dir, recursive = TRUE, showWarnings = FALSE)
dossier_copy <- file.path(dossier_dir, "dossier.json")
if (!file.copy(dossier_src, dossier_copy, overwrite = TRUE)) {
  stop("could not copy the dossier into the run directory", call. = FALSE)
}
source_sha <- digest::digest(file = dossier_src, algo = "sha256")
copy_sha <- digest::digest(file = dossier_copy, algo = "sha256")
if (!identical(source_sha, copy_sha)) {
  stop("dossier copy does not match its source", call. = FALSE)
}
dossier_git <- if (is.null(dossier$provenance$git_sha)) "working-tree" else
  dossier$provenance$git_sha
sidecar_path <- file.path(dossier_dir, "provenance.json")
sidecar <- list(
  schema = "StatFaRmer/dossier-stage@1",
  run_id = run_id,
  date = date,
  stage = "dossier",
  tool = "Merovingen",
  tool_version = paste0("Merovingen@", dossier_git),
  source_path = rel(dossier_src),
  source_sha256 = source_sha,
  dossier_sha256 = copy_sha,
  source_run_id = dossier$locus$run_id,
  dossier_schema = dossier$schema,
  locus_id = dossier$locus$locus_id,
  index_snp = dossier$locus$index_snp,
  copied = TRUE
)
jsonlite::write_json(sidecar, sidecar_path, auto_unbox = TRUE, pretty = TRUE,
                     digits = NA, na = "null")
sf_run_add_stage(
  run_file, "dossier", "Merovingen", sidecar$tool_version,
  inputs = c(gwas_out, dossier_src),
  outputs = c(dossier_copy, sidecar_path),
  notes = c(
    paste("source", rel(dossier_src)),
    paste("upstream run", dossier$locus$run_id),
    paste("locus", dossier$locus$locus_id),
    paste("candidates", length(dossier$candidates))
  )
)
message("dossier: ", rel(dossier_copy))

# --- stage 4: tidymarkers marker bundle -------------------------------------
if (!file.exists(panel_path)) {
  stop("tidymarkers validation panel is missing: ", panel_path, call. = FALSE)
}
panel <- utils::read.csv(panel_path, check.names = FALSE,
                         stringsAsFactors = FALSE, na.strings = "NA")
prow <- panel[panel$index_snp == target_snp, , drop = FALSE]
if (!nrow(prow)) {
  stop("validation panel has no row for ", target_snp, call. = FALSE)
}
prow <- prow[1L, , drop = FALSE]
num <- function(x) suppressWarnings(as.numeric(x))
tidy_version <- tryCatch(
  as.character(utils::packageVersion("tidymarkers")),
  error = function(e) "unknown"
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
  tool_version = tidy_version,
  assay_id = as.character(prow$locus),
  locus = list(
    locus_id = locus_id, trait = locus$trait, index_snp = target_snp,
    chr = locus$chr, bp = locus$bp, ref = ref, alt = alt
  ),
  source = list(
    path = rel(panel_path),
    sha256 = digest::digest(file = panel_path, algo = "sha256"),
    panel_locus = as.character(prow$locus),
    selection_tier = as.character(prow$selection_tier),
    design_tier = as.character(prow$design_tier),
    tier = as.character(prow$tier),
    design_verdict = as.character(prow$design_verdict)
  ),
  sequences = list(
    AS_ref = as.character(prow$AS_ref),
    AS_alt = as.character(prow$AS_alt),
    COM = as.character(prow$COM),
    AS_ref_tailed = as.character(prow$AS_ref_tailed),
    AS_alt_tailed = as.character(prow$AS_alt_tailed)
  ),
  checks = list(
    failed_checks = as.character(prow$failed_checks),
    as_gc = num(prow$as_gc),
    as_tm = num(prow$as_tm),
    com_tm = num(prow$com_tm),
    discrimination = num(prow$discrimination),
    amplicon_ref_bp = num(prow$amplicon_ref_bp),
    pcr_allele_specific = as.logical(prow$pcr_allele_specific),
    pcr_ref_products = num(prow$pcr_ref_products),
    pcr_alt_products = num(prow$pcr_alt_products),
    pcr_ref_bp = num(prow$pcr_ref_bp),
    pcr_alt_bp = num(prow$pcr_alt_bp),
    pcr_ref_cross_products = num(prow$pcr_ref_cross_products),
    pcr_alt_cross_products = num(prow$pcr_alt_cross_products),
    genome_hits_max = num(prow$genome_hits_max),
    genome_primers_multihit = num(prow$genome_primers_multihit)
  ),
  power = list(
    alpha_bonf = num(prow$power_alpha_bonf),
    n96_d015 = num(prow$power_n96_d015),
    n96_d020 = num(prow$power_n96_d020),
    n288_d015 = num(prow$power_n288_d015),
    n288_d020 = num(prow$power_n288_d020)
  ),
  dossier = list(path = rel(dossier_copy), sha256 = copy_sha),
  locus_evidence = list(
    path = rel(gwas_out),
    sha256 = digest::digest(file = gwas_out, algo = "sha256")
  ),
  inputs = sf_run_files(
    c(panel_path, gwas_out, dossier_copy, sidecar_path), root = root
  )
)
jsonlite::write_json(bundle, bundle_path, auto_unbox = TRUE, pretty = TRUE,
                     digits = NA, na = "null")
sf_run_add_stage(
  run_file, "marker", "tidymarkers", tidy_version,
  inputs = c(panel_path, gwas_out, dossier_copy, sidecar_path),
  outputs = bundle_path,
  notes = c(
    paste("assay", bundle$assay_id),
    paste("primers", bundle$sequences$AS_ref, "/", bundle$sequences$AS_alt,
          "/", bundle$sequences$COM),
    paste("verdict", bundle$source$design_verdict,
          "tier", bundle$source$design_tier),
    paste("panel", rel(panel_path))
  )
)
message("marker: ", rel(bundle_path))

# --- envelope and verification ----------------------------------------------
crate_path <- sf_rocrate_write(run_file)
checks <- sf_run_verify(run_file, stop_on_error = FALSE)
print(checks, row.names = FALSE)
if (any(!checks$ok)) {
  stop("run chain is broken; see the failed checks above", call. = FALSE)
}
cat("\nrun", run_id, "verified: export -> gwas -> dossier -> marker\n")
cat("export  ", rel(file.path(export_dir, "manifest.json")), "\n")
cat("gwas    ", rel(gwas_out), "\n")
cat("dossier ", rel(dossier_copy), "\n")
cat("marker  ", rel(bundle_path), "\n")
cat("crate   ", rel(crate_path), "\n")

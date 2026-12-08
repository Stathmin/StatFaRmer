#!/usr/bin/env Rscript
# Publish the S9 digital-phenotype export consumed by GWASILIY.
#
# Usage (from the repository root):
#   Rscript scripts/sf_export_digital.R <project_dir> <out_dir> [run_id] [version]
#
# Example:
#   Rscript scripts/sf_export_digital.R \
#     data/digital-gwas-2025-07-14/project_2025-07-14_b51-91_soy \
#     results/digital-export

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop(
    "usage: sf_export_digital.R <project_dir> <out_dir> [run_id] [version]",
    call. = FALSE
  )
}
repo_root <- getwd()
script <- file.path(repo_root, "R", "digital_phenotype.R")
if (!file.exists(script)) {
  stop("run from the StatFaRmer repository root", call. = FALSE)
}
sys.source(script, envir = globalenv())

run_id <- if (length(args) >= 3L && nzchar(args[[3L]])) args[[3L]] else NULL
version <- if (length(args) >= 4L && nzchar(args[[4L]])) args[[4L]] else "1.0.0"

manifest <- sf_export_digital(
  args[[1L]], args[[2L]], run_id = run_id, version = version
)
cat(
  "wrote", manifest$counts$observations, "observations and",
  manifest$counts$curves, "curve rows to", args[[2L]], "\n"
)

# S4: reproducible project manifest: filters, package versions, file hashes.
#
# No timestamp field: a second run on unchanged inputs must produce the same
# bytes. Rerun with:
#   Rscript -e 'source("R/sf_project_manifest.R"); sf_project_manifest("data/project_NO3")'

#' Packages whose versions the phenotype layer records
#' @return Character vector of package names.
sf_manifest_packages <- function() {
  c(
    "digest", "jsonlite", "psych", "lme4", "emmeans", "ggplot2", "rmarkdown",
    "knitr", "openxlsx", "readxl"
  )
}

#' Write a reproducible manifest for one project
#'
#' @param project_dir Project directory; every file directly inside it is
#'   hashed.
#' @param out Output JSON path; defaults to
#'   `results/manifests/<project>-phenotype-manifest.json`.
#' @param run_id Stable run identifier; generated from the project and UTC time
#'   when `NULL`.
#' @return Manifest list, invisibly.
sf_project_manifest <- function(project_dir, out = NULL, run_id = NULL) {
  project <- basename(normalizePath(project_dir, mustWork = TRUE))
  config_path <- file.path(project_dir, "config.json")
  config <- if (file.exists(config_path)) {
    jsonlite::read_json(config_path, simplifyVector = TRUE)
  } else {
    list()
  }
  merged_path <- file.path(project_dir, paste0(project, "_merged_table.rds"))
  if (!file.exists(merged_path)) {
    stop("missing merged table: ", merged_path, call. = FALSE)
  }
  data <- readRDS(merged_path)
  configured <- config$outlier_detection$outlier_detection_variables
  trait_source <- if (length(configured) > 0L) "config" else "numeric"
  n_traits <- if (length(configured) > 0L) {
    length(intersect(as.character(configured), names(data)))
  } else {
    numeric_cols <- names(data)[vapply(data, is.numeric, logical(1))]
    length(setdiff(numeric_cols, c(
      "dbscan_cluster", "repeat", "timestamp", "outlier"
    )))
  }
  if (is.null(run_id)) {
    run_id <- paste0(
      "sf-", project, "-", format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")
    )
  }

  paths <- sort(list.files(project_dir, full.names = FALSE),
                method = "radix")
  files <- data.frame(
    path = paths,
    bytes = unname(file.info(file.path(project_dir, paths))$size),
    sha256 = vapply(paths, function(path) {
      digest::digest(file = file.path(project_dir, path), algo = "sha256")
    }, character(1)),
    stringsAsFactors = FALSE
  )
  row.names(files) <- NULL

  packages <- lapply(sf_manifest_packages(), function(pkg) {
    if (requireNamespace(pkg, quietly = TRUE)) {
      as.character(utils::packageVersion(pkg))
    } else {
      NA_character_
    }
  })
  names(packages) <- sf_manifest_packages()
  packages$R <- paste(R.version$major, R.version$minor, sep = ".")

  manifest <- list(
    run_id = run_id,
    schema_version = "1.0.0",
    project = project,
    generated_by = "StatFaRmer::sf_project_manifest",
    filters = list(
      processing_parameters = config$processing_parameters,
      outlier_settings = config$outlier_settings,
      trait_source = trait_source,
      n_traits = n_traits,
      unit_key = "unit",
      date_key = "timestamp_group"
    ),
    packages = packages,
    files = files
  )

  if (is.null(out)) {
    out <- file.path("results", "manifests",
                     paste0(project, "-phenotype-manifest.json"))
  }
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(
    manifest, out, auto_unbox = TRUE, pretty = TRUE, digits = NA
  )
  invisible(manifest)
}

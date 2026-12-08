# S1: publish a tidy plant unit x trait x time x value table for GWAS.
#
# One call reads a processed StatFaRmer project and writes:
#   <out_dir>/phenotypes.csv   run_id, schema_version, unit, trait, time, value
#   <out_dir>/manifest.json    run id, version, units, file hashes and counts
#
# No Shiny, no package conversion. Meant to be called from the command line.

#' Columns that describe the design, never a measured trait
#' @return Character vector of metadata column names.
sf_export_metadata_cols <- function() {
  c(
    "unit", "dbscan_cluster", "timestamp", "timestamp_group", "treatment",
    "cultivar", "v_t_r", "plant", "repeat", "outlier", "genotype", "g_alias",
    "var"
  )
}

#' Measurement unit implied by a trait name
#' @param traits Character vector of trait names.
#' @return Data frame with `trait` and `unit`.
sf_trait_units <- function(traits) {
  unit <- rep("unitless", length(traits))
  unit[grepl("_mm3$", traits)] <- "mm^3"
  unit[grepl("_mm2$", traits)] <- "mm^2"
  # Most specific suffix last: "_mm2_mm2" also matches "_mm2$".
  unit[grepl("_mm2_mm2$", traits)] <- "ratio"
  unit[grepl("_mm$", traits)] <- "mm"
  unit[grepl("_percent$", traits)] <- "percent"
  unit[grepl("angle$", traits)] <- "degree"
  data.frame(trait = traits, unit = unit, stringsAsFactors = FALSE)
}

#' Choose the trait columns of a project table
#'
#' Prefers the config's declared phenotype variables; otherwise every numeric
#' column that is not design metadata.
#'
#' @param data A project merged table.
#' @param config Parsed `config.json`.
#' @param traits Optional explicit trait names.
#' @return List with `traits` and `source` (`"argument"`, `"config"` or
#'   `"numeric"`).
sf_export_trait_cols <- function(data, config, traits = NULL) {
  if (!is.null(traits)) {
    missing <- setdiff(traits, names(data))
    if (length(missing) > 0L) {
      stop("traits absent from the table: ", paste(missing, collapse = ", "),
           call. = FALSE)
    }
    return(list(traits = traits, source = "argument"))
  }
  configured <- config$outlier_detection$outlier_detection_variables
  if (length(configured) > 0L) {
    configured <- intersect(as.character(configured), names(data))
    if (length(configured) > 0L) {
      return(list(traits = configured, source = "config"))
    }
  }
  numeric_cols <- names(data)[vapply(data, is.numeric, logical(1))]
  list(
    traits = setdiff(numeric_cols, sf_export_metadata_cols()),
    source = "numeric"
  )
}

#' ISO-8601 UTC measurement time for every row
#' @param data A project merged table.
#' @return Character vector.
sf_export_time <- function(data) {
  candidates <- c("timestamp_group", "timestamp", "dbscan_cluster")
  column <- intersect(candidates, names(data))[1L]
  if (is.na(column)) {
    stop("table has no timestamp_group, timestamp or dbscan_cluster",
         call. = FALSE)
  }
  time <- data[[column]]
  if (inherits(time, "POSIXct")) {
    return(format(time, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))
  }
  as.character(time)
}

#' Write the S1 phenotype export and its manifest
#'
#' @param project_dir Project directory with `<project>_merged_table.rds` and
#'   `config.json`.
#' @param out_dir Export directory; created when missing.
#' @param run_id Stable run identifier; generated from the project and UTC time
#'   when `NULL`.
#' @param version Export schema version.
#' @param traits Optional trait names; defaults to the config's variables.
#' @return Manifest list, invisibly.
sf_export_gwas <- function(project_dir, out_dir, run_id = NULL,
                           version = "1.0.0", traits = NULL) {
  project <- basename(normalizePath(project_dir, mustWork = TRUE))
  merged_path <- file.path(project_dir, paste0(project, "_merged_table.rds"))
  if (!file.exists(merged_path)) {
    stop("missing merged table: ", merged_path, call. = FALSE)
  }
  config_path <- file.path(project_dir, "config.json")
  config <- if (file.exists(config_path)) {
    jsonlite::read_json(config_path, simplifyVector = TRUE)
  } else {
    list()
  }
  data <- readRDS(merged_path)
  picked <- sf_export_trait_cols(data, config, traits)
  if (length(picked$traits) == 0L) {
    stop("no trait columns found in ", merged_path, call. = FALSE)
  }
  if (is.null(run_id)) {
    run_id <- paste0(
      "sf-", project, "-", format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")
    )
  }

  units <- as.character(data$unit)
  times <- sf_export_time(data)
  long <- do.call(rbind, lapply(picked$traits, function(trait) {
    data.frame(
      unit = units,
      trait = trait,
      time = times,
      value = as.numeric(data[[trait]]),
      stringsAsFactors = FALSE
    )
  }))
  long <- data.frame(
    run_id = run_id,
    schema_version = version,
    long[, c("unit", "trait", "time", "value")],
    stringsAsFactors = FALSE
  )
  # radix sorts in the C locale, so the row order and the hash do not depend on
  # the LC_COLLATE of the machine that runs the export.
  long <- long[order(long$unit, long$trait, long$time, method = "radix"), ,
               drop = FALSE]
  row.names(long) <- NULL

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  csv_path <- file.path(out_dir, "phenotypes.csv")
  utils::write.csv(long, csv_path, row.names = FALSE, na = "NA")

  trait_units <- sf_trait_units(picked$traits)
  manifest <- list(
    run_id = run_id,
    version = version,
    contract = "S1 tidy phenotype export",
    producer = "StatFaRmer::sf_export_gwas",
    source_project = project,
    filters = list(
      trait_source = picked$source,
      n_traits = length(picked$traits),
      time_column = intersect(
        c("timestamp_group", "timestamp", "dbscan_cluster"), names(data)
      )[1L],
      processing_parameters = config$processing_parameters,
      outlier_settings = config$outlier_settings
    ),
    units = as.list(stats::setNames(trait_units$unit, trait_units$trait)),
    counts = list(
      observations = nrow(long),
      units = length(unique(long$unit)),
      traits = length(unique(long$trait)),
      times = length(unique(long$time))
    ),
    files = list(list(
      path = "phenotypes.csv",
      rows = nrow(long),
      bytes = unname(file.info(csv_path)$size),
      sha256 = digest::digest(file = csv_path, algo = "sha256")
    ))
  )
  jsonlite::write_json(
    manifest, file.path(out_dir, "manifest.json"),
    auto_unbox = TRUE, pretty = TRUE, digits = NA
  )
  invisible(manifest)
}

# S3: one QC report per project: missingness, outliers, method drift.
#
# Method drift is a changed measurement pipeline, not plant growth. It is
# flagged when a date's missing-value share or outlier share moves more than
# `drift_threshold` (25 percentage points) away from that trait's usual rate
# across dates. The config's declared method switches are listed as filters.

#' Design columns that are never traits
#' @return Character vector of metadata column names.
sf_qc_metadata_cols <- function() {
  c(
    "unit", "dbscan_cluster", "timestamp", "timestamp_group", "treatment",
    "cultivar", "v_t_r", "plant", "repeat", "outlier", "genotype", "g_alias",
    "var"
  )
}

#' Flatten a named filter list to a two-column table
#' @param filters Named list.
#' @return Data frame with `filter` and `value`.
sf_qc_filters_frame <- function(filters) {
  if (length(filters) == 0L) {
    return(data.frame(filter = character(), value = character(),
                      stringsAsFactors = FALSE))
  }
  data.frame(
    filter = names(filters),
    value = vapply(filters, function(x) {
      paste(as.character(x), collapse = ", ")
    }, character(1)),
    stringsAsFactors = FALSE
  )
}

#' Missingness, outlier and method-drift tables for a project table
#'
#' @param data A processed project merged table.
#' @param traits Optional trait names; defaults to numeric non-metadata columns.
#' @param filters Named list of filters to report; may be empty.
#' @param z_threshold Robust z above which a value counts as an outlier.
#' @param drift_threshold Absolute change in missing/outlier share that flags
#'   method drift on a date.
#' @return List of tables: `missingness`, `missingness_by_date`, `outliers`,
#'   `drift`, `filters`.
sf_qc_report_tables <- function(data, traits = NULL, filters = list(),
                                z_threshold = 3, drift_threshold = 0.25) {
  if (is.null(traits)) {
    numeric_cols <- names(data)[vapply(data, is.numeric, logical(1))]
    traits <- setdiff(numeric_cols, sf_qc_metadata_cols())
  }
  traits <- intersect(traits, names(data))
  if (length(traits) == 0L) {
    stop("no trait columns found", call. = FALSE)
  }

  missingness <- do.call(rbind, lapply(traits, function(trait) {
    value <- data[[trait]]
    n_missing <- sum(is.na(value))
    data.frame(
      trait = trait, n = length(value), n_missing = n_missing,
      percent_missing = round(100 * n_missing / length(value), 2),
      stringsAsFactors = FALSE
    )
  }))
  missingness <- missingness[order(-missingness$percent_missing,
                                   missingness$trait), , drop = FALSE]
  row.names(missingness) <- NULL

  date <- as.Date(data$timestamp_group)
  missingness_by_date <- do.call(rbind, lapply(sort(unique(date)), function(d) {
    d <- as.Date(d, origin = "1970-01-01")
    rows <- date == d
    value <- as.matrix(data[rows, traits, drop = FALSE])
    data.frame(
      date = as.character(d), n = sum(rows),
      n_missing = sum(is.na(value)),
      percent_missing = round(100 * mean(is.na(value)), 2),
      stringsAsFactors = FALSE
    )
  }))

  outliers <- do.call(rbind, lapply(traits, function(trait) {
    value <- data[[trait]]
    centre <- stats::median(value, na.rm = TRUE)
    spread <- stats::mad(value, na.rm = TRUE)
    flag <- if (is.finite(spread) && spread > 0) {
      abs(value - centre) / spread > z_threshold
    } else {
      rep(FALSE, length(value))
    }
    flag[is.na(flag)] <- FALSE
    data.frame(
      trait = trait, n = sum(!is.na(value)), n_outliers = sum(flag),
      percent_outliers = round(100 * sum(flag) / sum(!is.na(value)), 2),
      stringsAsFactors = FALSE
    )
  }))
  outliers <- outliers[order(-outliers$percent_outliers, outliers$trait), ,
                       drop = FALSE]
  row.names(outliers) <- NULL

  drift <- do.call(rbind, lapply(traits, function(trait) {
    value <- data[[trait]]
    centre <- stats::median(value, na.rm = TRUE)
    spread <- stats::mad(value, na.rm = TRUE)
    flag <- if (is.finite(spread) && spread > 0) {
      abs(value - centre) / spread > z_threshold
    } else {
      rep(FALSE, length(value))
    }
    flag[is.na(flag)] <- FALSE
    by_date <- do.call(rbind, lapply(sort(unique(date)), function(d) {
      d <- as.Date(d, origin = "1970-01-01")
      rows <- date == d
      data.frame(
        trait = trait, date = as.character(d), n = sum(rows),
        missing_share = mean(is.na(value[rows])),
        outlier_share = mean(flag[rows]),
        stringsAsFactors = FALSE
      )
    }))
    by_date
  }))
  drift$drift <- FALSE
  for (trait in unique(drift$trait)) {
    rows <- drift$trait == trait
    usual_missing <- stats::median(drift$missing_share[rows])
    usual_outlier <- stats::median(drift$outlier_share[rows])
    drift$drift[rows] <-
      abs(drift$missing_share[rows] - usual_missing) > drift_threshold |
      abs(drift$outlier_share[rows] - usual_outlier) > drift_threshold
  }
  drift <- drift[order(drift$trait, drift$date), , drop = FALSE]
  row.names(drift) <- NULL

  list(
    missingness = missingness,
    missingness_by_date = missingness_by_date,
    outliers = outliers,
    drift = drift,
    filters = sf_qc_filters_frame(filters)
  )
}

#' Render the QC report for one project
#'
#' @param project_dir Project directory with `<project>_merged_table.rds` and
#'   `config.json`.
#' @param out_file Output HTML path; defaults to
#'   `results/reports/qc-<project>.html`.
#' @param title Optional report title.
#' @return Path to the rendered HTML, invisibly.
sf_qc_report <- function(project_dir, out_file = NULL, title = NULL) {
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
  date <- as.Date(data$timestamp_group)
  if (is.null(title)) {
    title <- paste("QC report:", project)
  }

  filters <- list(
    project = project,
    trait_source = if (length(
      config$outlier_detection$outlier_detection_variables
    ) > 0L) "config" else "numeric",
    outlier_method = config$outlier_settings$outlier_method,
    use_iqr = config$processing_parameters$use_iqr,
    use_logit = config$processing_parameters$use_logit,
    tech_agg = config$processing_parameters$tech_agg,
    iqr_factors = config$processing_parameters$iqr_factors,
    outlier_threshold = "robust |z| > 3",
    drift_threshold = "25 percentage points"
  )
  qc <- sf_qc_report_tables(data, filters = filters)

  if (is.null(out_file)) {
    out_file <- file.path("results", "reports", paste0("qc-", project, ".html"))
  }
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(
    normalizePath(dirname(out_file), mustWork = TRUE), basename(out_file)
  )

  n_flagged <- sum(qc$drift$drift)
  rmd <- c(
    "---",
    paste0('title: "', title, '"'),
    "output: html_document",
    "---",
    "",
    "```{r setup, include=FALSE}",
    "knitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE)",
    "```",
    "",
    "## Scope",
    "",
    paste0(
      "Project **", project, "**: ", nrow(data), " rows, ",
      length(unique(data$unit)), " plant units, ",
      length(unique(date)), " measurement dates."
    ),
    "",
    "## Filters used",
    "",
    "```{r}",
    "knitr::kable(qc$filters)",
    "```",
    "",
    "## Missingness",
    "",
    "Per trait, missing values and percent missing:",
    "",
    "```{r}",
    "knitr::kable(qc$missingness)",
    "```",
    "",
    "Per date, share of missing trait values:",
    "",
    "```{r}",
    "knitr::kable(qc$missingness_by_date)",
    "```",
    "",
    "## Outliers",
    "",
    "Robust z score from the trait median and MAD; threshold in the filters:",
    "",
    "```{r}",
    "knitr::kable(qc$outliers)",
    "```",
    "",
    "## Method drift",
    "",
    paste0(
      "A date is flagged when its missing-value share or outlier share moves ",
      "more than the drift threshold from the trait's usual rate. ",
      n_flagged, " trait x date rows are flagged."
    ),
    "",
    "```{r}",
    "knitr::kable(qc$drift[qc$drift$drift, , drop = FALSE])",
    "```",
    ""
  )
  rmd_path <- tempfile(fileext = ".Rmd")
  writeLines(rmd, rmd_path)
  on.exit(unlink(rmd_path), add = TRUE)
  rmarkdown::render(rmd_path, output_file = out_file,
                    envir = environment(), quiet = TRUE)
  invisible(out_file)
}

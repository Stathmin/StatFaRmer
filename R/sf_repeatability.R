# S2: repeatability (ICC) of each trait on each measurement date.
#
# Estimator: ICC(2,1), two-way random effects, absolute agreement, single
# rater, via psych::ICC(). The confidence interval is psych's F-based interval
# for ICC2. A rater is one technical scan, so this measures how well repeated
# scans of the same plant agree on a date.
#
# Scans come from <project>_raw_merged_table.rds; the processed table supplies
# the trait list and the retained unit x date keys, so pilot dates dropped by
# the wizard stay dropped here.

#' Design columns that are never traits
#' @return Character vector of metadata column names.
sf_repeatability_metadata_cols <- function() {
  c(
    "unit", "dbscan_cluster", "timestamp", "timestamp_group", "treatment",
    "cultivar", "v_t_r", "plant", "repeat", "outlier", "genotype", "g_alias",
    "var"
  )
}

#' Repeatability table for one project
#'
#' @param project_dir Project directory with processed and raw merged tables
#'   plus `config.json`.
#' @param traits Optional trait names; defaults to the config's variables, else
#'   every numeric non-metadata column.
#' @param out Optional TSV path; the table is written when given.
#' @param scans Number of repeated technical scans used as raters.
#' @return Data frame with exactly `trait`, `date`, `ICC`, `lower`, `upper`,
#'   `n`. One row per trait x date in the filtered data; a key that cannot be
#'   estimated has `NA` for `ICC`, `lower` and `upper`.
sf_repeatability <- function(project_dir, traits = NULL, out = NULL,
                             scans = 2L) {
  project <- basename(normalizePath(project_dir, mustWork = TRUE))
  processed_path <- file.path(project_dir, paste0(project, "_merged_table.rds"))
  raw_path <- file.path(project_dir,
                        paste0(project, "_raw_merged_table.rds"))
  if (!file.exists(processed_path) || !file.exists(raw_path)) {
    stop("project needs processed and raw merged tables: ", project_dir,
         call. = FALSE)
  }
  processed <- readRDS(processed_path)
  raw <- as.data.frame(readRDS(raw_path))

  if (is.null(traits)) {
    config_path <- file.path(project_dir, "config.json")
    config <- if (file.exists(config_path)) {
      jsonlite::read_json(config_path, simplifyVector = TRUE)
    } else {
      list()
    }
    traits <- config$outlier_detection$outlier_detection_variables
    if (length(traits) == 0L) {
      numeric_cols <- names(raw)[vapply(raw, is.numeric, logical(1))]
      traits <- setdiff(numeric_cols, sf_repeatability_metadata_cols())
    }
    traits <- intersect(as.character(traits), names(raw))
  }
  if (length(traits) == 0L) {
    stop("no trait columns found in ", raw_path, call. = FALSE)
  }

  keep <- unique(paste(
    processed$unit, as.Date(processed$timestamp_group)
  ))
  raw$date <- as.Date(raw$timestamp_group)
  raw <- raw[paste(raw$unit, raw$date) %in% keep, , drop = FALSE]
  raw <- raw[order(raw$unit, raw$date, raw$timestamp), , drop = FALSE]
  raw$scan <- stats::ave(
    seq_len(nrow(raw)), paste(raw$unit, raw$date), FUN = seq_along
  )
  raw <- raw[raw$scan <= scans, , drop = FALSE]

  dates <- sort(unique(raw$date))
  rows <- list()
  for (trait in traits) {
    for (date_index in seq_along(dates)) {
      date <- dates[date_index]
      day <- raw[raw$date == date, c("unit", "scan", trait), drop = FALSE]
      day <- day[!is.na(day[[trait]]), , drop = FALSE]
      n_complete <- 0L
      icc_row <- NULL
      if (nrow(day) > 0L) {
        wide <- stats::reshape(
          day, idvar = "unit", timevar = "scan", direction = "wide"
        )
        mat <- as.matrix(wide[, setdiff(names(wide), "unit"), drop = FALSE])
        mat <- mat[stats::complete.cases(mat), , drop = FALSE]
        n_complete <- nrow(mat)
        if (nrow(mat) >= 3L && ncol(mat) >= 2L &&
            stats::sd(as.vector(mat)) != 0 &&
            !all(apply(mat, 2L, stats::sd) == 0)) {
          fit <- try(
            suppressMessages(suppressWarnings(psych::ICC(mat))),
            silent = TRUE
          )
          if (!inherits(fit, "try-error")) {
            candidate <- fit$results[fit$results$type == "ICC2", , drop = FALSE]
            if (nrow(candidate) == 1L) {
              bounds <- c(candidate$ICC, candidate[["lower bound"]],
                          candidate[["upper bound"]])
              if (all(is.finite(bounds))) {
                icc_row <- candidate
              }
            }
          }
        }
      }
      # Every trait x date keeps a row. An unestimable key carries NA bounds
      # and its complete-unit count so downstream joins see the gap.
      if (is.null(icc_row)) {
        rows[[length(rows) + 1L]] <- data.frame(
          trait = trait,
          date = as.character(date),
          ICC = NA_real_,
          lower = NA_real_,
          upper = NA_real_,
          n = as.integer(n_complete),
          stringsAsFactors = FALSE
        )
      } else {
        rows[[length(rows) + 1L]] <- data.frame(
          trait = trait,
          date = as.character(date),
          ICC = icc_row$ICC,
          lower = icc_row[["lower bound"]],
          upper = icc_row[["upper bound"]],
          n = as.integer(n_complete),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(rows) == 0L) {
    tab <- data.frame(
      trait = character(), date = character(), ICC = numeric(),
      lower = numeric(), upper = numeric(), n = integer()
    )
  } else {
    tab <- do.call(rbind, rows)
    tab <- tab[order(tab$trait, tab$date), , drop = FALSE]
    row.names(tab) <- NULL
  }

  if (!is.null(out)) {
    dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
    utils::write.table(
      tab, out, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA"
    )
  }
  tab
}

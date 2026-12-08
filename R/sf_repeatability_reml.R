# S-ICC-UNBALANCED: REML mixed-model ICC for unbalanced repeated scans.
#
# Estimator: y = mu + u_unit + s_scan + e, all variance components by REML
# through lme4::lmer(). ICC = var_unit / (var_unit + var_scan + var_resid).
# Unlike psych::ICC(), which needs a complete unit x scan rectangle, every
# plant with at least one non-missing scan contributes to the fit.
#
# Interval: percentile parametric bootstrap (lme4::bootMer) with a fixed seed.
# A singular or non-converged fit, or boot = 0, leaves the bounds NA; no
# interval is invented when the fit does not support one.

#' Design columns that are never traits (same set as S2)
#' @return Character vector of metadata column names.
sf_repeatability_reml_metadata_cols <- function() {
  c(
    "unit", "dbscan_cluster", "timestamp", "timestamp_group", "treatment",
    "cultivar", "v_t_r", "plant", "repeat", "outlier", "genotype", "g_alias",
    "var", "date", "scan", "value"
  )
}

#' ICC from a fitted lme4 model
#' @param fit An `lme4::lmer()` fit with `(1 | unit)` and `(1 | scan)`.
#' @return Numeric ICC, or `NA_real_` when the variance components are invalid.
sf_repeatability_reml_icc <- function(fit) {
  vc <- try(as.data.frame(lme4::VarCorr(fit)), silent = TRUE)
  if (inherits(vc, "try-error") || !all(c("grp", "vcov") %in% names(vc))) {
    return(NA_real_)
  }
  var_of <- function(group) {
    hit <- vc$vcov[vc$grp == group]
    if (length(hit) == 0L) 0 else hit[[1L]]
  }
  var_unit <- var_of("unit")
  var_scan <- var_of("scan")
  var_resid <- var_of("Residual")
  total <- var_unit + var_scan + var_resid
  if (!is.finite(total) || total <= 0) {
    return(NA_real_)
  }
  var_unit / total
}

#' REML/bootstrap ICC table for one project
#'
#' @param project_dir Project directory with processed and raw merged tables
#'   plus `config.json`.
#' @param traits Optional trait names; defaults to the config's variables, else
#'   every numeric non-metadata column.
#' @param out Optional TSV path; the table is written when given.
#' @param scans Number of repeated technical scans used; `NULL` (default) uses
#'   every available scan.
#' @param boot Number of parametric bootstrap replicates; `0` skips the interval
#'   and returns `NA` bounds.
#' @param seed Fixed bootstrap seed, so reruns on the same data are identical.
#' @return Data frame with exactly `trait`, `date`, `ICC`, `lower`, `upper`, `n`.
#'   `n` counts distinct units with at least one non-missing observation. A key
#'   that cannot be estimated has `NA` values. The `diagnostics` attribute holds
#'   one row per key with `status` (`ok`, `insufficient`, `constant`,
#'   `singular`, `nonconverged`, `bootstrap_failed`) and its counts.
sf_repeatability_reml <- function(project_dir, traits = NULL, out = NULL,
                                  scans = NULL, boot = 100L, seed = 1L) {
  if (length(boot) != 1L || is.na(boot) || boot < 0) {
    stop("boot must be a non-negative number", call. = FALSE)
  }
  boot <- as.integer(boot)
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
      traits <- setdiff(numeric_cols, sf_repeatability_reml_metadata_cols())
    }
    traits <- intersect(as.character(traits), names(raw))
  }
  if (length(traits) == 0L) {
    stop("no trait columns found in ", raw_path, call. = FALSE)
  }

  # Same unit x date filter as S2: the processed table decides which keys stay.
  keep <- unique(paste(
    processed$unit, as.Date(processed$timestamp_group)
  ))
  raw$date <- as.Date(raw$timestamp_group)
  raw <- raw[paste(raw$unit, raw$date) %in% keep, , drop = FALSE]
  raw <- raw[order(raw$unit, raw$date, raw$timestamp), , drop = FALSE]
  raw$scan <- stats::ave(
    seq_len(nrow(raw)), paste(raw$unit, raw$date), FUN = seq_along
  )
  if (!is.null(scans)) {
    raw <- raw[raw$scan <= scans, , drop = FALSE]
  }

  dates <- sort(unique(raw$date))
  rows <- list()
  diagnostics <- list()
  for (trait in traits) {
    for (date_index in seq_along(dates)) {
      date <- dates[date_index]
      day <- raw[raw$date == date, c("unit", "scan", trait), drop = FALSE]
      day <- day[!is.na(day[[trait]]), , drop = FALSE]
      names(day)[names(day) == trait] <- "value"
      n_units <- length(unique(day$unit))
      n_obs <- nrow(day)
      per_unit <- table(day$unit)
      n_multi <- sum(per_unit >= 2L)
      status <- "ok"
      icc <- NA_real_
      lower <- NA_real_
      upper <- NA_real_

      if (n_units < 2L || n_obs < 3L) {
        status <- "insufficient"
      } else if (n_multi < 2L) {
        status <- "insufficient_replication"
      } else if (stats::sd(day$value) == 0) {
        status <- "constant"
      } else {
        day$unit <- factor(day$unit)
        day$scan <- factor(day$scan)
        fit <- try(
          suppressMessages(suppressWarnings(lme4::lmer(
            value ~ 1 + (1 | unit) + (1 | scan), data = day
          ))),
          silent = TRUE
        )
        if (inherits(fit, "try-error")) {
          status <- "nonconverged"
        } else {
          icc <- sf_repeatability_reml_icc(fit)
          conv <- fit@optinfo$conv$lme4$messages
          conv <- setdiff(
            conv, "boundary (singular) fit: see help('isSingular')"
          )
          bad_conv <- length(conv) > 0L ||
            !isTRUE(fit@optinfo$conv$opt == 0)
          if (!is.finite(icc)) {
            status <- "nonconverged"
            icc <- NA_real_
          } else if (bad_conv) {
            # Keep the point estimate but withhold the interval: the optimizer
            # did not meet its tolerance, so a bootstrap interval is not honest.
            status <- "nonconverged"
          } else if (lme4::isSingular(fit)) {
            # The point estimate is still the REML estimate; the bootstrap
            # interval is withheld because a boundary fit does not support one.
            status <- "singular"
          } else if (boot > 0L) {
            bo <- try(
              suppressMessages(suppressWarnings(lme4::bootMer(
                fit, sf_repeatability_reml_icc, nsim = boot,
                type = "parametric", use.u = FALSE, seed = seed
              ))),
              silent = TRUE
            )
            if (inherits(bo, "try-error")) {
              status <- "bootstrap_failed"
            } else {
              vals <- as.numeric(bo$t)
              vals <- vals[is.finite(vals)]
              if (length(vals) < max(10L, boot %/% 2L)) {
                status <- "bootstrap_failed"
              } else {
                qs <- stats::quantile(vals, c(0.025, 0.975),
                                      names = FALSE, type = 7)
                lower <- qs[[1L]]
                upper <- qs[[2L]]
              }
            }
          }
        }
      }

      if (status != "ok") {
        lower <- NA_real_
        upper <- NA_real_
      }
      rows[[length(rows) + 1L]] <- data.frame(
        trait = trait,
        date = as.character(date),
        ICC = icc,
        lower = lower,
        upper = upper,
        n = as.integer(n_units),
        stringsAsFactors = FALSE
      )
      diagnostics[[length(diagnostics) + 1L]] <- data.frame(
        trait = trait,
        date = as.character(date),
        status = status,
        n_units = as.integer(n_units),
        n_obs = as.integer(n_obs),
        n_multi = as.integer(n_multi),
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(rows) == 0L) {
    tab <- data.frame(
      trait = character(), date = character(), ICC = numeric(),
      lower = numeric(), upper = numeric(), n = integer()
    )
    diag_tab <- data.frame(
      trait = character(), date = character(), status = character(),
      n_units = integer(), n_obs = integer(), n_multi = integer()
    )
  } else {
    tab <- do.call(rbind, rows)
    tab <- tab[order(tab$trait, tab$date), , drop = FALSE]
    row.names(tab) <- NULL
    diag_tab <- do.call(rbind, diagnostics)
    diag_tab <- diag_tab[order(diag_tab$trait, diag_tab$date), , drop = FALSE]
    row.names(diag_tab) <- NULL
  }
  attr(tab, "diagnostics") <- diag_tab

  if (!is.null(out)) {
    dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
    utils::write.table(
      tab, out, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA"
    )
  }
  tab
}

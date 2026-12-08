# Digital phenotype layer for soybean PlantEye / TraitFinder experiments.
#
# This is the reproducible, non-Shiny path: ingest the merged StatFaRmer table,
# apply the config value rules, aggregate to one value per plant x date x
# parameter, fit reaction norms (mixed model, weighted lm fallback, growth ILR)
# and publish the S1 export that GWASILIY reads.
#
# The algorithms are ported from GWASILIY R/digital_traits.R and
# R/digital_glasshouse.R. Names are prefixed `sf_digital_` / `sf_export_` so a
# source of both projects in one session cannot collide.

#' Read a StatFaRmer project config
#' @param path Path to `config.json`.
#' @return Named list.
sf_digital_read_config <- function(path) {
  if (!file.exists(path)) {
    stop("missing digital config: ", path, call. = FALSE)
  }
  jsonlite::read_json(path, simplifyVector = TRUE)
}

#' Read the glasshouse cultivar register and canonicalise names
#'
#' A small committed alias table repairs the two names the GWASILIY register
#' rewrites (`Мрiя` -> `Мрия`, `СамЕЦ` -> `Самец`). Everything else keeps the
#' register spelling.
#'
#' @param xlsx Path to `Данные_о_сортах_сои_на_посев_в_стекляшке_SSB.xlsx`.
#' @param aliases Optional two-column alias file (`cultivar_raw`, `cultivar`).
#' @return Tibble with `code`, `cultivar`, `cultivar_raw`, `seed_source`.
sf_digital_read_cultivar_map <- function(xlsx, aliases = NULL) {
  if (!file.exists(xlsx)) {
    stop("missing cultivar register: ", xlsx, call. = FALSE)
  }
  raw <- suppressMessages(readxl::read_excel(
    xlsx, sheet = "Лист1", .name_repair = "minimal"
  ))
  needed <- c("№", "Сорт", "Откуда получены семена коллекции")
  missing <- setdiff(needed, names(raw))
  if (length(missing) > 0L) {
    stop("cultivar register misses: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  out <- tibble::tibble(
    code = stringr::str_trim(as.character(raw[["№"]])),
    cultivar = stringr::str_trim(as.character(raw[["Сорт"]])),
    cultivar_raw = stringr::str_trim(as.character(raw[["Сорт"]])),
    seed_source = stringr::str_trim(
      as.character(raw[["Откуда получены семена коллекции"]])
    )
  )
  out <- dplyr::filter(out, !is.na(.data$code), nzchar(.data$code))
  if (anyDuplicated(out$code)) {
    stop("cultivar register codes must be unique", call. = FALSE)
  }
  if (!is.null(aliases) && file.exists(aliases)) {
    al <- utils::read.csv(aliases, stringsAsFactors = FALSE, check.names = FALSE)
    hit <- match(out$cultivar_raw, al$cultivar_raw)
    out$cultivar <- ifelse(is.na(hit), out$cultivar, al$cultivar[hit])
  }
  out[, c("code", "cultivar", "cultivar_raw", "seed_source")]
}

#' Join the cultivar register to the merged imaging table
#'
#' Rows with no cultivar code are dropped and counted; a code absent from the
#' register is a hard error because no downstream join can name it.
#'
#' @param merged Path to `*_merged_table.rds`.
#' @param map Output of [sf_digital_read_cultivar_map()].
#' @return Tibble with `code`, `cultivar`, `cultivar_raw`, `seed_source`.
sf_digital_ingest <- function(merged, map) {
  if (!file.exists(merged)) {
    stop("missing digital merged table: ", merged, call. = FALSE)
  }
  wide <- readRDS(merged)
  if (!"cultivar" %in% names(wide)) {
    stop("digital table has no `cultivar` code column", call. = FALSE)
  }
  wide <- dplyr::mutate(wide, code = as.character(.data$cultivar))
  wide <- dplyr::select(wide, -dplyr::all_of("cultivar"))
  unlabelled <- sum(is.na(wide$code))
  unlabelled_units <- dplyr::n_distinct(wide$unit[is.na(wide$code)])
  if (unlabelled > 0L) {
    message("dropping ", unlabelled, " digital rows with no cultivar code")
    wide <- dplyr::filter(wide, !is.na(.data$code))
  }
  out <- dplyr::left_join(
    wide,
    dplyr::select(map, dplyr::all_of(c("code", "cultivar", "cultivar_raw", "seed_source"))),
    by = "code"
  )
  unmatched <- sum(is.na(out$cultivar_raw))
  if (unmatched > 0L) {
    stop(unmatched, " digital rows carry a code absent from the register", call. = FALSE)
  }
  attr(out, "digital_ingest") <- tibble::tibble(
    n_rows_dropped = as.integer(unlabelled),
    n_units_dropped = as.integer(unlabelled_units)
  )
  out
}

#' Decimal year of a date
#' @param date Date or POSIXct vector.
#' @return Numeric decimal year.
sf_digital_decimal_year <- function(date) {
  date <- as.Date(date)
  as.integer(format(date, "%Y")) + (as.integer(format(date, "%j")) - 1) / 365.25
}

#' Apply the config value rules to a long trait table
#' @param traits Long trait table with `trait` and `value`.
#' @param config Named list from [sf_digital_read_config()].
#' @return `traits` with transformed values and `log`/`detail` attributes.
sf_digital_value_rules <- function(traits, config) {
  traits <- dplyr::mutate(traits, .row_id = dplyr::row_number())
  applied <- c(
    logit = isTRUE(config$use_logit),
    iqr = isTRUE(config$use_iqr),
    remove = identical(config$outlier_method, "remove")
  )
  out <- dplyr::group_modify(
    dplyr::group_by(traits, .data$trait),
    function(rows, key) {
      x <- rows$value
      m <- stats::median(x, na.rm = TRUE)
      spread <- stats::IQR(x, na.rm = TRUE)
      usable <- is.finite(spread) && spread > 0
      fired <- c(logit = FALSE, iqr = FALSE, remove = FALSE)
      if (applied[["logit"]]) {
        lo <- min(x, na.rm = TRUE)
        hi <- max(x, na.rm = TRUE)
        if (lo >= 0 && hi <= 1 && hi > lo) {
          p <- pmin(pmax(x, 0.01), 0.99)
          x <- log(p / (1 - p))
          m <- stats::median(x, na.rm = TRUE)
          spread <- stats::IQR(x, na.rm = TRUE)
          usable <- is.finite(spread) && spread > 0
          fired[["logit"]] <- TRUE
        }
      }
      if (applied[["iqr"]]) {
        x <- if (usable) (x - m) / spread else x - m
        fired[["iqr"]] <- TRUE
      }
      if (applied[["remove"]] && usable) {
        x[abs(x - m) > 3 * spread] <- NA_real_
        fired[["remove"]] <- TRUE
      }
      rows$value <- x
      rows$.logit <- fired[["logit"]]
      rows$.iqr <- fired[["iqr"]]
      rows$.remove <- fired[["remove"]]
      rows
    }
  )
  out <- dplyr::arrange(dplyr::ungroup(out), .data$.row_id)
  first <- !duplicated(out$trait)
  log_rows <- tibble::tibble(
    rule = names(applied),
    applied = unname(applied),
    n_parameters = c(
      sum(out$.logit & first), sum(out$.iqr & first), sum(out$.remove & first)
    ),
    n_changed = c(sum(out$.logit), sum(out$.iqr), sum(out$.remove & is.na(out$value)))
  )
  detail <- out |>
    dplyr::group_by(.data$trait) |>
    dplyr::summarise(
      logit = any(.data$.logit),
      iqr = any(.data$.iqr),
      remove = any(.data$.remove),
      n_removed = sum(.data$.remove & is.na(.data$value)),
      .groups = "drop"
    )
  out$.row_id <- NULL
  out$.logit <- NULL
  out$.iqr <- NULL
  out$.remove <- NULL
  attr(out, "log") <- log_rows
  attr(out, "detail") <- detail
  out
}

#' Tidy the merged table into one row per plant x date x parameter
#'
#' Ported unchanged from GWASILIY `digital_trait_table()`: collapse database
#' clusters with the project's `tech_agg`, drop the pilot date, parse
#' `table:row:col`, then apply the value rules.
#'
#' @param measurements Output of [sf_digital_ingest()].
#' @param config Named list from [sf_digital_read_config()].
#' @return Long tibble with `cultivar`, `unit`, `table`, `row`, `col`, `date`,
#'   `tp`, `trait`, `value` and `n_clusters`, plus the design/year/rule attributes.
sf_digital_trait_table <- function(measurements, config) {
  id_cols <- c(
    "unit", "code", "cultivar", "cultivar_raw", "seed_source", "table_no",
    "repeat", "dbscan_cluster", "timestamp", "timestamp_group"
  )
  params <- names(measurements)[
    vapply(measurements, is.numeric, logical(1)) & !names(measurements) %in% id_cols
  ]
  if (length(params) == 0L) {
    stop("digital table carries no numeric parameter columns", call. = FALSE)
  }
  agg <- if (is.null(config$tech_agg)) "median" else as.character(config$tech_agg)
  agg <- match.arg(agg, c("median", "mean"))
  agg_fun <- switch(
    agg,
    median = function(x) stats::median(x, na.rm = TRUE),
    mean = function(x) mean(x, na.rm = TRUE)
  )

  design <- measurements |>
    dplyr::mutate(run_date = as.Date(.data$timestamp_group)) |>
    dplyr::group_by(.data$run_date) |>
    dplyr::summarise(
      n_units = dplyr::n_distinct(.data$unit),
      n_rows = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(is_pilot = .data$n_units < 0.5 * max(.data$n_units))
  pilot <- design$run_date[design$is_pilot]
  if (length(pilot) > 0L) {
    message(
      "dropping pilot measurement date(s): ",
      paste(format(pilot), collapse = ", "),
      " (fewer than half the units of a full run)"
    )
  }

  units <- tibble::tibble(
    unit = as.character(measurements$unit),
    table = as.integer(sub(":.*$", "", measurements$unit)),
    row = as.integer(sub("^[^:]*:([^:]*):.*$", "\\1", measurements$unit)),
    col = as.integer(sub("^.*:", "", measurements$unit)),
    table_no = as.integer(measurements$table_no),
    date = as.Date(measurements$timestamp_group)
  )
  if (anyNA(units$table) || anyNA(units$row) || anyNA(units$col)) {
    stop("could not parse `unit` into table:row:col", call. = FALSE)
  }
  if (any(units$table != units$table_no)) {
    stop("`unit` table prefix disagrees with `table_no`", call. = FALSE)
  }

  long <- dplyr::bind_cols(
    dplyr::select(measurements, dplyr::all_of(c("cultivar", "cultivar_raw", "seed_source"))),
    units,
    dplyr::select(measurements, dplyr::all_of(params))
  )
  if (length(pilot) > 0L) {
    long <- dplyr::filter(long, !.data$date %in% pilot)
  }
  day0 <- min(long$date)
  long <- dplyr::mutate(long, tp = as.numeric(.data$date - day0))
  long <- tidyr::pivot_longer(
    long, cols = dplyr::all_of(params), names_to = "trait", values_to = "value"
  )

  out <- long |>
    dplyr::mutate(.finite = is.finite(.data$value)) |>
    dplyr::group_by(
      .data$cultivar, .data$cultivar_raw, .data$seed_source, .data$unit,
      .data$table, .data$row, .data$col, .data$date, .data$tp, .data$trait
    ) |>
    dplyr::summarise(
      n_clusters = sum(.data$.finite),
      value = agg_fun(.data$value),
      .groups = "drop"
    )
  out <- dplyr::mutate(
    out,
    value = ifelse(is.finite(.data$value), .data$value, NA_real_),
    n_clusters = as.integer(.data$n_clusters)
  )
  out <- sf_digital_value_rules(out, config)
  attr(out, "digital_design") <- design
  attr(out, "year") <- sf_digital_decimal_year(day0)
  attr(out, "digital_value_rules") <- attr(out, "log")
  attr(out, "digital_value_rules_detail") <- attr(out, "detail")
  attr(out, "digital_ingest") <- attr(measurements, "digital_ingest")
  attr(out, "log") <- NULL
  attr(out, "detail") <- NULL
  out
}

#' Reaction-norm coefficient schema
#' @return Zero-row coefficient tibble.
sf_digital_curves_empty <- function() {
  tibble::tibble(
    trait = character(), cultivar = character(), coefficient = character(),
    value = numeric(), se = numeric(), estimator = character(),
    n_obs = integer(), n_units = integer()
  )
}

#' Decide whether a mixed-model reaction norm keeps the cultivar slope
#' @param fit An `lme4::lmer()` fit with `(1 + tp | cultivar)`.
#' @return Length-one logical.
sf_digital_curve_supported <- function(fit) {
  vc <- as.data.frame(lme4::VarCorr(fit))
  slope <- vc$sdcor[vc$grp == "cultivar" & vc$var1 == "tp" & is.na(vc$var2)]
  scale <- max(vc$sdcor[is.na(vc$var2)], na.rm = TRUE)
  length(slope) > 0L && slope[[1L]] > 1e-4 * scale
}

#' Model data for one parameter
#' @param traits Long trait table.
#' @param parameter Parameter name.
#' @return Tibble or `NULL`.
sf_digital_curve_data <- function(traits, parameter) {
  d <- dplyr::filter(traits, .data$trait == parameter, is.finite(.data$value))
  if (nrow(d) == 0L) {
    return(NULL)
  }
  dplyr::mutate(
    d,
    cultivar = factor(.data$cultivar),
    unit = factor(.data$unit),
    table = factor(.data$table)
  )
}

#' Mixed-model reaction norm for one parameter
#' @param traits Long trait table.
#' @param parameter Parameter name.
#' @return Coefficient tibble or `NULL`.
sf_digital_curve_lmer_one <- function(traits, parameter) {
  d <- sf_digital_curve_data(traits, parameter)
  if (is.null(d)) {
    return(NULL)
  }
  forms <- list(
    lmer_table = value ~ tp + (1 + tp | cultivar) + (1 | unit) + (1 | table),
    lmer = value ~ tp + (1 + tp | cultivar) + (1 | unit)
  )
  for (label in names(forms)) {
    fit <- try(
      suppressMessages(suppressWarnings(lme4::lmer(
        forms[[label]], data = d, weights = n_clusters
      ))),
      silent = TRUE
    )
    if (!inherits(fit, "try-error") && sf_digital_curve_supported(fit)) {
      block <- lme4::ranef(fit, condVar = TRUE)$cultivar
      post <- attr(block, "postVar")
      if (is.null(post)) {
        stop("lmer fit carries no conditional variance", call. = FALSE)
      }
      n <- nrow(block)
      stats <- d |>
        dplyr::group_by(.data$cultivar) |>
        dplyr::summarise(
          n_obs = dplyr::n(),
          n_units = dplyr::n_distinct(.data$unit),
          .groups = "drop"
        )
      out <- tibble::tibble(
        trait = parameter,
        cultivar = rep(as.character(rownames(block)), 2L),
        coefficient = rep(c("intercept", "slope"), each = n),
        value = c(block[[1L]], block[[2L]]),
        se = sqrt(c(post[1L, 1L, seq_len(n)], post[2L, 2L, seq_len(n)])),
        estimator = label
      )
      return(dplyr::left_join(out, stats, by = "cultivar"))
    }
  }
  NULL
}

#' Fixed-effect weighted reaction norm for one parameter
#' @param d Model data with `cultivar`, `tp`, `value`, `n_clusters`.
#' @param parameter Parameter name.
#' @return Coefficient tibble.
sf_digital_curve_lm <- function(d, parameter) {
  columns <- c(
    "trait", "cultivar", "coefficient", "value", "se", "estimator",
    "n_obs", "n_units"
  )
  supported <- d |>
    dplyr::group_by(.data$cultivar) |>
    dplyr::filter(dplyr::n_distinct(.data$tp) >= 3L) |>
    dplyr::ungroup()
  if (nrow(supported) == 0L) {
    return(sf_digital_curves_empty())
  }
  out <- supported |>
    dplyr::group_by(.data$cultivar) |>
    dplyr::group_modify(function(dd, key) {
      fit <- stats::lm(value ~ tp, data = dd, weights = dd$n_clusters)
      co <- summary(fit)$coefficients
      tibble::tibble(
        coefficient = c("intercept", "slope"),
        value = as.numeric(co[, "Estimate"]),
        se = as.numeric(co[, "Std. Error"]),
        n_obs = nrow(dd),
        n_units = dplyr::n_distinct(dd$unit)
      )
    }) |>
    dplyr::ungroup() |>
    dplyr::mutate(trait = parameter, estimator = "lm", .before = 1L)
  out[, columns]
}

#' Helmert ILR contrast matrix (same basis as `compositions::ilrBase`)
#' @param parts Number of parts (measurement dates).
#' @return `parts x (parts - 1)` matrix.
sf_digital_ilr_basis <- function(parts) {
  basis <- matrix(0, nrow = parts, ncol = parts - 1L)
  for (j in seq_len(parts - 1L)) {
    basis[seq_len(j), j] <- -1 / sqrt(j * (j + 1))
    basis[j + 1L, j] <- j / sqrt(j * (j + 1))
  }
  basis
}

#' Isometric log-ratio shape of one growth curve
#'
#' Ported from GWASILIY `digital_growth_ilr()`. The ILR basis is computed here
#' rather than importing `compositions`; for three dates it is the same Helmert
#' basis the package uses.
#'
#' @param traits Long trait table.
#' @param min_dates Minimum distinct dates per plant; defaults to three.
#' @return Long coefficient tibble with `ilr1`... coordinates.
sf_digital_growth_ilr <- function(traits, min_dates = 3L) {
  columns <- c(
    "trait", "cultivar", "coefficient", "value", "se", "estimator",
    "n_obs", "n_units"
  )
  empty <- sf_digital_curves_empty()[, columns]
  d <- dplyr::filter(traits, is.finite(.data$value), .data$value > 0)
  if (nrow(d) == 0L) {
    attr(empty, "year") <- attr(traits, "year")
    return(empty)
  }
  wide <- d |>
    dplyr::select(dplyr::all_of(c("unit", "cultivar", "trait", "tp", "value"))) |>
    tidyr::pivot_wider(names_from = "tp", values_from = "value")
  tp_cols <- setdiff(names(wide), c("unit", "cultivar", "trait"))
  tp_cols <- tp_cols[order(as.numeric(tp_cols))]
  if (length(tp_cols) < min_dates) {
    attr(empty, "year") <- attr(traits, "year")
    return(empty)
  }
  mat <- as.matrix(wide[, tp_cols, drop = FALSE])
  usable <- stats::complete.cases(mat) & rowSums(mat > 0) == length(tp_cols)
  if (!any(usable)) {
    attr(empty, "year") <- attr(traits, "year")
    return(empty)
  }
  logs <- log(mat[usable, , drop = FALSE])
  clr <- logs - rowMeans(logs)
  coords <- clr %*% sf_digital_ilr_basis(length(tp_cols))
  n_coords <- ncol(coords)
  n_keep <- sum(usable)
  long <- tibble::tibble(
    cultivar = rep(wide$cultivar[usable], times = n_coords),
    unit = rep(wide$unit[usable], times = n_coords),
    trait = rep(wide$trait[usable], times = n_coords),
    coefficient = rep(paste0("ilr", seq_len(n_coords)), each = n_keep),
    value = as.numeric(coords),
    n_obs = rep(length(tp_cols), times = n_keep * n_coords)
  )
  out <- long |>
    dplyr::group_by(.data$trait, .data$cultivar, .data$coefficient) |>
    dplyr::summarise(
      value = mean(.data$value),
      se = stats::sd(.data$value) / sqrt(dplyr::n()),
      n_obs = sum(.data$n_obs),
      n_units = dplyr::n_distinct(.data$unit),
      .groups = "drop"
    ) |>
    dplyr::mutate(estimator = "ilr") |>
    dplyr::select(dplyr::all_of(columns))
  attr(out, "year") <- attr(traits, "year")
  out
}

#' Fit the cultivar reaction norms for every parameter
#' @param traits Output of [sf_digital_trait_table()].
#' @return Long coefficient tibble with `year`.
sf_digital_curves <- function(traits) {
  needed <- c("cultivar", "unit", "table", "tp", "trait", "value", "n_clusters")
  missing <- setdiff(needed, names(traits))
  if (length(missing) > 0L) {
    stop("digital trait table misses: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  parameters <- sort(unique(traits$trait))
  lmer <- dplyr::bind_rows(lapply(parameters, function(par) {
    sf_digital_curve_lmer_one(traits, par)
  }))
  if (nrow(lmer) == 0L) {
    lmer <- sf_digital_curves_empty()
  }
  fallback <- setdiff(parameters, unique(lmer$trait))
  lm <- dplyr::bind_rows(lapply(fallback, function(par) {
    d <- sf_digital_curve_data(traits, par)
    if (is.null(d)) NULL else sf_digital_curve_lm(d, par)
  }))
  ilr <- sf_digital_growth_ilr(traits)
  curves <- dplyr::bind_rows(lmer, lm, ilr)
  attr(curves, "year") <- attr(traits, "year")
  curves
}

#' QC summary of a prepared digital run
#' @param traits Output of [sf_digital_trait_table()].
#' @param curves Output of [sf_digital_curves()].
#' @return Tibble with `section`, `metric`, `value`, `detail`.
sf_digital_qc <- function(traits, curves) {
  design <- attr(traits, "digital_design")
  ingest <- attr(traits, "digital_ingest")
  rules <- attr(traits, "digital_value_rules")
  fit_count <- function(keep) {
    nrow(dplyr::distinct(curves[keep, c("cultivar", "trait")]))
  }
  n_lmer <- fit_count(!curves$estimator %in% c("lm", "ilr"))
  n_lm <- fit_count(curves$estimator == "lm")
  n_ilr <- fit_count(curves$estimator == "ilr")
  tibble::tibble(
    section = c(
      "scope", "scope", "scope", "scope", "scope", "scope",
      "ingest", "ingest", "ingest", "ingest",
      "values", "curves", "curves", "curves", "curves", "curves", "quality"
    ),
    metric = c(
      "n_rows", "n_cultivars", "n_units", "n_tables", "n_dates", "n_parameters",
      "n_rows_dropped_unlabelled", "n_units_dropped_unlabelled",
      "n_pilot_dates", "n_pilot_units", "n_rules_applied",
      "n_fits", "n_lmer_fits", "n_lm_fits", "n_ilr_fits", "n_coefficient_rows",
      "n_missing_values"
    ),
    value = c(
      nrow(traits), dplyr::n_distinct(traits$cultivar),
      dplyr::n_distinct(traits$unit), dplyr::n_distinct(traits$table),
      dplyr::n_distinct(traits$date), dplyr::n_distinct(traits$trait),
      if (is.null(ingest)) 0 else ingest$n_rows_dropped,
      if (is.null(ingest)) 0 else ingest$n_units_dropped,
      if (is.null(design)) 0 else sum(design$is_pilot),
      if (is.null(design)) 0 else sum(design$n_units[design$is_pilot]),
      if (is.null(rules)) 0 else sum(rules$applied),
      n_lmer + n_lm + n_ilr, n_lmer, n_lm, n_ilr, nrow(curves),
      sum(!is.finite(traits$value))
    ),
    detail = c(
      "long trait rows after aggregation", "", "", "", "", "",
      "rows with no cultivar code", "plants with no cultivar code",
      "dates below half of a full run", "units on the dropped pilot date",
      "config switches that ran", "", "cultivar x parameter mixed-model fits",
      "cultivar x parameter lm fallbacks",
      "cultivar x parameter ILR fits, two coordinates each",
      "long coefficient rows behind the fit counts", "NA trait values"
    )
  )
}

#' Map every imaging parameter to its measurement unit
#' @param planteye_csv Raw PlantEye CSV (header is enough).
#' @return Tibble with `trait`, `unit`.
sf_digital_trait_units <- function(planteye_csv) {
  if (!file.exists(planteye_csv)) {
    return(tibble::tibble(trait = character(), unit = character()))
  }
  header <- names(utils::read.csv(planteye_csv, nrows = 1L, check.names = FALSE))
  trait <- janitor::make_clean_names(header)
  unit <- ifelse(
    grepl("mm²|mm2", header), "mm^2",
    ifelse(
      grepl("mm³|mm3", header), "mm^3",
      ifelse(
        grepl("%", header), "percent",
        ifelse(
          grepl("°", header), "degree",
          ifelse(
            grepl("aspect ratio", header, ignore.case = TRUE), "ratio",
            ifelse(grepl("\\bmm\\b", header), "mm", "unitless")
          )
        )
      )
    )
  )
  tibble::tibble(trait = trait, unit = unit)
}

#' Write the S1 GWAS export tables and manifest
#'
#' @param traits Output of [sf_digital_trait_table()].
#' @param curves Output of [sf_digital_curves()].
#' @param units Output of [sf_digital_trait_units()].
#' @param out_dir Export directory.
#' @param run_id Stable identifier for this run.
#' @param version Export schema version.
#' @param source_project Human-readable source label.
#' @return Manifest list, invisibly.
sf_export_digital_tables <- function(traits, curves, units, out_dir, run_id, version,
                                  source_project = "project_2025-07-14_b51-91_soy") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  qc <- sf_digital_qc(traits, curves)
  units <- tibble::as_tibble(units)
  obs <- traits |>
    dplyr::transmute(
      run_id = run_id,
      schema_version = version,
      cultivar = .data$cultivar,
      plant_unit = .data$unit,
      table = .data$table,
      row = .data$row,
      col = .data$col,
      time = as.character(.data$date),
      time_days = .data$tp,
      trait = .data$trait,
      value = .data$value,
      n_clusters = .data$n_clusters
    ) |>
    dplyr::left_join(
      dplyr::rename(units, trait_unit = "unit"), by = "trait"
    ) |>
    dplyr::arrange(.data$cultivar, .data$plant_unit, .data$time, .data$trait)

  curves_out <- curves |>
    dplyr::transmute(
      run_id = run_id,
      schema_version = version,
      cultivar = .data$cultivar,
      trait = .data$trait,
      coefficient = .data$coefficient,
      value = .data$value,
      se = .data$se,
      estimator = .data$estimator,
      n_obs = .data$n_obs,
      n_units = .data$n_units
    ) |>
    dplyr::arrange(.data$trait, .data$cultivar, .data$coefficient)

  units_out <- units |>
    dplyr::mutate(run_id = run_id, schema_version = version) |>
    dplyr::arrange(.data$trait) |>
    dplyr::select(
      run_id, schema_version, trait, unit
    )

  write_gz <- function(x, path) {
    con <- gzfile(path, "w")
    on.exit(close(con), add = TRUE)
    utils::write.table(
      x, con, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA"
    )
  }
  files <- c(
    observations = "digital-observations.tsv.gz",
    curves = "digital-curves.tsv.gz",
    units = "digital-units.tsv",
    qc = "digital-qc.tsv"
  )
  write_gz(obs, file.path(out_dir, files[["observations"]]))
  write_gz(curves_out, file.path(out_dir, files[["curves"]]))
  utils::write.table(
    units_out, file.path(out_dir, files[["units"]]),
    sep = "\t", row.names = FALSE, quote = FALSE, na = "NA"
  )
  utils::write.table(
    qc, file.path(out_dir, files[["qc"]]),
    sep = "\t", row.names = FALSE, quote = FALSE, na = "NA"
  )

  sha <- function(name) {
    digest::digest(file = file.path(out_dir, name), algo = "sha256")
  }
  manifest <- list(
    run_id = run_id,
    schema_version = version,
    contract = "S1 digital phenotype export",
    created_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    producer = "StatFaRmer::sf_export_digital",
    source_project = source_project,
    year = attr(traits, "year"),
    counts = list(
      observations = nrow(obs),
      curves = nrow(curves_out),
      cultivars = dplyr::n_distinct(traits$cultivar),
      plant_units = dplyr::n_distinct(traits$unit),
      traits = dplyr::n_distinct(traits$trait),
      dates = dplyr::n_distinct(traits$date)
    ),
    units = stats::setNames(as.list(units_out$unit), units_out$trait),
    design = lapply(seq_len(nrow(attr(traits, "digital_design"))), function(i) {
      row <- attr(traits, "digital_design")[i, ]
      list(
        run_date = as.character(row$run_date),
        n_units = row$n_units,
        n_rows = row$n_rows,
        is_pilot = row$is_pilot
      )
    }),
    ingest = list(
      n_rows_dropped = attr(traits, "digital_ingest")$n_rows_dropped,
      n_units_dropped = attr(traits, "digital_ingest")$n_units_dropped
    ),
    value_rules = lapply(seq_len(nrow(attr(traits, "digital_value_rules"))), function(i) {
      row <- attr(traits, "digital_value_rules")[i, ]
      list(
        rule = row$rule,
        applied = row$applied,
        n_parameters = row$n_parameters,
        n_changed = row$n_changed
      )
    }),
    files = lapply(names(files), function(key) {
      list(
        key = key,
        path = files[[key]],
        rows = switch(
          key,
          observations = nrow(obs),
          curves = nrow(curves_out),
          units = nrow(units_out),
          qc = nrow(qc)
        ),
        sha256 = sha(files[[key]]),
        bytes = unname(file.info(file.path(out_dir, files[[key]]))$size)
      )
    }),
    qc = as.list(stats::setNames(qc$value, qc$metric))
  )
  jsonlite::write_json(
    manifest, file.path(out_dir, "manifest.json"),
    auto_unbox = TRUE, pretty = TRUE, digits = NA
  )
  invisible(manifest)
}

#' Export a digital-phenotype project for GWAS
#'
#' @param project_dir Directory with the merged table, config, register and
#'   PlantEye CSV.
#' @param out_dir Export directory.
#' @param run_id Stable run id; a timestamp id is generated when `NULL`.
#' @param version Export schema version.
#' @param aliases Optional cultivar alias CSV.
#' @return Manifest list, invisibly.
sf_export_digital <- function(project_dir, out_dir, run_id = NULL, version = "1.0.0",
                           aliases = file.path("config", "digital-cultivar-aliases.csv")) {
  find_one <- function(pattern) {
    hit <- list.files(project_dir, pattern = pattern, full.names = TRUE)
    if (length(hit) == 0L) {
      stop("no file matching ", pattern, " in ", project_dir, call. = FALSE)
    }
    hit[[1L]]
  }
  merged <- find_one("_merged_table\\.rds$")
  config_path <- find_one("^config\\.json$")
  xlsx <- find_one("Данные_о_сортах.*\\.xlsx$")
  planteye <- find_one("PlantEye\\.csv$")
  config <- sf_digital_read_config(config_path)
  map <- sf_digital_read_cultivar_map(xlsx, aliases)
  measurements <- sf_digital_ingest(merged, map)
  traits <- sf_digital_trait_table(measurements, config)
  curves <- sf_digital_curves(traits)
  units <- sf_digital_trait_units(planteye)
  if (is.null(run_id)) {
    run_id <- paste0(
      "sf-digital-", format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")
    )
  }
  sf_export_digital_tables(
    traits, curves, units, out_dir, run_id, version,
    source_project = basename(project_dir)
  )
}

#' Read a StatFaRmer digital export
#' @param export_dir Directory written by [sf_export_digital()].
#' @return List with `observations`, `curves`, `units` and `manifest`.
sf_read_gwas_export <- function(export_dir) {
  manifest_path <- file.path(export_dir, "manifest.json")
  if (!file.exists(manifest_path)) {
    stop("missing export manifest: ", manifest_path, call. = FALSE)
  }
  manifest <- jsonlite::read_json(manifest_path, simplifyVector = TRUE)
  if (!grepl("^1\\.", manifest$schema_version)) {
    stop("unsupported export schema: ", manifest$schema_version, call. = FALSE)
  }
  read_tsv <- function(name) {
    utils::read.delim(
      file.path(export_dir, name), sep = "\t", check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }
  obs <- read_tsv("digital-observations.tsv.gz")
  curves <- read_tsv("digital-curves.tsv.gz")
  units <- read_tsv("digital-units.tsv")
  if (nrow(obs) != manifest$counts$observations ||
      nrow(curves) != manifest$counts$curves) {
    stop("export row counts disagree with manifest", call. = FALSE)
  }
  design <- tibble::as_tibble(manifest$design)
  design$run_date <- as.Date(design$run_date)
  design$n_units <- as.integer(design$n_units)
  design$n_rows <- as.integer(design$n_rows)
  design$is_pilot <- as.logical(design$is_pilot)
  obs <- tibble::tibble(
    trait = obs$trait,
    cultivar = obs$cultivar,
    unit = obs$plant_unit,
    table = as.integer(obs$table),
    row = as.integer(obs$row),
    col = as.integer(obs$col),
    date = as.Date(obs$time),
    tp = as.numeric(obs$time_days),
    n_clusters = as.integer(obs$n_clusters),
    value = as.numeric(obs$value)
  )
  attr(obs, "digital_design") <- design
  attr(obs, "digital_ingest") <- tibble::tibble(
    n_rows_dropped = as.integer(manifest$ingest$n_rows_dropped),
    n_units_dropped = as.integer(manifest$ingest$n_units_dropped)
  )
  attr(obs, "digital_value_rules") <- tibble::as_tibble(manifest$value_rules) |>
    dplyr::mutate(
      applied = as.logical(.data$applied),
      n_parameters = as.integer(.data$n_parameters),
      n_changed = as.integer(.data$n_changed)
    )
  attr(obs, "year") <- manifest$year
  attr(curves, "year") <- manifest$year
  list(observations = obs, curves = curves, units = units, manifest = manifest)
}

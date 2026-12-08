# S3: QC report covers missingness, outliers and method drift.

sf_source_r("sf_qc_report.R")

test_that("QC report renders on project_NO3 and names the filters", {
  out <- file.path(tempdir(), "qc-project_NO3.html")
  path <- sf_qc_report(file.path(sf_repo_root(), "data", "project_NO3"),
                       out_file = out)

  expect_true(file.exists(path))
  html <- paste(readLines(path, warn = FALSE), collapse = "\n")
  expect_match(html, "Missingness", ignore.case = TRUE)
  expect_match(html, "Outliers", ignore.case = TRUE)
  expect_match(html, "Method drift", ignore.case = TRUE)
  expect_match(html, "outlier_method", ignore.case = TRUE)
  expect_match(html, "use_iqr", ignore.case = TRUE)
  expect_match(html, "project_NO3", ignore.case = TRUE)
})

test_that("QC report renders on project_soy_2024-05", {
  out <- file.path(tempdir(), "qc-project_soy_2024-05.html")
  path <- sf_qc_report(file.path(sf_repo_root(), "data", "project_soy_2024-05"),
                       out_file = out)

  expect_true(file.exists(path))
  html <- paste(readLines(path, warn = FALSE), collapse = "\n")
  expect_match(html, "Missingness", ignore.case = TRUE)
  expect_match(html, "Outliers", ignore.case = TRUE)
  expect_match(html, "Method drift", ignore.case = TRUE)
  expect_match(html, "project_soy_2024-05", ignore.case = TRUE)
})

test_that("QC tables flag a planted outlier and a planted method drift", {
  df <- data.frame(
    unit = rep(paste0("U", 1:6), 2L),
    timestamp_group = rep(as.POSIXct(c("2024-05-01", "2024-05-02"), tz = "UTC"),
                          each = 6L),
    height = c(10, 11, 9, 10, 10, 11, 10, 10, 9, 100, 10, 11),
    width = c(5, 5.2, 4.8, 5.1, 5, 5.2, rep(NA_real_, 6L))
  )
  qc <- sf_qc_report_tables(df, filters = list(project = "mini"))

  expect_true(any(qc$outliers$n_outliers > 0L))
  expect_true(any(qc$drift$drift))
  expect_true(all(c("trait", "n", "n_missing", "percent_missing") %in%
                    names(qc$missingness)))
  expect_true(all(c("trait", "date", "missing_share", "outlier_share",
                    "drift") %in% names(qc$drift)))
})

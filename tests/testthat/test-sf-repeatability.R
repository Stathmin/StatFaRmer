# S2: per trait x date repeatability with ICC(2,1) and a finite CI.

sf_source_r("sf_repeatability.R")

.sf_repeat_project <- function(dir) {
  proj <- file.path(dir, "project_rep")
  dir.create(proj, recursive = TRUE, showWarnings = FALSE)
  units <- paste0("U", 1:6)
  dates <- as.POSIXct(c("2024-05-01", "2024-05-02"), tz = "UTC")
  set.seed(42)
  day1 <- data.frame(
    unit = rep(units, each = 3L),
    timestamp_group = dates[1L],
    height = rep(c(10, 20, 30, 40, 50, 60), each = 3L) + stats::rnorm(18, 0, 0.5),
    width = rep(c(5, 8, 11, 14, 17, 20), each = 3L) + stats::rnorm(18, 0, 0.4)
  )
  day2 <- day1
  day2$timestamp_group <- dates[2L]
  day2$height <- day2$height + stats::rnorm(18, 0, 1)
  raw <- rbind(day1, day2)
  raw$timestamp <- raw$timestamp_group + seq_len(nrow(raw))
  processed <- raw[!duplicated(paste(raw$unit, raw$timestamp_group)), ]
  saveRDS(processed, file.path(proj, "project_rep_merged_table.rds"))
  saveRDS(raw, file.path(proj, "project_rep_raw_merged_table.rds"))
  jsonlite::write_json(
    list(outlier_detection = list(
      outlier_detection_variables = c("height", "width")
    )),
    file.path(proj, "config.json"),
    auto_unbox = TRUE
  )
  proj
}

test_that("repeatability returns exactly the contract columns and a valid CI", {
  root <- tempfile("sf-rep-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  proj <- .sf_repeat_project(root)
  out <- file.path(root, "repeatability.tsv")

  tab <- sf_repeatability(proj, out = out)

  expect_equal(names(tab), c("trait", "date", "ICC", "lower", "upper", "n"))
  expect_true(file.exists(out))
  expect_equal(nrow(tab), 4L)
  expect_false(anyDuplicated(paste(tab$trait, tab$date)) > 0L)
  expect_equal(sort(unique(tab$trait)), c("height", "width"))
  expect_true(all(is.finite(tab$ICC)))
  expect_true(all(is.finite(tab$lower)))
  expect_true(all(is.finite(tab$upper)))
  expect_true(all(tab$lower <= tab$ICC + 1e-8))
  expect_true(all(tab$ICC <= tab$upper + 1e-8))
  expect_true(all(tab$n == 6L))

  written <- utils::read.delim(out, check.names = FALSE)
  expect_equal(names(written), c("trait", "date", "ICC", "lower", "upper", "n"))
})

test_that("repeatability runs on data/project_NO3", {
  tab <- sf_repeatability(file.path(sf_repo_root(), "data", "project_NO3"))

  expect_equal(names(tab), c("trait", "date", "ICC", "lower", "upper", "n"))
  expect_equal(nrow(tab), 616L)
  expect_false(anyDuplicated(paste(tab$trait, tab$date)) > 0L)
  estimable <- !is.na(tab$ICC)
  expect_equal(sum(!estimable), 56L)
  expect_true(all(is.finite(tab$ICC[estimable])))
  expect_true(all(is.finite(tab$lower[estimable])))
  expect_true(all(is.finite(tab$upper[estimable])))
  expect_true(all(tab$lower[estimable] <= tab$ICC[estimable] + 1e-6))
  expect_true(all(tab$ICC[estimable] <= tab$upper[estimable] + 1e-6))
  expect_true(all(is.na(tab$lower[!estimable])))
  expect_true(all(is.na(tab$upper[!estimable])))
  expect_true(all(tab$n >= 0L))
})

test_that("a zero-variance trait keeps a row with NA bounds", {
  root <- tempfile("sf-rep-na-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  proj <- .sf_repeat_project(root)
  raw_path <- file.path(proj, "project_rep_raw_merged_table.rds")
  raw <- readRDS(raw_path)
  raw$flat <- 1
  saveRDS(raw, raw_path)

  tab <- sf_repeatability(proj, traits = c("height", "flat"))

  flat <- tab[tab$trait == "flat", ]
  expect_equal(nrow(flat), 2L)
  expect_true(all(is.na(flat$ICC)))
  expect_true(all(is.na(flat$lower)))
  expect_true(all(is.na(flat$upper)))
  expect_true(all(flat$n == 6L))
  expect_equal(sum(!is.na(tab$ICC)), 2L)
})

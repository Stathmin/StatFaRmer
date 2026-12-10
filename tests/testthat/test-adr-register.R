# F-ADR-BACKFILL-2: the ADR register guard must run in the repository gate and
# must fail on each kind of documentation rot. Negative fixtures are copies of
# the live register, so they track the current records.

sf_adr_fixture <- function() {
  root <- tempfile("adr-fixture-")
  dir.create(file.path(root, "docs"), recursive = TRUE)
  file.copy(file.path(sf_repo_root(), "docs", "adr"), file.path(root, "docs"),
            recursive = TRUE)
  file.copy(file.path(sf_repo_root(), "ROADMAP.md"), root)
  root
}

sf_run_adr_guard <- function(dir) {
  rscript <- file.path(R.home("bin"), "Rscript")
  script <- file.path(sf_repo_root(), "scripts", "verify_adr_register.R")
  out <- suppressWarnings(system2(rscript, c(script, dir), stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(status = if (is.null(status)) 0L else as.integer(status), output = out)
}

test_that("the ADR register passes the guard", {
  res <- sf_run_adr_guard(sf_repo_root())
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  expect_true(any(trimws(res$output) == "OK"))
})

test_that("a renamed ADR record fails the guard", {
  dir <- sf_adr_fixture()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  old <- list.files(file.path(dir, "docs", "adr"), pattern = "^ADR-0001-.*\\.md$",
                    full.names = TRUE)
  expect_length(old, 1L)
  expect_true(file.rename(old, sub("\\.md$", "-renamed.md", old)))

  res <- sf_run_adr_guard(dir)
  expect_equal(res$status, 1L, info = paste(res$output, collapse = "\n"))
  expect_true(any(grepl("dead README link|record not linked from README", res$output)))
})

test_that("a removed README link fails the guard", {
  dir <- sf_adr_fixture()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  path <- file.path(dir, "docs", "adr", "README.md")
  lines <- readLines(path, warn = FALSE)
  keep <- !grepl("[ADR-0004]", lines, fixed = TRUE)
  expect_true(any(!keep))
  writeLines(lines[keep], path)

  res <- sf_run_adr_guard(dir)
  expect_equal(res$status, 1L, info = paste(res$output, collapse = "\n"))
  expect_true(any(grepl("record not linked from README", res$output)))
})

test_that("a missing record heading fails the guard", {
  dir <- sf_adr_fixture()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  path <- file.path(dir, "docs", "adr", "ADR-0001-s1-six-column-phenotype-contract.md")
  lines <- readLines(path, warn = FALSE)
  i <- grep("^## Consequences$", lines)
  expect_length(i, 1L)
  lines[i] <- "## Impact"
  writeLines(lines, path)

  res <- sf_run_adr_guard(dir)
  expect_equal(res$status, 1L, info = paste(res$output, collapse = "\n"))
  expect_true(any(grepl("headings are", res$output)))
})

test_that("a renamed ROADMAP heading fails the guard", {
  dir <- sf_adr_fixture()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  path <- file.path(dir, "ROADMAP.md")
  lines <- readLines(path, warn = FALSE)
  i <- grep("^## SF-S1-GWAS-EXPORT ", lines)
  expect_length(i, 1L)
  lines[i] <- sub("SF-S1-GWAS-EXPORT", "SF-S1-GWAS-EXPORTS", lines[i], fixed = TRUE)
  writeLines(lines, path)

  res <- sf_run_adr_guard(dir)
  expect_equal(res$status, 1L, info = paste(res$output, collapse = "\n"))
  expect_true(any(grepl("quote not found in ROADMAP.md", res$output)))
})

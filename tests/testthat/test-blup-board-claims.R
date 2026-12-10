# SF-BLUP-BOARD-CLAIM-GUARD: the board-claim guard must run in the repository
# gate, must pass the live board and must fail every drift it guards. Each
# negative fixture is a copy of the live ROADMAP.md plus one introduced drift.

library(testthat)
# The full gate sources the helper; a direct Rscript run from the repo root
# has to source it here.
if (!exists("sf_repo_root") && file.exists(file.path("tests", "testthat", "helper-statfarmer.R"))) {
  source(file.path("tests", "testthat", "helper-statfarmer.R"))
}

sf_run_blup_board_guard <- function(dir) {
  rscript <- file.path(R.home("bin"), "Rscript")
  script <- file.path(sf_repo_root(), "scripts", "verify_blup_board_claims.R")
  out <- suppressWarnings(system2(rscript, c(script, dir), stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(status = if (is.null(status)) 0L else as.integer(status), output = out)
}

sf_blup_board_drift <- function(lines) {
  dir <- tempfile("blup-board-drift-")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  writeLines(lines, file.path(dir, "ROADMAP.md"))
  sf_run_blup_board_guard(dir)
}

test_that("the live board keeps one closed BLUP model claim", {
  res <- sf_run_blup_board_guard(sf_repo_root())
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  expect_true(any(trimws(res$output) == "blup model sections: 1"))
  expect_true(any(trimws(res$output) == "model decision lines: 0"))
  expect_true(any(trimws(res$output) == "stale 0.909 sections: 0"))
  expect_true(any(trimws(res$output) == "model quotes: 2 of 2"))
})

test_that("a missing model section fails the guard", {
  lines <- readLines(file.path(sf_repo_root(), "ROADMAP.md"), warn = FALSE)
  i <- grep("^## .*SF-BLUP-MODEL-IDENT", lines)[1]
  expect_false(is.na(i))
  lines[i] <- sub("SF-BLUP-MODEL-IDENT", "SF-BLUP-MODEL", lines[i], fixed = TRUE)

  res <- sf_blup_board_drift(lines)
  expect_equal(res$status, 1L, info = paste(res$output, collapse = "\n"))
  expect_true(any(trimws(res$output) == "blup model sections: 0"))
})

test_that("a reopened model decision fails the guard", {
  lines <- readLines(file.path(sf_repo_root(), "ROADMAP.md"), warn = FALSE)
  lines <- c(lines, "", "A model decision is needed before the next fit.")

  res <- sf_blup_board_drift(lines)
  expect_equal(res$status, 1L, info = paste(res$output, collapse = "\n"))
  expect_true(any(trimws(res$output) == "model decision lines: 1"))
})

test_that("an unlabelled pre-fix 0.909 fails the guard", {
  lines <- readLines(file.path(sf_repo_root(), "ROADMAP.md"), warn = FALSE)
  lines <- c(lines, "", "## SF-BLUP-STALE-QUEUE — stale H2 quoted (2026-12-10)", "",
             "The entry-mean H2 is 0.909 on this screen.")

  res <- sf_blup_board_drift(lines)
  expect_equal(res$status, 1L, info = paste(res$output, collapse = "\n"))
  expect_true(any(trimws(res$output) == "stale 0.909 sections: 1"))
})

test_that("a model section without the identified numbers fails the guard", {
  lines <- readLines(file.path(sf_repo_root(), "ROADMAP.md"), warn = FALSE)
  i <- grep("^## .*SF-BLUP-MODEL-IDENT", lines)[1]
  end <- grep("^## ", lines)
  end <- end[end > i][1] - 1L
  body <- seq.int(i, end)
  lines[body] <- gsub("851\\.013", "the cultivar term", lines[body])

  res <- sf_blup_board_drift(lines)
  expect_equal(res$status, 1L, info = paste(res$output, collapse = "\n"))
  expect_true(any(trimws(res$output) == "model quotes: 1 of 2"))
})

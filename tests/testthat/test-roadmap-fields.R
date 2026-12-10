# F-ROADMAP-FIELD-TAXONOMY-DUP-1-GUARD-1: the four-field guard must run in the
# repository gate, and a drifted board must fail it. The negative fixture is
# generated from the live ROADMAP.md so it tracks the current labels.

sf_run_roadmap_guard <- function(dir) {
  rscript <- file.path(R.home("bin"), "Rscript")
  script <- file.path(sf_repo_root(), "scripts", "verify_roadmap_fields.R")
  old <- setwd(dir)
  on.exit(setwd(old), add = TRUE)
  out <- suppressWarnings(system2(rscript, script, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(status = if (is.null(status)) 0L else as.integer(status), output = out)
}

test_that("ROADMAP.md keeps the four-field taxonomy", {
  res <- sf_run_roadmap_guard(sf_repo_root())
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  expect_true(any(trimws(res$output) == "nonuniform: 0"))
})

test_that("a drifted ROADMAP.md field fails the guard", {
  lines <- readLines(file.path(sf_repo_root(), "ROADMAP.md"), warn = FALSE)
  i <- grep("^- \\*\\*Блокер\\.\\*\\*", lines)[1]
  expect_false(is.na(i))
  lines[i] <- sub("Блокер", "Blocker", lines[i], fixed = TRUE)

  dir <- tempfile("roadmap-drift-")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  writeLines(lines, file.path(dir, "ROADMAP.md"))

  res <- sf_run_roadmap_guard(dir)
  expect_equal(res$status, 1L, info = paste(res$output, collapse = "\n"))
  expect_true(any(trimws(res$output) == "nonuniform: 1"))
})

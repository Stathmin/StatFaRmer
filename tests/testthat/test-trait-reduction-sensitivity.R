# F-SF-TRAIT-REDUCTION-SOY325-04: the verdict-sensitivity guard must run in the
# repository gate, must pass the live artefact and must fail every drift it
# guards. Each negative fixture is a copy of the live artefact and generator in
# a temp directory plus one introduced drift.

library(testthat)
# The full gate sources the helper; a direct Rscript run from the repo root
# has to source it here.
if (!exists("sf_repo_root") && file.exists(file.path("tests", "testthat", "helper-statfarmer.R"))) {
  source(file.path("tests", "testthat", "helper-statfarmer.R"))
}

sf_run_sens_guard <- function(dir) {
  rscript <- file.path(R.home("bin"), "Rscript")
  script <- file.path(sf_repo_root(), "scripts", "verify_trait_reduction_sensitivity.R")
  out <- suppressWarnings(system2(rscript, c(script, dir), stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(status = if (is.null(status)) 0L else as.integer(status), output = out)
}

# Copy the artefact and the generator into a temp root, then apply one drift.
sf_sens_guard_copy <- function(drop_section = FALSE, drop_artefact = FALSE,
                               hardcode59 = FALSE) {
  root <- tempfile("trait-sens-guard-")
  dir.create(file.path(root, "docs", "metrics"), recursive = TRUE)
  dir.create(file.path(root, "scripts"))

  art_name <- "sf-trait-reduction-soy325-2026-12-10.md"
  gen_name <- "validate_trait_reduction_soy325.R"
  art <- file.path(root, "docs", "metrics", art_name)
  gen <- file.path(root, "scripts", gen_name)
  file.copy(file.path(sf_repo_root(), "scripts", gen_name), gen)
  if (drop_artefact) return(root)

  file.copy(file.path(sf_repo_root(), "docs", "metrics", art_name), art)

  if (drop_section) {
    lines <- readLines(art, warn = FALSE)
    i <- grep("^### Verdict sensitivity[[:space:]]*$", lines)
    nxt <- grep("^#{2,3} ", lines)
    j <- nxt[nxt > i][1]
    writeLines(lines[-seq.int(i, j - 1L)], art)
  }

  if (hardcode59) {
    g <- readLines(gen, warn = FALSE)
    i <- grep("dense PCA \\(shipped\\)", g)[1]
    g[i] <- paste0("    \"| dense PCA (shipped) | 3 | 0 per PC ",
                   "(max abs loading 0.2950) | 59 | 0.6512 |\",")
    writeLines(g, gen)
  }

  root
}

test_that("the live artefact keeps the 9-row verdict-sensitivity table", {
  res <- sf_run_sens_guard(sf_repo_root())
  expect_equal(res$status, 0L, info = paste(res$output, collapse = "\n"))
  expect_true(all(c("sensitivity rows: 9", "no-verdict rows: 5",
                    "hardcoded 59 in generator: 0") %in% trimws(res$output)))
})

test_that("a removed verdict-sensitivity section fails the guard", {
  res <- sf_run_sens_guard(sf_sens_guard_copy(drop_section = TRUE))
  expect_equal(res$status, 1L, info = paste(res$output, collapse = "\n"))
  expect_true(any(grepl("missing section: ### Verdict sensitivity", res$output, fixed = TRUE)))
})

test_that("a missing artefact fails the guard instead of passing", {
  res <- sf_run_sens_guard(sf_sens_guard_copy(drop_artefact = TRUE))
  expect_equal(res$status, 1L, info = paste(res$output, collapse = "\n"))
  expect_true(any(grepl("missing file:", res$output, fixed = TRUE)))
})

test_that("a hardcoded 59 in the dense-PCA row fails the guard", {
  res <- sf_run_sens_guard(sf_sens_guard_copy(hardcode59 = TRUE))
  expect_equal(res$status, 1L, info = paste(res$output, collapse = "\n"))
  expect_true(any(grepl("| 59 |", res$output, fixed = TRUE)))
  expect_true(any(grepl("n_traits", res$output, fixed = TRUE)))
})

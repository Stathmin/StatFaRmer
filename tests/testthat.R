# StatFaRmer testthat entrypoint (project is not an R package).
# Run from repo root: Rscript tests/testthat.R
# Or a single file: Rscript -e "testthat::test_file('tests/testthat/test-fixture-mini.R')"

library(testthat)

results <- test_dir(
  path = file.path("tests", "testthat"),
  reporter = "progress",
  stop_on_failure = FALSE
)

# Keep running every file, but fail the process when any test failed or errored.
outcomes <- as.data.frame(results)
if (any(outcomes$failed > 0) || any(outcomes$error)) {
  quit(save = "no", status = 1)
}

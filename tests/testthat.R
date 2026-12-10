# StatFaRmer testthat entrypoint (project is not an R package).
# Run from repo root: Rscript tests/testthat.R
# Or a single file: Rscript -e "testthat::test_file('tests/testthat/test-fixture-mini.R')"

library(testthat)

# F-ADR-BACKFILL-2: fail the gate when the ADR register drifts (dead README
# link, renamed record, missing heading or a quoted ROADMAP heading gone).
adr_guard <- system2(
  file.path(R.home("bin"), "Rscript"),
  file.path("scripts", "verify_adr_register.R"),
  stdout = TRUE, stderr = TRUE
)
adr_status <- attr(adr_guard, "status")
if (!is.null(adr_status) && adr_status != 0L) {
  cat(adr_guard, sep = "\n")
  quit(save = "no", status = 1)
}

# SF-BLUP-BOARD-CLAIM-GUARD: fail the gate when the board re-quotes the
# superseded 0.909 H2 or reopens the BLUP model decision. The same guard pins
# the shipped app-default spatial-on lane B (SF-BLUP-DEFAULT-LANE-CLAIM-GUARD).
blup_guard <- system2(
  file.path(R.home("bin"), "Rscript"),
  file.path("scripts", "verify_blup_board_claims.R"),
  stdout = TRUE, stderr = TRUE
)
blup_status <- attr(blup_guard, "status")
if (!is.null(blup_status) && blup_status != 0L) {
  cat(blup_guard, sep = "\n")
  quit(save = "no", status = 1)
}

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

#!/usr/bin/env Rscript
# SF-BLUP-BOARD-CLAIM-GUARD: guard the board so the next row cannot re-quote
# the superseded 0.909 entry-mean H2 or reopen the BLUP model decision.
# SF-BLUP-DEFAULT-LANE-CLAIM-GUARD: also pin the shipped app-default spatial-on
# lane B (243.138, 0.593803, 0.814319, "app default"), so it cannot be dropped
# while the spatial-off lane A still passes.
# Deterministic check only; no LLM, no LAYA.
#
# Reproduce (repo root):
#   /opt/R-4.6.1/bin/Rscript scripts/verify_blup_board_claims.R
#
# Optional first argument: directory holding ROADMAP.md. The negative tests
# pass a mutated copy. Prints the four counts plus the lane-B counts and stops
# on any drift, so the process exits 1. A missing token is named in the error.

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", mustWork = TRUE)
path <- file.path(root, "ROADMAP.md")
if (!file.exists(path)) stop("missing file: ", path, call. = FALSE)

x <- readLines(path, warn = FALSE)

starts <- grep("^## ", x)
stopifnot(length(starts) > 0L)
ends <- c(starts[-1] - 1L, length(x))
sections <- lapply(seq_along(starts), function(i) x[starts[i]:ends[i]])

# (a) exactly one BLUP model-identification section. Reconciliation rows
# (F-SF-BLUP-MODEL-IDENT-ROW-*) cite the model, they do not state it; only the
# definition section carries the pinned quotes.
model_idx <- grep("SF-BLUP-MODEL-IDENT", x[starts], fixed = TRUE)
model_idx <- model_idx[
  !grepl("SF-BLUP-MODEL-IDENT-ROW", x[starts][model_idx], fixed = TRUE)
]
n_model <- length(model_idx)

# (b) the model decision stays closed.
n_decision <- sum(grepl("model decision is needed", x, fixed = TRUE))

# (c) a pre-fix 0.909 may appear only where the section calls it superseded.
n_stale <- sum(vapply(sections, function(sec) {
  any(grepl("0.909", sec, fixed = TRUE)) &&
    !any(grepl("superseded", sec, ignore.case = TRUE))
}, logical(1)))

# (d) the single model section quotes both identified-model numbers.
quotes <- c("851.013", "0.932035")
have <- rep(FALSE, length(quotes))
if (n_model == 1L) {
  sec <- sections[[model_idx]]
  have <- vapply(quotes, function(q) any(grepl(q, sec, fixed = TRUE)), logical(1))
}

# (e) the single model section quotes the shipped app-default lane B, which is
# spatial on. The spatial-off lane A can stay green while lane B is deleted, so
# lane B needs its own rule; the app default label is what makes it the shipped
# model rather than a design comparison.
lane_b <- c("243.138", "0.593803", "0.814319")
have_b <- rep(FALSE, length(lane_b))
have_default <- FALSE
if (n_model == 1L) {
  sec <- sections[[model_idx]]
  have_b <- vapply(lane_b, function(q) any(grepl(q, sec, fixed = TRUE)), logical(1))
  have_default <- any(grepl("app default", sec, ignore.case = TRUE))
}

cat("file:", path, "\n")
cat("blup model sections:", n_model, "\n")
cat("model decision lines:", n_decision, "\n")
cat("stale 0.909 sections:", n_stale, "\n")
cat("model quotes:", sum(have), "of", length(quotes), "\n")
cat("lane B quotes:", sum(have_b), "of", length(lane_b), "\n")
cat("lane B app default:", if (have_default) "present" else "missing", "\n")

stopifnot(n_model == 1L, n_decision == 0L, n_stale == 0L)

missing <- c(quotes[!have], lane_b[!have_b])
if (!have_default) missing <- c(missing, "app default")
if (length(missing) > 0L) {
  stop("missing token(s) in the BLUP model section: ",
       paste(missing, collapse = ", "), call. = FALSE)
}

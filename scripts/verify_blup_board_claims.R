#!/usr/bin/env Rscript
# SF-BLUP-BOARD-CLAIM-GUARD: guard the board so the next row cannot re-quote
# the superseded 0.909 entry-mean H2 or reopen the BLUP model decision.
# Deterministic check only; no LLM, no LAYA.
#
# Reproduce (repo root):
#   /opt/R-4.6.1/bin/Rscript scripts/verify_blup_board_claims.R
#
# Optional first argument: directory holding ROADMAP.md. The negative tests
# pass a mutated copy. Prints the four counts and stops with stopifnot() on
# any drift, so the process exits 1.

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", mustWork = TRUE)
path <- file.path(root, "ROADMAP.md")
if (!file.exists(path)) stop("missing file: ", path, call. = FALSE)

x <- readLines(path, warn = FALSE)

starts <- grep("^## ", x)
stopifnot(length(starts) > 0L)
ends <- c(starts[-1] - 1L, length(x))
sections <- lapply(seq_along(starts), function(i) x[starts[i]:ends[i]])

# (a) exactly one BLUP model-identification section.
model_idx <- grep("SF-BLUP-MODEL-IDENT", x[starts], fixed = TRUE)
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

cat("file:", path, "\n")
cat("blup model sections:", n_model, "\n")
cat("model decision lines:", n_decision, "\n")
cat("stale 0.909 sections:", n_stale, "\n")
cat("model quotes:", sum(have), "of", length(quotes), "\n")

stopifnot(n_model == 1L, n_decision == 0L, n_stale == 0L, all(have))

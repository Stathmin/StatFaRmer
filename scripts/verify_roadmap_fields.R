#!/usr/bin/env Rscript
# F-ROADMAP-FIELD-TAXONOMY-DUP: guard that every ROADMAP.md section still uses
# the board's four field labels (Правка, Проверка, Блокер, Следствие), in that
# order, exactly once as a top-level bullet. Deterministic check only; no LLM,
# no LAYA.
#
# Reproduce (repo root):
#   /opt/R-4.6.1/bin/Rscript scripts/verify_roadmap_fields.R
#
# Prints the counts used by
# docs/metrics/f-roadmap-field-taxonomy-dup-2026-12-10.md. Stops with
# stopifnot() when any section drifts, so a new row cannot silently leave the
# four-field taxonomy.

root <- normalizePath(".", mustWork = TRUE)
path <- file.path(root, "ROADMAP.md")
x <- readLines(path, warn = FALSE)

starts <- grep("^## ", x)
stopifnot(length(starts) > 0L)
ends <- c(starts[-1] - 1L, length(x))
want <- c("Правка", "Проверка", "Блокер", "Следствие")

labels <- vapply(seq_along(starts), function(i) {
  sec <- x[starts[i]:ends[i]]
  lab <- character(0)
  for (line in sec) {
    if (grepl("^- \\*\\*[^*]+\\.\\*\\*", line)) {
      lab <- c(lab, sub("^- \\*\\*([^*]+)\\.\\*\\*.*$", "\\1", line))
    } else if (grepl("^- [A-Za-z][A-Za-z ]*:", line)) {
      lab <- c(lab, sub("^- ([A-Za-z][A-Za-z ]*):.*$", "\\1", line))
    }
  }
  paste(lab, collapse = ",")
}, character(1))

section <- sub("^## ([^ ]+).*$", "\\1", x[starts])
uniform <- labels == paste(want, collapse = ",")

cat("file:", path, "\n")
cat("sections:", length(starts), "\n")
cat("uniform:", sum(uniform), "\n")
cat("nonuniform:", sum(!uniform), "\n")
for (field in want) {
  cat(field, ":", sum(vapply(strsplit(labels, ",", fixed = TRUE), function(v)
    sum(v == field), integer(1))), "\n")
}
if (any(!uniform)) {
  bad <- data.frame(section = section[!uniform], labels = labels[!uniform])
  print(bad, row.names = FALSE)
}

stopifnot(all(uniform))
stopifnot(all(vapply(want, function(field) sum(vapply(
  strsplit(labels, ",", fixed = TRUE), function(v) sum(v == field), integer(1)
)) == length(starts), logical(1))))

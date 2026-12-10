#!/usr/bin/env Rscript
# F-ADR-BACKFILL-2: guard the ADR register so a renamed record, a dropped
# README link, a missing record heading or a renamed ROADMAP heading cannot
# leave a dead reference. Deterministic check only; no LLM, no LAYA.
#
# Reproduce (repo root):
#   /opt/R-4.6.1/bin/Rscript scripts/verify_adr_register.R
#
# Optional first argument: directory holding ROADMAP.md and docs/adr/. The
# negative tests pass a mutated copy. Exits non-zero on any drift.

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", mustWork = TRUE)
adr_dir <- file.path(root, "docs", "adr")
roadmap <- file.path(root, "ROADMAP.md")

check <- function(ok, msg) {
  if (!isTRUE(ok)) stop(msg, call. = FALSE)
}

check(dir.exists(adr_dir), paste("missing directory:", adr_dir))
check(file.exists(roadmap), paste("missing file:", roadmap))

# 1. Record glob: ADR-0001, ADR-0002, ... with no gap, no reuse.
files <- sort(list.files(adr_dir, pattern = "^ADR-.*\\.md$"))
check(length(files) > 0L, "no ADR-*.md records")
check(all(grepl("^ADR-[0-9]{4}-.+\\.md$", files)),
      paste("bad record name:", paste(files[!grepl("^ADR-[0-9]{4}-.+\\.md$", files)], collapse = ", ")))
nums <- sub("^ADR-([0-9]{4})-.*$", "\\1", files)
check(identical(nums, sprintf("%04d", seq_along(files))),
      paste("record numbers are not sequential from 0001:", paste(nums, collapse = ", ")))

# 2. README index: every relative link resolves, every record is linked once.
readme <- readLines(file.path(adr_dir, "README.md"), warn = FALSE)
links <- unlist(regmatches(readme, gregexpr("\\[[^]]*\\]\\(([^)]+)\\)", readme)))
links <- sub("^\\[[^]]*\\]\\(([^)]+)\\)$", "\\1", links)
links <- links[!grepl("^(https?://|#|mailto:)", links)]
check(all(file.exists(file.path(adr_dir, links))),
      paste("dead README link:", paste(links[!file.exists(file.path(adr_dir, links))], collapse = ", ")))
check(all(links %in% files),
      paste("README links outside the record glob:", paste(setdiff(links, files), collapse = ", ")))
check(all(files %in% links),
      paste("record not linked from README:", paste(setdiff(files, links), collapse = ", ")))
check(!anyDuplicated(links), "README links a record more than once")

# 3. Each record has exactly Status, Context, Decision, Consequences, in order,
#    and no heading has an empty body.
want <- c("Status", "Context", "Decision", "Consequences")
for (file in files) {
  x <- readLines(file.path(adr_dir, file), warn = FALSE)
  h <- grep("^## ", x)
  got <- trimws(sub("^## +", "", x[h]))
  check(identical(got, want),
        paste(file, "headings are", paste(got, collapse = ","), "not", paste(want, collapse = ",")))
  ends <- c(h[-1] - 1L, length(x))
  body <- vapply(seq_along(h), function(i) {
    ends[i] > h[i] && any(nzchar(trimws(x[(h[i] + 1L):ends[i]])))
  }, logical(1))
  check(all(body), paste(file, "has an empty section:", paste(want[!body], collapse = ", ")))
}

# 4. Each quoted `> ROADMAP.md:` line exists verbatim in ROADMAP.md.
roadmap_lines <- trimws(readLines(roadmap, warn = FALSE))
quotes <- unlist(lapply(files, function(file) {
  x <- readLines(file.path(adr_dir, file), warn = FALSE)
  q <- grep("^> ROADMAP\\.md: `.*`$", x, value = TRUE)
  sub("^> ROADMAP\\.md: `(.*)`$", "\\1", q)
}))
check(length(quotes) >= length(files), "an ADR quotes no ROADMAP heading")
check(all(quotes %in% roadmap_lines),
      paste("quote not found in ROADMAP.md:", paste(quotes[!quotes %in% roadmap_lines], collapse = " | ")))

cat("adr dir:", adr_dir, "\n")
cat("records:", length(files), "\n")
cat("readme links:", length(links), "\n")
cat(sprintf("headings: %d/%d records with %s\n",
            length(files), length(files), paste(want, collapse = ",")))
cat(sprintf("quotes: %d/%d resolve in ROADMAP.md\n", length(quotes), length(quotes)))
cat("OK\n")

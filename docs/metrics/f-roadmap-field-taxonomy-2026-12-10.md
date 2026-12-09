# ROADMAP-FIELD-TAXONOMY — every roadmap section uses the board's four fields

Date: 2026-12-10. Branch: `chore/roadmap-field-taxonomy` (from `origin/main`,
`984a2f0`). Task: `ROADMAP-FIELD-TAXONOMY`. Owner: roadmap worker.

## Finding

The board reads one field set per roadmap row: правка, проверка, блокер and
следствие. The `SF-BLUP-DR-ROW` section used those labels, but the rest of
`ROADMAP.md` did not:

- 23/27 sections used English or one-off top-level labels, 13 of them with the
  exact `Change` / `Test` / `Evidence` / `Result` set and the rest with
  `Registry`, `Code`, `Estimator`, `Consumer`, `Scope`, …;
- only 5/27 sections carried an explicit `Блокер` field, so a row with no
  blocker could not be told from a row that never recorded one;
- 4 sections (`S-ICC-UNBALANCED`, `SF-I2-FULL`, `SF-I2-RUN-ID`,
  `SF-DIGITAL-MOVE`) wrote their result as a trailing paragraph outside any
  bullet, which a field parser also misses.

A uniform parser therefore could not read the file. This is a documentation
taxonomy fix only; no R source, test or dependency changed.

## Run environment

- Interpreter: `/opt/R-4.6.1/bin/Rscript` → `R version 4.6.1 (2026-06-24)`,
  `R.version$major.minor` = `4.6.1`. Matches the repo pin
  (`renv.lock` `R.Version` = `4.6.1`, check scripts use
  `/opt/R-4.6.1/bin/Rscript`).
- No package was added or changed; `renv.lock` is untouched.
- The check itself is base R, no package.

## Change

`ROADMAP.md` only. Every `##` section now has exactly one top-level bullet for
each board field, in this order:

```markdown
- **Правка.** …
- **Проверка.** …
- **Блокер.** None.        # or the named blocker
- **Следствие.** …
```

Mapping used by the rewrite:

| Old top-level label | New board field |
|---|---|
| `Change`, `Code`, `Data`, `Registry`, `Decision`, `Call`, `Output`, `Manifest`, `Determinism`, `Default output`, `Missingness`, `Outliers`, `Method drift`, `Filters`, `Reuse`, `Estimator`, `Scope and filters` | `Правка` |
| `Test`, `Tests`, `Evidence`, `Interval`, `Contract`, `Fixture` | `Проверка` |
| `Result`, `Consumer`, `Scope`, `Not changed` | `Следствие` |

Former sub-labels stay as nested bullets or as continuation lines inside the
matching board field. No prose, code span, hash or acceptance sentence was
removed; the only deleted text is the duplicate `Evidence:` line in
`S-ICC-UNBALANCED`, whose result paragraph already moved into `Следствие`.
`Блокер. None.` was added where the section had no explicit blocker.

## Measurement

Fieldcheck script (base R; reads a roadmap path, splits on `^## `, collects
top-level bullet labels and compares each section with the four board labels):

```r
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else "ROADMAP.md"
x <- readLines(path)
starts <- grep("^## ", x)
ends <- c(starts[-1] - 1L, length(x))
want <- c("Правка", "Проверка", "Блокер", "Следствие")
res <- lapply(seq_along(starts), function(i) {
  sec <- x[starts[i]:ends[i]]
  lab <- character(0)
  for (line in sec) {
    if (grepl("^- \\*\\*[^*]+\\.\\*\\*", line)) {
      lab <- c(lab, sub("^- \\*\\*([^*]+)\\.\\*\\*.*$", "\\1", line))
    } else if (grepl("^- [A-Za-z][A-Za-z ]*:", line)) {
      lab <- c(lab, sub("^- ([A-Za-z][A-Za-z ]*):.*$", "\\1", line))
    }
  }
  data.frame(section = sub("^## ([^ ]+).*$", "\\1", x[starts[i]]),
             labels = paste(lab, collapse = ","),
             uniform = identical(lab, want))
})
res <- do.call(rbind, res)
cat("file:", path, "\n")
cat("sections:", nrow(res), "\n")
cat("uniform:", sum(res$uniform), "\n")
cat("nonuniform:", sum(!res$uniform), "\n")
if (any(!res$uniform)) print(res[!res$uniform, c("section", "labels")], row.names = FALSE)
print(table(unlist(strsplit(res$labels, ",", fixed = TRUE))))
```

Commands and results:

```console
$ git show origin/main:ROADMAP.md > /tmp/opencode/ROADMAP.before.md
$ /opt/R-4.6.1/bin/Rscript /tmp/opencode/roadmap_field_check.R /tmp/opencode/ROADMAP.before.md
file: /tmp/opencode/ROADMAP.before.md
sections: 27
uniform: 4
nonuniform: 23

$ /opt/R-4.6.1/bin/Rscript /tmp/opencode/roadmap_field_check.R ROADMAP.md
file: ROADMAP.md
sections: 28
uniform: 28
nonuniform: 0
field counts:
   Блокер    Правка  Проверка Следствие
       28        28        28        28
```

The 28th section is the new `ROADMAP-FIELD-TAXONOMY` row; the 27 measured
before are the same rows in `origin/main`. Uniform sections 4/27 → 27/27
before the new row, 28/28 after it.

Grep proof on the final file (each count must equal the section count, and the
English/one-off top-level labels must be zero):

```console
$ grep -c '^## ' ROADMAP.md                        # 28
$ grep -c '^\- \*\*Правка\.\*\*' ROADMAP.md        # 28
$ grep -c '^\- \*\*Проверка\.\*\*' ROADMAP.md      # 28
$ grep -c '^\- \*\*Блокер\.\*\*' ROADMAP.md        # 28
$ grep -c '^\- \*\*Следствие\.\*\*' ROADMAP.md     # 28
$ grep -cE '^\- [A-Za-z][A-Za-z ]*:' ROADMAP.md    # 0
$ grep -cP '^\- \*\*(?!Правка|Проверка|Блокер|Следствие)' ROADMAP.md  # 0
```

Before the change the same greps gave 22 `Evidence`, 14 `Change`, 13 `Result`,
11 `Test` and 5 `Блокер` top-level labels across 27 sections.

## Not changed

- No R code, test, config, `renv.lock` entry or dependency.
- Section titles, statuses, acceptance paragraphs and evidence references are
  unchanged; only the field label of a bullet and its nesting changed.
- No new roadmap row for any other task; this section is the row for this task.

## Risk

`Блокер. None.` is asserted for the historical rows from their own text. Three
rows (`ENV-EMMEANS-MISSING-01`, `SF-S2-REPEATABILITY`, `SF-S4-MANIFEST`) state
a residual risk or a not-changed item; those stay as nested bullets rather than
blockers, matching their original wording.

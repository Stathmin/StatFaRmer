# I2: one run_id and one run manifest across the plant-to-primer chain.
#
# A run is a small JSON registry in results/runs/<run_id>/run.json. Each stage
# writes its own JSON under stages/ and appends a summary to the registry:
#   phenotype -> gwas -> dossier -> marker
# Every stage records the tool, its version, the date and the input/output files
# with sha256, so `sf_run_verify()` can show a broken link instead of trusting
# the filenames. The registry is the plain manifest; `R/sf_rocrate.R` publishes
# the same facts as an RO-Crate 1.1 / PROV-O envelope. No Shiny, no package
# conversion.

# Default stage order for the full plant-to-primer chain.
sf_run_stage_order <- c("phenotype", "gwas", "dossier", "marker")

# GWASILIY locus-evidence facts the run carries beside the locus row. These are
# the columns the dossier and the case study cite, not a copy of the table.
sf_run_evidence_fields <- c(
  "h2_locus", "cs_source", "cs_size", "cs_pip", "replication_status",
  "validate_scan", "validate_n_years", "loo_status"
)

# Locus columns the GWAS stage copies from GWASILIY `gwas-loci.tsv` and
# annotation facts it copies from `locus-annotation-v2.tsv`. The verifier
# re-reads both rows, so a copied value cannot drift from its source.
sf_run_locus_fields <- c(
  "set", "trait", "index_snp", "chr", "bp", "p", "q", "effect", "se", "maf",
  "tier", "credible_set", "genes", "nearest_gene", "gene_assembly"
)
sf_run_annotation_fields <- c(
  "annotation_status", "gene_test_top_gene", "gene_test_top_p",
  "pathway_status"
)

#' A path relative to the run root when it is inside it
#' @param path File path.
#' @param root Run root.
#' @return Character scalar; relative when possible, otherwise absolute.
sf_run_rel_path <- function(path, root = ".") {
  absolute <- normalizePath(path, mustWork = FALSE)
  root_abs <- normalizePath(root, mustWork = FALSE)
  prefix <- paste0(root_abs, .Platform$file.sep)
  if (startsWith(absolute, prefix)) {
    substring(absolute, nchar(prefix) + 1L)
  } else {
    absolute
  }
}

#' Hashes for a set of files
#' @param paths File paths.
#' @param root Run root used to store relative paths.
#' @return Data frame with `path`, `bytes` and `sha256`.
sf_run_files <- function(paths, root = ".") {
  if (!length(paths)) {
    return(data.frame(
      path = character(), bytes = numeric(), sha256 = character(),
      stringsAsFactors = FALSE
    ))
  }
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    stop("run input file is missing: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  data.frame(
    path = vapply(paths, sf_run_rel_path, character(1), root = root),
    bytes = unname(file.info(paths)$size),
    sha256 = vapply(paths, function(path) {
      digest::digest(file = path, algo = "sha256")
    }, character(1)),
    stringsAsFactors = FALSE
  )
}

#' One locus-evidence row for a run stage
#'
#' Reads the published GWASILIY `locus-evidence.tsv` and returns the cited
#' evidence columns for one locus. A missing table, a missing column or a
#' missing locus stops the run, so the stage cannot fall back to the weaker
#' locus table without saying so.
#'
#' @param evidence_file Path to `locus-evidence.tsv`.
#' @param locus_id Locus identifier.
#' @param fields Evidence columns to carry; defaults to
#'   `sf_run_evidence_fields`.
#' @return One-row data frame of `fields`.
sf_run_locus_evidence <- function(evidence_file, locus_id,
                                  fields = sf_run_evidence_fields) {
  if (!file.exists(evidence_file)) {
    stop("locus-evidence table is missing: ", evidence_file, call. = FALSE)
  }
  tab <- utils::read.delim(evidence_file, check.names = FALSE,
                           stringsAsFactors = FALSE)
  absent <- setdiff(c("locus_id", fields), names(tab))
  if (length(absent)) {
    stop("locus-evidence table is missing columns: ",
         paste(absent, collapse = ", "), call. = FALSE)
  }
  row <- tab[tab$locus_id == locus_id, , drop = FALSE]
  if (!nrow(row)) {
    stop("locus-evidence table has no row for locus ", locus_id, call. = FALSE)
  }
  row[1L, fields, drop = FALSE]
}

#' Check and normalise a run identifier
#' @param run_id Candidate identifier.
#' @return The identifier.
sf_run_check_id <- function(run_id) {
  if (!is.character(run_id) || length(run_id) != 1L || is.na(run_id) ||
      !grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", run_id)) {
    stop("run_id must be one non-empty token: letters, digits, dot, dash or ",
         "underscore", call. = FALSE)
  }
  run_id
}

#' Read a run registry
#' @param run_file Path to `run.json`.
#' @return Parsed run list.
sf_run_read <- function(run_file) {
  if (!file.exists(run_file)) {
    stop("run registry not found: ", run_file, call. = FALSE)
  }
  jsonlite::read_json(run_file, simplifyVector = FALSE)
}

#' Write a run registry
#' @param run Run list.
#' @param run_file Path to `run.json`.
#' @return `run_file`, invisibly.
sf_run_write <- function(run, run_file) {
  dir.create(dirname(run_file), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(
    run, run_file, auto_unbox = TRUE, pretty = TRUE, digits = NA,
    null = "null"
  )
  invisible(run_file)
}

#' Start one run registry
#'
#' @param project_dir Project directory the run starts from.
#' @param run_id Stable identifier shared by every stage.
#' @param date Run date, `YYYY-MM-DD`; defaults to the current UTC date.
#' @param out Registry path; defaults to
#'   `results/runs/<run_id>/run.json`.
#' @param inputs Files the run consumes at the start.
#' @param root Root for relative paths in the registry.
#' @return The run list, invisibly.
sf_run_start <- function(project_dir, run_id, date = NULL, out = NULL,
                         inputs = NULL, root = ".") {
  run_id <- sf_run_check_id(run_id)
  if (is.null(date)) date <- format(Sys.Date(), "%Y-%m-%d")
  if (is.null(out)) out <- file.path("results", "runs", run_id, "run.json")
  project <- basename(normalizePath(project_dir, mustWork = TRUE))
  if (is.null(inputs)) {
    inputs <- list.files(project_dir, full.names = TRUE)
  }
  run <- list(
    schema = "StatFaRmer/run@1",
    run_id = run_id,
    date = date,
    project = project,
    producer = "StatFaRmer::sf_run_start",
    root = normalizePath(root, mustWork = TRUE),
    inputs = sf_run_files(inputs, root = root),
    stages = list()
  )
  sf_run_write(run, out)
  invisible(run)
}

#' Add one stage to a run
#'
#' The stage JSON is written beside the registry and the registry is updated in
#' place. Re-adding a stage replaces it, so a rerun does not accumulate stale
#' records.
#'
#' @param run_file Path to `run.json`.
#' @param stage Stage name (`"phenotype"`, `"gwas"`, `"dossier"` or `"marker"`
#'   in the plant-to-primer chain).
#' @param tool Tool that produced the stage.
#' @param tool_version Version or commit of that tool.
#' @param inputs Input files.
#' @param outputs Output files.
#' @param notes Optional character vector of facts the report should carry.
#' @param date Stage date; defaults to the run date.
#' @param root Root for relative paths; defaults to the registry's root.
#' @return The stage list, invisibly.
sf_run_add_stage <- function(run_file, stage, tool, tool_version, inputs,
                             outputs, notes = NULL, date = NULL, root = NULL) {
  run <- sf_run_read(run_file)
  if (is.null(root)) root <- run$root
  if (is.null(date)) date <- run$date
  stage_id <- sf_run_check_id(stage)
  record <- list(
    schema = "StatFaRmer/run-stage@1",
    run_id = run$run_id,
    stage = stage_id,
    date = date,
    tool = tool,
    tool_version = tool_version,
    inputs = sf_run_files(inputs, root = root),
    outputs = sf_run_files(outputs, root = root),
    notes = if (is.null(notes)) character() else as.character(notes)
  )
  stage_file <- file.path(dirname(run_file), "stages", paste0(stage_id, ".json"))
  sf_run_write(record, stage_file)
  keep <- vapply(run$stages, function(x) !identical(x$stage, stage_id),
                 logical(1))
  run$stages <- c(run$stages[keep], list(list(
    stage = stage_id, file = sf_run_rel_path(stage_file, root),
    tool = tool, tool_version = tool_version, date = date
  )))
  present <- vapply(run$stages, function(x) x$stage, character(1))
  expected <- sf_run_stage_order
  run$stages <- run$stages[match(expected[expected %in% present], present)]
  sf_run_write(run, run_file)
  invisible(record)
}

#' One verification check
#' @param stage Stage name.
#' @param check Check name.
#' @param ok Logical.
#' @param detail Short explanation.
#' @return One-row data frame.
sf_run_check_row <- function(stage, check, ok, detail = "") {
  data.frame(
    stage = stage, check = check, ok = isTRUE(ok), detail = as.character(detail),
    stringsAsFactors = FALSE
  )
}

#' Verify the run chain
#'
#' Checks the shared `run_id`, the expected stage order, every recorded hash and
#' that each stage consumes at least one output of the previous stage. Returns a
#' table; with `stop_on_error = TRUE` a failed check also stops with the broken
#' links named.
#'
#' @param run_file Path to `run.json`.
#' @param expected Expected stage order; defaults to the four-stage
#'   plant-to-primer chain. Pass `c("phenotype", "gwas", "marker")` to verify a
#'   legacy run that never had a dossier stage.
#' @param stop_on_error Stop when any check fails.
#' @return Data frame with `stage`, `check`, `ok` and `detail`.
sf_run_verify <- function(run_file,
                          expected = sf_run_stage_order,
                          stop_on_error = TRUE) {
  run <- sf_run_read(run_file)
  root <- run$root
  rows <- list()
  norm <- function(x) if (length(x) != 1L || is.na(x)) "NA" else
    as.character(x)
  # Numeric fields lose trailing digits when the row is written, so compare
  # parsed numbers with a small relative tolerance.
  same_value <- function(got, want) {
    if (identical(norm(got), norm(want))) return(TRUE)
    if (norm(got) == "NA" || norm(want) == "NA") return(FALSE)
    nums <- suppressWarnings(as.numeric(c(got, want)))
    if (anyNA(nums)) return(FALSE)
    isTRUE(abs(nums[[1L]] - nums[[2L]]) <= 1e-9 * max(1, abs(nums)))
  }
  stages <- vapply(run$stages, function(x) x$stage, character(1))
  present <- stages[stages %in% expected]
  rows[[length(rows) + 1L]] <- sf_run_check_row(
    "run", "run_id", !is.null(run$run_id) && nzchar(run$run_id), run$run_id
  )
  rows[[length(rows) + 1L]] <- sf_run_check_row(
    "run", "stage_order", identical(present, expected),
    paste(stages, collapse = " -> ")
  )

  records <- list()
  for (stage in present) {
    entry <- run$stages[[match(stage, stages)]]
    stage_file <- if (grepl("^(/|[A-Za-z]:)", entry$file)) {
      entry$file
    } else {
      file.path(root, entry$file)
    }
    if (!file.exists(stage_file)) {
      rows[[length(rows) + 1L]] <- sf_run_check_row(
        stage, "stage_file", FALSE, entry$file
      )
      next
    }
    record <- jsonlite::read_json(stage_file, simplifyVector = FALSE)
    records[[stage]] <- record
    stage_id <- if (is.null(record$run_id)) "NA" else record$run_id
    rows[[length(rows) + 1L]] <- sf_run_check_row(
      stage, "stage_run_id", identical(record$run_id, run$run_id),
      paste0("run_id ", stage_id)
    )
    files <- c(record$inputs, record$outputs)
    for (file in files) {
      path <- file$path
      if (is.null(path) || !nzchar(path)) {
        rows[[length(rows) + 1L]] <- sf_run_check_row(
          stage, "file_path", FALSE, "empty path"
        )
        next
      }
      resolved <- if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(root, path)
      if (!file.exists(resolved)) {
        rows[[length(rows) + 1L]] <- sf_run_check_row(
          stage, "file_exists", FALSE, paste("missing", path)
        )
        next
      }
      actual <- digest::digest(file = resolved, algo = "sha256")
      rows[[length(rows) + 1L]] <- sf_run_check_row(
        stage, "sha256", identical(actual, file$sha256),
        paste(path, if (identical(actual, file$sha256)) "ok" else "changed")
      )
    }
  }

  # Each downstream stage must consume a file the upstream stage wrote.
  for (i in seq_along(expected)[-1L]) {
    upstream <- expected[[i - 1L]]
    downstream <- expected[[i]]
    up <- records[[upstream]]
    down <- records[[downstream]]
    if (is.null(up) || is.null(down)) {
      rows[[length(rows) + 1L]] <- sf_run_check_row(
        downstream, "chain_link", FALSE,
        paste("missing stage", if (is.null(up)) upstream else downstream)
      )
      next
    }
    up_paths <- vapply(up$outputs, function(x) as.character(x$path), character(1))
    down_paths <- vapply(down$inputs, function(x) as.character(x$path), character(1))
    linked <- intersect(up_paths, down_paths)
    rows[[length(rows) + 1L]] <- sf_run_check_row(
      downstream, "chain_link", length(linked) > 0L,
      if (length(linked)) paste(linked, collapse = ", ") else "no upstream output"
    )
  }

  # The phenotype export manifest must carry the run id the registry names.
  phenotype <- records[["phenotype"]]
  if (!is.null(phenotype)) {
    manifests <- Filter(function(x) {
      path <- if (is.null(x$path)) "" else x$path
      grepl("\\.json$", path)
    }, phenotype$outputs)
    found <- FALSE
    for (file in manifests) {
      path <- file$path
      resolved <- if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(root, path)
      if (!file.exists(resolved)) next
      meta <- jsonlite::read_json(resolved, simplifyVector = FALSE)
      if (identical(meta$run_id, run$run_id)) found <- TRUE
    }
    rows[[length(rows) + 1L]] <- sf_run_check_row(
      "phenotype", "manifest_run_id", found,
      if (found) run$run_id else "no phenotype manifest carries the run id"
    )
  }

  # Every JSON stage output must name the shared run id. The dossier copy is
  # the one exception: it is the published Merovingen bytes, and its sidecar
  # carries our run_id and the source hash instead.
  for (stage in names(records)) {
    record <- records[[stage]]
    for (file in record$outputs) {
      path <- as.character(file$path)
      if (!grepl("\\.json$", path)) next
      resolved <- if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(root, path)
      if (!file.exists(resolved)) next
      meta <- tryCatch(
        jsonlite::read_json(resolved, simplifyVector = FALSE),
        error = function(e) NULL
      )
      if (is.null(meta) || is.null(meta$run_id)) next
      if (identical(stage, "dossier") &&
          !identical(basename(path), "provenance.json")) next
      rows[[length(rows) + 1L]] <- sf_run_check_row(
        stage, "artifact_run_id", identical(meta$run_id, run$run_id),
        paste(path, "run_id", meta$run_id)
      )
    }
  }

  # A tabular stage output repeats the run id in a column as the join key for
  # downstream tools. The file hash pins the bytes but not that the rows belong
  # to this run: a row copied from another run with its hash re-recorded would
  # pass every other check. Assert the column, not the filename.
  for (stage in names(records)) {
    record <- records[[stage]]
    for (file in record$outputs) {
      path <- as.character(file$path)
      if (!grepl("\\.(tsv|csv)$", path)) next
      resolved <- if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(root, path)
      if (!file.exists(resolved)) next
      tab <- tryCatch(
        utils::read.table(resolved, header = TRUE,
                          sep = if (grepl("\\.csv$", path)) "," else "\t",
                          check.names = FALSE, stringsAsFactors = FALSE,
                          comment.char = ""),
        error = function(e) NULL
      )
      if (is.null(tab) || !"run_id" %in% names(tab)) next
      ids <- unique(as.character(tab$run_id))
      same <- all(ids == run$run_id)
      rows[[length(rows) + 1L]] <- sf_run_check_row(
        stage, "row_run_id", same,
        paste0(path, " ", if (same) "ok" else paste0(
          "foreign run_id ", paste(setdiff(ids, run$run_id), collapse = ", ")))
      )
    }
  }

  # The GWAS stage row the dossier must agree with. The run is scoped to one
  # locus, so the first run-scoped locus table is that row.
  gwas_locus <- NULL
  gwas_row <- NULL
  gwas_stage <- records[["gwas"]]
  if (!is.null(gwas_stage)) {
    gwas_tables <- Filter(function(x) grepl("\\.tsv$", as.character(x$path)),
                          gwas_stage$outputs)
    if (length(gwas_tables)) {
      path <- as.character(gwas_tables[[1L]]$path)
      resolved <- if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(root, path)
      if (file.exists(resolved)) {
        row <- utils::read.delim(resolved, check.names = FALSE,
                                 stringsAsFactors = FALSE, nrows = 1L)
        if (nrow(row)) {
          gwas_row <- row
          field <- function(name) {
            if (is.null(row[[name]])) NA_character_ else as.character(row[[name]])
          }
          gwas_locus <- list(locus_id = field("locus_id"),
                             trait = field("trait"),
                             chr = field("chr"),
                             bp = field("bp"),
                             index_snp = field("index_snp"))
        }
      }
    }
  }

  # The GWAS row copies the cited locus-evidence fields and the evidence hash
  # from the published table. Hashing that table pins its bytes but not that the
  # row still agrees with it, so an edited value with every hash re-recorded
  # would pass. Re-read the row's cited source, compare each copied field and
  # the recorded source hash.
  if (!is.null(gwas_row) && any(sf_run_evidence_fields %in% names(gwas_row))) {
    first <- function(name) {
      if (is.null(gwas_row[[name]])) NA_character_ else as.character(gwas_row[[name]])
    }
    source_path <- first("evidence_source")
    resolved <- if (is.na(source_path)) NULL else
      if (grepl("^(/|[A-Za-z]:)", source_path)) source_path else
        file.path(root, source_path)
    evidence <- if (!is.null(resolved) && file.exists(resolved)) {
      tryCatch(
        utils::read.delim(resolved, check.names = FALSE, stringsAsFactors = FALSE,
                          colClasses = "character", na.strings = NULL),
        error = function(e) NULL
      )
    } else NULL
    cite <- if (is.null(evidence) || !"locus_id" %in% names(evidence)) NULL else
      evidence[as.character(evidence$locus_id) == first("locus_id"), , drop = FALSE]
    if (!is.null(cite) && nrow(cite)) {
      cite <- cite[1L, , drop = FALSE]
      for (field in sf_run_evidence_fields) {
        got <- first(field)
        if (is.null(cite[[field]])) {
          same <- FALSE
          want <- "(missing column)"
        } else {
          want <- as.character(cite[[field]][1L])
          same <- same_value(got, want)
        }
        rows[[length(rows) + 1L]] <- sf_run_check_row(
          "gwas", "gwas_evidence_identity", same,
          paste0("gwas-locus.tsv ", field, " ", norm(got),
                 " vs evidence ", norm(want))
        )
      }
      actual <- digest::digest(file = resolved, algo = "sha256")
      same <- identical(first("evidence_sha256"), actual)
      rows[[length(rows) + 1L]] <- sf_run_check_row(
        "gwas", "gwas_evidence_hash", same,
        paste0("evidence_sha256 ", norm(first("evidence_sha256")),
               if (same) " ok" else paste0(" vs actual ", actual))
      )
    } else {
      rows[[length(rows) + 1L]] <- sf_run_check_row(
        "gwas", "gwas_evidence_identity", FALSE,
        paste0("evidence row ", norm(first("locus_id")), " not found in ",
               norm(source_path))
      )
    }
  }

  # The GWAS row copies locus columns and annotation facts from the published
  # tables and records both hashes. Hashing the sources proves which bytes were
  # read, not that the row still carries them; re-read both cited tables, select
  # the row by locus_id, and compare every copied field and recorded hash. A
  # value edited with every stage hash re-recorded fails here.
  if (!is.null(gwas_row) && "source_table" %in% names(gwas_row)) {
    first <- function(name) {
      if (is.null(gwas_row[[name]])) NA_character_ else as.character(gwas_row[[name]])
    }
    table_checks <- function(label, path, fields, prefix) {
      resolved <- if (is.na(path)) NULL else
        if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(root, path)
      tab <- if (!is.null(resolved) && file.exists(resolved)) {
        tryCatch(
          utils::read.delim(resolved, check.names = FALSE,
                            stringsAsFactors = FALSE),
          error = function(e) NULL
        )
      } else NULL
      cite <- if (is.null(tab) || !"locus_id" %in% names(tab)) NULL else
        tab[as.character(tab$locus_id) == first("locus_id"), , drop = FALSE]
      out <- list()
      if (is.null(cite) || !nrow(cite)) {
        return(list(sf_run_check_row(
          "gwas", paste0("gwas_", prefix, "_identity"), FALSE,
          paste0(label, " row ", norm(first("locus_id")), " not found in ",
                 norm(path))
        )))
      }
      cite <- cite[1L, , drop = FALSE]
      for (field in fields) {
        got <- first(field)
        if (is.null(cite[[field]])) {
          same <- FALSE
          want <- "(missing column)"
        } else {
          want <- as.character(cite[[field]][1L])
          same <- same_value(got, want)
        }
        out[[length(out) + 1L]] <- sf_run_check_row(
          "gwas", paste0("gwas_", prefix, "_identity"), same,
          paste0(label, " ", field, " ", norm(got), " vs ", norm(want))
        )
      }
      actual <- digest::digest(file = resolved, algo = "sha256")
      recorded <- first(paste0(prefix, "_sha256"))
      same <- identical(recorded, actual)
      out[[length(out) + 1L]] <- sf_run_check_row(
        "gwas", paste0("gwas_", prefix, "_hash"), same,
        paste0(prefix, "_sha256 ", norm(recorded),
               if (same) " ok" else paste0(" vs actual ", actual))
      )
      out
    }
    rows <- c(rows, table_checks("gwas-loci.tsv", first("source_table"),
                                sf_run_locus_fields, "source"))
    if ("annotation_source" %in% names(gwas_row)) {
      rows <- c(rows, table_checks("locus-annotation-v2.tsv",
                                   first("annotation_source"),
                                   sf_run_annotation_fields, "annotation"))
    }
  }

  # The dossier sidecar must carry our run_id and hashes that match the copy.
  dossier_stage <- records[["dossier"]]
  if (!is.null(dossier_stage)) {
    sidecars <- Filter(function(x) grepl("provenance\\.json$", x$path),
                       dossier_stage$outputs)
    if (!length(sidecars)) {
      rows[[length(rows) + 1L]] <- sf_run_check_row(
        "dossier", "dossier_sidecar", FALSE, "no provenance.json output"
      )
    }
    copies <- Filter(function(x) grepl("dossier\\.json$", x$path),
                     dossier_stage$outputs)
    for (file in sidecars) {
      path <- as.character(file$path)
      resolved <- if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(root, path)
      if (!file.exists(resolved)) next
      side <- jsonlite::read_json(resolved, simplifyVector = FALSE)
      rows[[length(rows) + 1L]] <- sf_run_check_row(
        "dossier", "dossier_run_id", identical(side$run_id, run$run_id),
        paste(path, "run_id", side$run_id)
      )
      # Hash parity proves the dossier bytes did not change; it cannot prove the
      # dossier describes the same locus as the GWAS row the run carries. Assert
      # that identity field by field, so a dossier for another locus is visible.
      for (field in c("locus_id", "index_snp")) {
        want <- if (is.null(gwas_locus)) NULL else gwas_locus[[field]]
        got <- if (is.null(side[[field]])) NULL else as.character(side[[field]])
        same <- !is.null(want) && !is.null(got) && identical(got, want)
        rows[[length(rows) + 1L]] <- sf_run_check_row(
          "dossier", "dossier_locus_identity", same,
          paste0(path, " ", field, " ",
                 if (is.null(got)) "NA" else got,
                 if (is.null(want)) " (no GWAS locus row)" else
                   paste0(" vs gwas ", want))
        )
      }
      for (copy in copies) {
        copy_path <- as.character(copy$path)
        copy_resolved <- if (grepl("^(/|[A-Za-z]:)", copy_path)) copy_path else
          file.path(root, copy_path)
        if (!file.exists(copy_resolved)) next
        actual <- digest::digest(file = copy_resolved, algo = "sha256")
        same <- identical(actual, side$dossier_sha256) &&
          identical(side$source_sha256, side$dossier_sha256)
        rows[[length(rows) + 1L]] <- sf_run_check_row(
          "dossier", "dossier_source_hash", same,
          paste(copy_path, if (same) "matches source sha256" else
            "does not match source sha256")
        )
      }
    }
  }

  # The marker bundle repeats the locus; prove it is the same locus as the GWAS
  # row, so a marker for another target cannot ride a clean hash chain.
  marker_stage <- records[["marker"]]
  if (!is.null(marker_stage)) {
    bundles <- Filter(function(x) grepl("marker-bundle\\.json$", x$path),
                      marker_stage$outputs)
    for (file in bundles) {
      path <- as.character(file$path)
      resolved <- if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(root, path)
      if (!file.exists(resolved)) next
      bundle <- jsonlite::read_json(resolved, simplifyVector = FALSE)
      for (field in c("locus_id", "trait", "chr", "bp", "index_snp")) {
        want <- if (is.null(gwas_locus)) NULL else gwas_locus[[field]]
        got <- if (is.null(bundle$locus[[field]])) NULL else
          as.character(bundle$locus[[field]])
        same <- !is.null(want) && !is.null(got) && identical(got, want)
        rows[[length(rows) + 1L]] <- sf_run_check_row(
          "marker", "marker_locus_identity", same,
          paste0(path, " locus.", field, " ",
                 if (is.null(got)) "NA" else got,
                 if (is.null(want)) " (no GWAS locus row)" else
                   paste0(" vs gwas ", want))
        )
      }
      # The bundle copies its assay id and primer sequences from the cited
      # validation panel row, but the recorded hash only pins the panel bytes.
      # Re-read that row by its assay name and compare every copied field, so a
      # bundle that names another assay or carries another row's primers fails.
      panel_path <- if (is.null(bundle$source$path)) NULL else
        as.character(bundle$source$path)
      panel_resolved <- if (is.null(panel_path)) NULL else
        if (grepl("^(/|[A-Za-z]:)", panel_path)) panel_path else
          file.path(root, panel_path)
      panel <- if (!is.null(panel_resolved) && file.exists(panel_resolved)) {
        tryCatch(
          utils::read.csv(panel_resolved, check.names = FALSE,
                          stringsAsFactors = FALSE, na.strings = "NA"),
          error = function(e) NULL
        )
      } else NULL
      panel_locus <- if (is.null(bundle$source$panel_locus)) NULL else
        as.character(bundle$source$panel_locus)
      prow <- if (is.null(panel) || is.null(panel_locus) ||
                  !"locus" %in% names(panel)) NULL else
        panel[as.character(panel$locus) == panel_locus, , drop = FALSE]
      if (!is.null(prow) && nrow(prow)) {
        prow <- prow[1L, , drop = FALSE]
        identity <- list(
          assay_id = bundle$assay_id,
          panel_locus = bundle$source$panel_locus,
          index_snp = if (is.null(bundle$locus)) NULL else bundle$locus$index_snp
        )
        for (field in names(identity)) {
          want <- if (field == "index_snp") {
            if (is.null(prow[["index_snp"]])) NULL else
              as.character(prow[["index_snp"]])
          } else as.character(prow$locus)
          got <- if (is.null(identity[[field]])) NULL else
            as.character(identity[[field]])
          same <- !is.null(want) && !is.null(got) && identical(got, want)
          rows[[length(rows) + 1L]] <- sf_run_check_row(
            "marker", "marker_panel_identity", same,
            paste0(path, " ", field, " ", if (is.null(got)) "NA" else got,
                   " vs panel ", if (is.null(want)) "NA" else want)
          )
        }
        for (field in c("AS_ref", "AS_alt", "COM", "AS_ref_tailed",
                        "AS_alt_tailed")) {
          want <- if (is.null(prow[[field]])) NULL else
            as.character(prow[[field]])
          got <- if (is.null(bundle$sequences[[field]])) NULL else
            as.character(bundle$sequences[[field]])
          same <- !is.null(want) && !is.null(got) && identical(got, want)
          rows[[length(rows) + 1L]] <- sf_run_check_row(
            "marker", "marker_panel_sequence", same,
            paste0(path, " ", field, " ", if (is.null(got)) "NA" else got,
                   " vs panel ", if (is.null(want)) "NA" else want)
          )
        }
        # The bundle also copies its design tiers, validation checks and power
        # from that panel row. The panel hash pins the bytes, not the claim, so
        # a bundle that upgrades a rejected design with every hash re-recorded
        # would pass. Compare every copied non-identity field.
        tier_fields <- c("selection_tier", "design_tier", "tier",
                         "design_verdict")
        check_fields <- c(
          "failed_checks", "as_gc", "as_tm", "com_tm", "discrimination",
          "amplicon_ref_bp", "pcr_allele_specific", "pcr_ref_products",
          "pcr_alt_products", "pcr_ref_bp", "pcr_alt_bp",
          "pcr_ref_cross_products", "pcr_alt_cross_products",
          "genome_hits_max", "genome_primers_multihit"
        )
        power_fields <- c("alpha_bonf", "n96_d015", "n96_d020", "n288_d015",
                          "n288_d020")
        for (field in c(tier_fields, check_fields, power_fields)) {
          got <- if (field %in% tier_fields) bundle$source[[field]] else
            if (field %in% check_fields) bundle$checks[[field]] else
              bundle$power[[field]]
          column <- if (field %in% power_fields) paste0("power_", field) else
            field
          want <- if (is.null(prow[[column]])) NULL else
            as.character(prow[[column]])
          same <- same_value(got, want)
          rows[[length(rows) + 1L]] <- sf_run_check_row(
            "marker", "marker_panel_check", same,
            paste0(path, " ", field, " ", norm(got), " vs panel ", norm(want))
          )
        }
      } else {
        rows[[length(rows) + 1L]] <- sf_run_check_row(
          "marker", "marker_panel_identity", FALSE,
          paste0(path, " cites panel row ",
                 if (is.null(panel_locus)) "NA" else panel_locus,
                 " not found")
        )
      }
    }
  }

  # The RO-Crate envelope must repeat the plain manifest hashes exactly.
  crate <- file.path(dirname(run_file), "ro-crate-metadata.json")
  if (file.exists(crate) && exists("sf_rocrate_checks", mode = "function")) {
    rows[[length(rows) + 1L]] <- sf_rocrate_checks(run_file)
  }

  out <- do.call(rbind, rows)
  row.names(out) <- NULL
  if (stop_on_error && any(!out$ok)) {
    broken <- out[!out$ok, , drop = FALSE]
    stop(
      "run chain is broken:\n",
      paste0("  ", broken$stage, "/", broken$check, ": ", broken$detail,
             collapse = "\n"),
      call. = FALSE
    )
  }
  out
}

# I2: RO-Crate 1.1 + W3C PROV-O envelope for one StatFaRmer run.
#
# The plain registry (run.json plus stages/*.json) stays the source of truth.
# This file publishes the same stage records as an RO-Crate, so a standards
# consumer sees typed entities, agents, activities and the explicit
# input -> output graph. `sf_rocrate_checks()` proves that every crate hash
# equals the plain manifest hash; it does not replace the plain manifest.

#' Media type for one artifact
#' @param path File path.
#' @return Character scalar.
sf_rocrate_encoding <- function(path) {
  switch(tolower(tools::file_ext(path)),
    json = "application/json",
    tsv = "text/tab-separated-values",
    csv = "text/csv",
    md = "text/markdown",
    txt = "text/plain",
    "application/octet-stream"
  )
}

#' Identifier-safe slug
#' @param x Character.
#' @return Character scalar without spaces.
sf_rocrate_slug <- function(x) {
  slug <- gsub("[^A-Za-z0-9]+", "-", tolower(as.character(x)))
  gsub("^-|-$", "", slug)
}

#' Write the RO-Crate envelope for a run
#'
#' One `prov:Activity` per stage, one `File`/`prov:Entity` per artifact, one
#' `prov:SoftwareAgent` per tool. Inputs outside the run directory stay
#' content-addressed (`urn:sha256:...`) with `prov:atLocation` naming the
#' published source, so the crate does not pretend to own them.
#'
#' @param run_file Path to `run.json`.
#' @param out Crate path; defaults to `ro-crate-metadata.json` beside the run.
#' @return `out`, invisibly.
sf_rocrate_write <- function(run_file, out = NULL) {
  run <- sf_run_read(run_file)
  root <- run$root
  run_dir <- dirname(normalizePath(run_file, mustWork = TRUE))
  if (is.null(out)) out <- file.path(run_dir, "ro-crate-metadata.json")
  stages <- vapply(run$stages, function(x) x$stage, character(1))
  records <- stats::setNames(lapply(run$stages, function(entry) {
    jsonlite::read_json(file.path(root, entry$file), simplifyVector = FALSE)
  }), stages)
  tools <- stats::setNames(
    lapply(run$stages, function(x) list(
      tool = x$tool, version = x$tool_version
    )), stages
  )

  # id -> file facts. External files become content-addressed urn ids.
  files <- list()
  add_file <- function(path) {
    path <- as.character(path)
    absolute <- if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(root, path)
    rel <- sf_run_rel_path(absolute, run_dir)
    id <- if (grepl("^(/|[A-Za-z]:)", rel)) {
      paste0("urn:sha256:", digest::digest(file = absolute, algo = "sha256"))
    } else {
      rel
    }
    if (is.null(files[[id]]) && file.exists(absolute)) {
      files[[id]] <<- list(
        id = id,
        path = path,
        location = if (grepl("^(/|[A-Za-z]:)", rel)) path else NULL,
        bytes = unname(file.info(absolute)$size),
        sha256 = digest::digest(file = absolute, algo = "sha256"),
        encoding = sf_rocrate_encoding(path)
      )
    }
    id
  }

  used <- stats::setNames(vector("list", length(stages)), stages)
  generated <- list()
  derived <- list()
  for (stage in stages) {
    record <- records[[stage]]
    used[[stage]] <- vapply(record$inputs, function(x) add_file(x$path),
                            character(1))
    for (file in record$outputs) {
      id <- add_file(file$path)
      generated[[id]] <- stage
      derived[[id]] <- used[[stage]]
    }
  }
  add_file(file.path(run_dir, "run.json"))

  graph <- list()
  graph[[length(graph) + 1L]] <- list(
    `@id` = "ro-crate-metadata.json",
    `@type` = "CreativeWork",
    about = list(`@id` = "./"),
    conformsTo = list(`@id` = "https://w3id.org/ro/crate/1.1"),
    description = paste(
      "RO-Crate 1.1 envelope with W3C PROV-O provenance for StatFaRmer run",
      run$run_id, "; the plain manifest is run.json."
    )
  )

  activities <- list()
  agents <- list()
  for (i in seq_along(stages)) {
    stage <- stages[[i]]
    activity_id <- paste0("#activity-", stage)
    agent_id <- paste0("#agent-", sf_rocrate_slug(tools[[stage]]$tool))
    activity <- list(
      `@id` = activity_id,
      `@type` = c("prov:Activity", "CreateAction"),
      name = stage,
      startedAtTime = paste0(run$date, "T00:0", i, ":00Z"),
      endedAtTime = paste0(run$date, "T00:0", i, ":59Z"),
      `prov:used` = lapply(used[[stage]], function(id) list(`@id` = id)),
      `prov:wasAssociatedWith` = list(`@id` = agent_id)
    )
    if (i > 1L) {
      activity$`prov:wasInformedBy` <- list(
        `@id` = paste0("#activity-", stages[[i - 1L]])
      )
    }
    activities[[length(activities) + 1L]] <- activity
    agents[[agent_id]] <- list(
      `@id` = agent_id,
      `@type` = c("prov:SoftwareAgent", "SoftwareApplication"),
      name = tools[[stage]]$tool,
      softwareVersion = tools[[stage]]$version
    )
  }

  entities <- list()
  for (id in names(files)) {
    file <- files[[id]]
    entity <- list(
      `@id` = id,
      `@type` = c("File", "prov:Entity"),
      name = basename(file$path),
      contentSize = file$bytes,
      sha256 = file$sha256,
      encodingFormat = file$encoding
    )
    if (!is.null(file$location)) entity$`prov:atLocation` <- file$location
    if (!is.null(generated[[id]])) {
      entity$`prov:wasGeneratedBy` <- list(
        `@id` = paste0("#activity-", generated[[id]])
      )
    }
    if (length(derived[[id]])) {
      entity$`prov:wasDerivedFrom` <- lapply(
        unique(derived[[id]]), function(x) list(`@id` = x)
      )
    }
    if (id == "run.json") {
      entity$description <-
        "Plain run manifest: the comparison baseline for this crate."
    }
    entities[[length(entities) + 1L]] <- entity
  }

  local_ids <- names(files)[!grepl("^urn:", names(files))]
  graph[[length(graph) + 1L]] <- list(
    `@id` = "./",
    `@type` = "Dataset",
    name = paste("StatFaRmer run", run$run_id),
    description = paste(
      "Phenotype export -> GWAS locus -> Merovingen dossier -> tidymarkers",
      "marker bundle, joined by run_id", run$run_id, "."
    ),
    datePublished = run$date,
    conformsTo = list(
      list(`@id` = "https://w3id.org/ro/crate/1.1"),
      list(`@id` = "https://www.w3.org/TR/prov-o/")
    ),
    author = list(`@id` = "#programme"),
    hasPart = lapply(local_ids, function(id) list(`@id` = id)),
    `prov:wasGeneratedBy` = list(
      `@id` = paste0("#activity-", stages[[length(stages)]])
    )
  )
  graph[[length(graph) + 1L]] <- list(
    `@id` = "#programme",
    `@type` = "Organization",
    name = "CandidateProgramme"
  )
  graph <- c(graph, activities, unname(agents), entities)

  doc <- list(
    `@context` = list(
      "https://w3id.org/ro/crate/1.1/context",
      list(prov = "http://www.w3.org/ns/prov#")
    ),
    `@graph` = graph
  )
  jsonlite::write_json(doc, out, auto_unbox = TRUE, pretty = TRUE)
  invisible(out)
}

#' Hash parity between the RO-Crate and the plain manifest
#'
#' @param run_file Path to `run.json`.
#' @return One-row data frame: `ro-crate/hash_parity`.
sf_rocrate_checks <- function(run_file) {
  run <- sf_run_read(run_file)
  root <- run$root
  run_dir <- dirname(normalizePath(run_file, mustWork = TRUE))
  crate <- file.path(run_dir, "ro-crate-metadata.json")
  if (!file.exists(crate)) {
    return(sf_run_check_row("ro-crate", "file", FALSE,
                            paste("missing", crate)))
  }
  doc <- jsonlite::read_json(crate, simplifyVector = FALSE)
  graph <- doc$`@graph`
  if (!is.list(graph)) {
    return(sf_run_check_row("ro-crate", "graph", FALSE, "no @graph array"))
  }

  plain <- list()
  for (entry in run$stages) {
    record <- jsonlite::read_json(file.path(root, entry$file),
                                  simplifyVector = FALSE)
    for (file in c(record$inputs, record$outputs)) {
      absolute <- if (grepl("^(/|[A-Za-z]:)", file$path)) {
        file$path
      } else {
        file.path(root, file$path)
      }
      rel <- sf_run_rel_path(absolute, run_dir)
      id <- if (grepl("^(/|[A-Za-z]:)", rel)) {
        paste0("urn:sha256:", file$sha256)
      } else {
        rel
      }
      plain[[id]] <- list(sha = file$sha256, bytes = file$bytes)
    }
  }
  plain[["run.json"]] <- list(
    sha = digest::digest(file = run_file, algo = "sha256"),
    bytes = unname(file.info(run_file)$size)
  )

  type_of <- function(node) as.character(unlist(node$`@type`))
  activities <- Filter(function(n) any(type_of(n) == "prov:Activity"), graph)
  entities <- Filter(function(n) !is.null(n$sha256) && !is.null(n$`@id`), graph)
  mismatch <- character()
  for (node in entities) {
    id <- as.character(node$`@id`)
    entry <- plain[[id]]
    if (is.null(entry) ||
        !identical(entry$sha, as.character(node$sha256)) ||
        !identical(as.numeric(entry$bytes), as.numeric(node$contentSize))) {
      mismatch <- c(mismatch, id)
    }
  }
  covered <- vapply(entities, function(n) as.character(n$`@id`), character(1))
  missing <- setdiff(names(plain), covered)
  ok <- !length(mismatch) && !length(missing) &&
    length(activities) == length(run$stages)
  detail <- paste(
    length(entities), "entities,", length(activities), "activities;",
    if (ok) "hash parity with the plain manifest" else
      paste("broken:", paste(c(mismatch, missing), collapse = ", "))
  )
  sf_run_check_row("ro-crate", "hash_parity", ok, detail)
}

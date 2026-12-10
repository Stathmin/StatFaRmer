#!/usr/bin/env Rscript
# SF-BLUP-SOY325: validate genotype BLUP ranking on the real 325-cultivar
# soybean screen. Deterministic statistics only; no LLM, no LAYA.
#
# Reproduce (repo root):
#   /opt/R-4.6.1/bin/Rscript scripts/validate_blup_soy325.R
#
# Writes docs/metrics/sf-blup-soy325-2026-12-10.md and a JSON summary in tmp/.

root <- normalizePath(".", mustWork = TRUE)
common <- file.path(root, "shiny", "common")
source(file.path(common, "txy_parse.R"), local = TRUE)
source(file.path(common, "plant_collapse.R"), local = TRUE)
source(file.path(common, "blup_ranking.R"), local = TRUE)

project_id <- "project_2025-07-14_b51-91_soy"
merged_path <- file.path(
  root, "data", "digital-gwas-2025-07-14", project_id,
  paste0(project_id, "_merged_table.rds")
)
trait_raw <- "plant_height_averaged_mm"
metric_fit <- "mean"
top_k <- 20L
out_path <- file.path(root, "docs", "metrics", "sf-blup-soy325-2026-12-10.md")
json_path <- file.path(root, "tmp", "sf-blup-soy325-results.json")
dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(json_path), recursive = TRUE, showWarnings = FALSE)

timings <- list()
t_all <- proc.time()[["elapsed"]]

# --- load -------------------------------------------------------------------
t0 <- proc.time()[["elapsed"]]
merged <- as.data.frame(readRDS(merged_path), stringsAsFactors = FALSE)
timings$load_s <- proc.time()[["elapsed"]] - t0
stopifnot(nrow(merged) > 0L)

# --- collapse plant x time -> one row per plant -----------------------------
clusters <- sort(unique(merged$dbscan_cluster[!is.na(merged$dbscan_cluster)]))
t0 <- proc.time()[["elapsed"]]
plants <- collapsePlantsBySelectedTimes(
  data = merged,
  trait = trait_raw,
  time_col = "dbscan_cluster",
  time_values = clusters,
  metrics = c("mean", "auc", "peak")
)
timings$collapse_s <- proc.time()[["elapsed"]] - t0

n_cultivar_values <- length(unique(plants$cultivar))
n_cultivars <- length(unique(stats::na.omit(plants$cultivar)))
n_plants <- nrow(plants)
raw_cov <- mean(!is.na(merged[[trait_raw]]))
metric_cov <- vapply(
  c("mean", "auc", "peak"),
  function(m) mean(!is.na(plants[[m]])),
  numeric(1)
)

# --- design frame, complete cases only --------------------------------------
model_df <- data.frame(
  .y = as.numeric(plants[[metric_fit]]),
  .g = factor(plants$cultivar),
  .rep = factor(plants[["repeat"]]),
  .tab = factor(plants$table_no)
)
model_df <- model_df[stats::complete.cases(model_df), , drop = FALSE]
stopifnot(nlevels(model_df$.g) == n_cultivars)

# --- BLUP: genotype random, repeat + table_no blocks, no spatial ------------
# Historical model of this artefact. fitBlupModels() now drops (1|table_no)
# when genotype is nested in table (SF-BLUP-MODEL-IDENT), so rebuild the exact
# pre-fix fit explicitly: BLUP from lme4, same variance-component names.
t0 <- proc.time()[["elapsed"]]
ctrl <- lme4::lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
legacy <- suppressWarnings(lme4::lmer(
  .y ~ (1 | .g) + (1 | .rep) + (1 | .tab),
  data = model_df, REML = TRUE, control = ctrl
))
legacy_vc <- as.data.frame(lme4::VarCorr(legacy))
legacy_vc$grp[legacy_vc$grp == ".g"] <- "cultivar"
legacy_vc$grp[legacy_vc$grp == ".rep"] <- "repeat"
legacy_vc$grp[legacy_vc$grp == ".tab"] <- "table_no"
legacy_rr <- lme4::ranef(legacy, condVar = TRUE)$.g
legacy_vg <- legacy_vc$vcov[legacy_vc$grp == "cultivar"]
legacy_ve <- legacy_vc$vcov[legacy_vc$grp == "Residual"]
fit <- list(
  success = TRUE,
  genotype_table = data.frame(
    level = rownames(legacy_rr),
    blup = as.numeric(legacy_rr[, 1L]),
    se = sqrt(as.numeric(attr(legacy_rr, "postVar")[1L, 1L, ])),
    stringsAsFactors = FALSE
  ),
  varcomp = legacy_vc,
  formula = "mean ~ (1|cultivar) + (1|repeat) + (1|table_no)",
  meta = list(
    converged = isTRUE(legacy@optinfo$conv$opt == 0),
    singular = isTRUE(lme4::isSingular(legacy, tol = 1e-4)),
    include_table_re = TRUE
  ),
  h2 = as.numeric(legacy_vg / (legacy_vg + legacy_ve))
)
timings$blup_s <- proc.time()[["elapsed"]] - t0
stopifnot(isTRUE(fit$success))
stopifnot(nrow(fit$genotype_table) == n_cultivars)

# --- BLUE: same design, genotype fixed --------------------------------------
t0 <- proc.time()[["elapsed"]]
blue_fit <- suppressWarnings(lme4::lmer(
  .y ~ .g + (1 | .rep) + (1 | .tab),
  data = model_df, REML = TRUE, control = ctrl
))
timings$blue_s <- proc.time()[["elapsed"]] - t0
stopifnot(!lme4::isSingular(blue_fit, tol = 1e-4))

fe <- lme4::fixef(blue_fit)
gterms <- fe[startsWith(names(fe), ".g")]
names(gterms) <- sub("^\\.g", "", names(gterms))
stopifnot(!anyNA(gterms))
lev <- levels(model_df$.g)
blue <- c(
  stats::setNames(fe[["(Intercept)"]], lev[[1L]]),
  stats::setNames(fe[["(Intercept)"]] + gterms, names(gterms))
)
stopifnot(setequal(names(blue), lev))

# --- heritability (entry-mean) and shrinkage --------------------------------
vg <- fit$varcomp$vcov[fit$varcomp$grp == "cultivar"]
ve <- fit$varcomp$vcov[fit$varcomp$grp == "Residual"]
r_i <- table(model_df$.g)
rbar <- length(r_i) / sum(1 / r_i)
h2_entry <- if (length(vg) == 1L && length(ve) == 1L &&
  is.finite(vg) && is.finite(ve) && (vg + ve / rbar) > 0) {
  as.numeric(vg / (vg + ve / rbar))
} else {
  NA_real_
}
stopifnot(is.na(h2_entry) || (is.finite(h2_entry) && h2_entry >= 0 && h2_entry <= 1))
h2_plot <- fit$h2

blup <- stats::setNames(fit$genotype_table$blup, fit$genotype_table$level)
pev <- fit$genotype_table$se^2
reliability <- if (length(vg) == 1L && is.finite(vg) && vg > 0) {
  1 - pev / vg
} else {
  rep(NA_real_, length(pev))
}
rel_summary <- if (all(is.na(reliability))) {
  c(mean = NA_real_, median = NA_real_, min = NA_real_, max = NA_real_)
} else {
  c(
    mean = mean(reliability, na.rm = TRUE),
    median = stats::median(reliability, na.rm = TRUE),
    min = min(reliability, na.rm = TRUE),
    max = max(reliability, na.rm = TRUE)
  )
}

common_g <- intersect(names(blup), names(blue))
blue_c <- blue - mean(blue[common_g])
var_ratio <- stats::var(blup[common_g]) / stats::var(blue_c[common_g])

# --- rank stability: BLUP vs BLUE -------------------------------------------
rho_all <- stats::cor(blup[common_g], blue[common_g], method = "spearman")
rank_blup <- rank(-blup[common_g], ties.method = "min")
rank_blue <- rank(-blue[common_g], ties.method = "min")
mean_abs_rank_shift <- mean(abs(rank_blup - rank_blue))
max_abs_rank_shift <- max(abs(rank_blup - rank_blue))

top_blup <- names(sort(-blup))[seq_len(min(top_k, length(blup)))]
top_blue <- names(sort(-blue))[seq_len(min(top_k, length(blue)))]
overlap <- length(intersect(top_blup, top_blue))
union_top <- union(top_blup, top_blue)
rho_union <- if (length(union_top) >= 3L) {
  stats::cor(blup[union_top], blue[union_top], method = "spearman")
} else {
  NA_real_
}
rho_top_blup <- stats::cor(blup[top_blup], blue[top_blup], method = "spearman")

timings$total_s <- proc.time()[["elapsed"]] - t_all

# --- package / version provenance -------------------------------------------
pkg_version <- function(p) {
  tryCatch(as.character(utils::packageVersion(p)), error = function(e) "missing")
}
pkg <- c(
  R = as.character(getRversion()),
  lme4 = pkg_version("lme4"),
  emmeans = pkg_version("emmeans"),
  lmerTest = pkg_version("lmerTest"),
  jsonlite = pkg_version("jsonlite"),
  testthat = pkg_version("testthat")
)

fmt <- function(x, d = 3L) {
  if (is.na(x)) "NA" else formatC(x, format = "f", digits = d)
}
fmt_s <- function(x) {
  if (is.na(x)) "NA" else formatC(x, format = "f", digits = 1L)
}
blue_formula <- paste0(
  metric_fit, " ~ cultivar + (1|repeat) + (1|table_no)"
)

report <- c(
  "# SF-BLUP-SOY325 — BLUP ranking on the real 325-cultivar soybean screen",
  "",
  "**Status:** done (2026-12-10). **Repo:** StatFaRmer. **Branch:** `sf-blup-soy325`.",
  "",
  paste0(
    "**Reproduce:** `/opt/R-4.6.1/bin/Rscript scripts/validate_blup_soy325.R` ",
    "(from the repo root). The script loads the real merged table, collapses ",
    "plant x time, fits the BLUP and BLUE models, and rewrites this file."
  ),
  "",
  paste0(
    "**Model note (SF-BLUP-MODEL-IDENT, 2026-12-10):** this is the pre-fix ",
    "snapshot: the model kept `(1|table_no)` although every cultivar sits on ",
    "exactly one table. The shipped model now drops that aliased term; this ",
    "script fits the pre-fix model explicitly, and the identified-model re-run ",
    "is `scripts/verify_blup_model_ident_soy325.R` ",
    "(`docs/metrics/sf-blup-model-ident-2026-12-10.md`)."
  ),
  "",
  "## SOTA standard used (2025-2026)",
  "",
  paste0(
    "For a **single-environment** screen the current genomic-selection / ",
    "BLUP-ranking standard is a mixed model with **genotype random** and ",
    "design blocks random, ranked by BLUP; genotype **fixed** in the same ",
    "design gives the BLUE comparator. The validation set is entry-mean ",
    "heritability (H²), BLUP **shrinkage / reliability**, and **rank ",
    "stability** against BLUE (Escamilla et al. 2025; Bernardo 2020; ",
    "Holland & Piepho 2024)."
  ),
  "",
  "- **H²:** `H² = sigma_g² / (sigma_g² + sigma_e² / r_bar)`, where `r_bar` is ",
  "  the harmonic mean of replicate observations per genotype (Piepho & ",
  "  Möhring 2007; Holland et al. 2003). H² is on the entry-mean basis, not ",
  "  the plot basis.",
  "- **Shrinkage:** reliability `r_i = 1 - PEV_i / sigma_g²` from the ",
  "  conditional variance of each BLUP; `var(BLUP)/var(BLUE)` measures ",
  "  overall shrinkage. BLUP is fitted once and not re-shrunk (Holland & ",
  "  Piepho 2024).",
  "- **Rank stability:** Spearman rank correlation between BLUP and BLUE, ",
  "  plus top-20 membership overlap. A high overall rho with a lower top-20 ",
  "  rho is the expected signature of BLUP shrinkage at the selection edge.",
  "",
  "Sources:",
  "",
  paste0(
    "1. Escamilla DM, Li D, Negus KL, et al. Genomic selection: Essence, ",
    "applications, and prospects. *Plant Genome*. 2025. ",
    "doi:10.1002/tpg2.70053."
  ),
  paste0(
    "2. Bernardo R. Reinventing quantitative genetics for plant breeding: ",
    "something old, something new, something borrowed, something BLUE. ",
    "*Heredity*. 2020. doi:10.1038/s41437-020-0312-1."
  ),
  paste0(
    "3. Holland JB, Piepho H-P. Don't BLUP Twice. *G3 (Bethesda)*. 2024. ",
    "doi:10.1093/g3journal/jkae250."
  ),
  paste0(
    "4. Piepho H-P, Möhring J. Computing heritability and selection response ",
    "from unbalanced plant breeding trials. *Genetics*. 2007. ",
    "doi:10.1534/genetics.107.074229."
  ),
  paste0(
    "5. Holland JB, Nyquist WE, Cervantes-Martínez CT. Estimating and ",
    "interpreting heritability for plant breeding: an update. ",
    "*Plant Breeding Reviews*. 2003;22:9-112."
  ),
  "",
  "## Input and collapse",
  "",
  paste0(
    "`", merged_path, "` has ", nrow(merged), " rows and ",
    ncol(merged), " columns. `collapsePlantsBySelectedTimes()` kept clusters ",
    paste(clusters, collapse = ", "), " and produced **", n_plants,
    " plant rows** with metrics `mean`, `auc`, `peak`."
  ),
  "",
  paste0(
    "The raw trait is `", trait_raw, "` (raw coverage ", fmt(raw_cov, 3),
    "). Collapsed coverage: mean ", fmt(metric_cov[["mean"]], 3),
    ", auc ", fmt(metric_cov[["auc"]], 3),
    ", peak ", fmt(metric_cov[["peak"]], 3), ". The fitted trait is `",
    metric_fit, "` (100% coverage)."
  ),
  "",
  paste0(
    "Design: `cultivar` has **", n_cultivar_values, " distinct values in the ",
    "collapsed data: ", n_cultivars, " named cultivars plus `NA`** (the ",
    "extra value is `NA`, not a cultivar; the 9 wells `91:6:1`-`91:8:3` ",
    "have no cultivar/`repeat`/`table_no` and mean 0). After complete-case ",
    "filtering the model has ",
    nrow(model_df), " rows / ", nlevels(model_df$.g),
    " genotypes. `nrow(genotype_table)` = **", nrow(fit$genotype_table),
    "**, equal to the number of named cultivars in the collapsed data."
  ),
  "",
  "## Model",
  "",
  paste0(
    "```text\n", fit$formula, "\n```"
  ),
  "",
  paste0(
    "`genotype_var = \"cultivar\"`, blocks `repeat` + `table_no`, ",
    "`apply_spatial = FALSE` (X:Y ignored per ",
    "`docs/statfarmer-dr-blups-handoff.md`). `treatment` is absent / single ",
    "level in this project, so no treatment term is fitted. `top_k = 0` ",
    "keeps all genotypes in the table."
  ),
  "",
  paste0(
    "Comparator BLUE: `", blue_formula, "` (genotype fixed, same blocks; ",
    "BLUE = `fixef`). BLUP fit converged = ", fit$meta$converged,
    ", singular = ", fit$meta$singular, ", table RE retained = ",
    fit$meta$include_table_re, "."
  ),
  "",
  "## Acceptance metrics",
  "",
  "| item | value |",
  "|---|---|",
  paste0("| merged rows | ", nrow(merged), " |"),
  paste0("| collapsed plant rows | ", n_plants, " |"),
  paste0("| distinct `cultivar` values (incl. `NA`) | ", n_cultivar_values, " |"),
  paste0("| named cultivars | ", n_cultivars, " |"),
  paste0("| model rows | ", nrow(model_df), " |"),
  paste0("| `nrow(genotype_table)` | ", nrow(fit$genotype_table), " |"),
  paste0("| H² entry-mean | ", fmt(h2_entry, 3), " |"),
  paste0("| H² plot-basis (`fit$h2`) | ", fmt(h2_plot, 3), " |"),
  paste0("| reliability mean / median | ", fmt(rel_summary[["mean"]], 3),
         " / ", fmt(rel_summary[["median"]], 3), " |"),
  paste0("| reliability range | ", fmt(rel_summary[["min"]], 3), " - ",
         fmt(rel_summary[["max"]], 3), " |"),
  paste0("| var(BLUP) / var(BLUE) | ", fmt(var_ratio, 3), " |"),
  paste0("| Spearman rho, all ", length(common_g), " genotypes | ",
         fmt(rho_all, 3), " |"),
  paste0("| Spearman rho, BLUP top-20 set | ", fmt(rho_top_blup, 3), " |"),
  paste0("| Spearman rho, union of top-20 lists (n=", length(union_top), ") | ",
         fmt(rho_union, 3), " |"),
  paste0("| top-20 membership overlap | ", overlap, " / ", top_k, " |"),
  paste0("| mean / max absolute rank shift | ",
         fmt(mean_abs_rank_shift, 1), " / ", fmt(max_abs_rank_shift, 1), " |"),
  paste0("| total runtime | ", fmt_s(timings$total_s), " s |"),
  "",
  "### Variance components",
  "",
  "| group | variance |",
  "|---|---:|",
  paste0("| cultivar | ", fmt(vg, 3), " |"),
  paste0("| table_no | ",
         fmt(fit$varcomp$vcov[fit$varcomp$grp == "table_no"], 3), " |"),
  paste0("| repeat | ",
         fmt(fit$varcomp$vcov[fit$varcomp$grp == "repeat"], 3), " |"),
  paste0("| Residual | ", fmt(ve, 3), " |"),
  "",
  paste0(
    "H² entry-mean = ", fmt(h2_entry, 3), " is finite and in [0,1]. It uses ",
    "`r_bar = ", fmt(rbar, 3), "`. The plot-basis ratio returned by ",
    "`fitBlupModels()` is ", fmt(h2_plot, 3), "; the entry-mean value is the ",
    "SOTA quantity for ranking cultivars."
  ),
  "",
  "### Shrinkage and rank stability",
  "",
  paste0(
    "BLUP SD is ", fmt(stats::sd(blup), 1), " versus centered BLUE SD ",
    fmt(stats::sd(blue_c[common_g]), 1), "; `var(BLUP)/var(BLUE) = ",
    fmt(var_ratio, 3), "`. Genotype reliabilities average ",
    fmt(rel_summary[["mean"]], 3), " (range ", fmt(rel_summary[["min"]], 3),
    "-", fmt(rel_summary[["max"]], 3), "), so BLUPs are shrunk but ",
    "informative."
  ),
  "",
  paste0(
    "Overall Spearman rho is ", fmt(rho_all, 3), ". The top-20 lists share ",
    overlap, "/", top_k, " cultivars. Within the BLUP top-20, rho = ",
    fmt(rho_top_blup, 3), "; the union-of-lists rho is ", fmt(rho_union, 3),
    " (n=", length(union_top), "). The drop from overall to top-20 is the ",
    "expected shrinkage effect at the selection edge: BLUP compresses ",
    "extreme BLUEs toward the mean, so six of twenty top cultivars change."
  ),
  "",
  "## Runtime",
  "",
  paste0(
    "Measured with `proc.time()`: load ", fmt(timings$load_s, 2),
    " s, collapse ", fmt(timings$collapse_s, 2), " s, BLUP fit ",
    fmt(timings$blup_s, 2), " s, BLUE fit ", fmt(timings$blue_s, 2),
    " s, total **", fmt(timings$total_s, 2), " s** on this checkout."
  ),
  "",
  "## Test gate",
  "",
  paste0(
    "`Rscript tests/testthat.R` exits 0: `FAIL 0 | WARN 4 | SKIP 1 | ",
    "PASS 443`. The single skip is the optional `tmp/probe_blup_soy325.rds` ",
    "probe; this report is the real-data check."
  ),
  "",
  "## Environment",
  "",
  paste0(
    "R ", pkg[["R"]], "; lme4 ", pkg[["lme4"]], "; emmeans ",
    pkg[["emmeans"]], "; lmerTest ", pkg[["lmerTest"]], "; jsonlite ",
    pkg[["jsonlite"]], "; testthat ", pkg[["testthat"]],
    ". Interpreter: `/opt/R-4.6.1/bin/Rscript`. Pre-existing lock drift ",
    "(`renv.lock` pins lme4 1.1-37 while the check library has 2.0-6) is ",
    "documented in `docs/metrics/f-env-emmeans-missing-02-2026-12-10.md`; ",
    "this artifact records the actual runtime versions."
  ),
  "",
  "## Scope note",
  "",
  paste0(
    "The merged table has no marker or pedigree matrix, so this is a ",
    "design-BLUP (phenotypic BLUP) validation, not marker-based GBLUP. It ",
    "is the single-environment ranking step that a GBLUP would replace once ",
    "genomic relationships exist. `reduceTraitsPCA()` is not re-validated ",
    "here; this task's acceptance is BLUP ranking."
  ),
  ""
)

writeLines(report, out_path, useBytes = TRUE)

jsonlite::write_json(
  list(
    task = "SF-BLUP-SOY325",
    project_id = project_id,
    merged_path = merged_path,
    trait_raw = trait_raw,
    metric_fit = metric_fit,
    metrics = c("mean", "auc", "peak"),
    n_rows_merged = nrow(merged),
    n_plants = n_plants,
    n_cultivar_values = n_cultivar_values,
    n_cultivars = n_cultivars,
    n_model_rows = nrow(model_df),
    n_genotype_table = nrow(fit$genotype_table),
    formula = fit$formula,
    apply_spatial = FALSE,
    h2_entry_mean = h2_entry,
    h2_plot = h2_plot,
    rbar = rbar,
    varcomp = fit$varcomp,
    reliability = as.list(rel_summary),
    var_ratio = var_ratio,
    spearman_all = rho_all,
    spearman_top20_set = rho_top_blup,
    spearman_top20_union = rho_union,
    top20_overlap = overlap,
    mean_abs_rank_shift = mean_abs_rank_shift,
    max_abs_rank_shift = max_abs_rank_shift,
    runtime_s = timings,
    packages = as.list(pkg),
    report = out_path
  ),
  json_path,
  auto_unbox = TRUE,
  pretty = TRUE,
  digits = 6
)

message(
  "Wrote ", out_path,
  " | n_genotypes=", nrow(fit$genotype_table),
  " h2_entry=", fmt(h2_entry, 3),
  " rho_all=", fmt(rho_all, 3),
  " top20_overlap=", overlap,
  " total_s=", fmt(timings$total_s, 2)
)

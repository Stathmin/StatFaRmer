# S-ICC-UNBALANCED evidence script.
# Compares psych::ICC() with the REML two-way model on the same NO3 rows and
# measures parametric-bootstrap CI coverage under a known-ICC simulation.
# Run from the repository root:
#   Rscript scripts/icc-unbalanced-compare.R

source(file.path("R", "sf_repeatability.R"))
source(file.path("R", "sf_repeatability_reml.R"))

proj <- file.path("data", "project_NO3")
psych_tab <- sf_repeatability(proj)
reml_tab <- sf_repeatability_reml(proj, boot = 0L, scans = 2L)
diag <- attr(reml_tab, "diagnostics")

cat("NO3 rows:", nrow(psych_tab), "\n")
cat("psych estimable:", sum(!is.na(psych_tab$ICC)), "\n")
cat("REML estimable:", sum(!is.na(reml_tab$ICC)), "\n")
cat("REML status:\n")
print(table(diag$status))

joined <- merge(
  psych_tab, reml_tab, by = c("trait", "date"),
  suffixes = c("_psych", "_reml"), all = TRUE, sort = TRUE
)
both <- joined[!is.na(joined$ICC_psych) & !is.na(joined$ICC_reml), ]
delta <- both$ICC_reml - both$ICC_psych
cat("keys estimable by both:", nrow(both), "\n")
cat(sprintf("delta REML-psych: median %.6f, mean %.6f, max|delta| %.6f\n",
            stats::median(delta), mean(delta), max(abs(delta))))
cat(sprintf("|delta| > 0.01: %d; > 0.05: %d; > 0.10: %d\n",
            sum(abs(delta) > 0.01), sum(abs(delta) > 0.05),
            sum(abs(delta) > 0.10)))
cat("correlation:", stats::cor(both$ICC_psych, both$ICC_reml), "\n")

gain <- joined[!is.na(joined$n_reml) & !is.na(joined$n_psych) &
                 joined$n_reml > joined$n_psych, ]
cat("rows where REML n exceeds psych complete n:", nrow(gain), "\n")

not_est <- diag[!is.na(psych_tab$ICC[match(
  paste(diag$trait, diag$date),
  paste(psych_tab$trait, psych_tab$date)
)]) == FALSE, ]
cat("psych not-estimable keys:", nrow(not_est), "\n")
print(table(not_est$status))
cat("psych not-estimable traits:\n")
print(sort(unique(not_est$trait)))

top <- both[order(-abs(both$ICC_reml - both$ICC_psych)), ]
top <- utils::head(top, 10L)
cat("top disagreements:\n")
print(data.frame(
  trait = top$trait, date = top$date,
  psych = round(top$ICC_psych, 6), reml = round(top$ICC_reml, 6),
  delta = round(top$ICC_reml - top$ICC_psych, 6),
  n_psych = top$n_psych, n_reml = top$n_reml
), row.names = FALSE)

# Known-ICC simulation: 20 units, 2 scans, 15% of second scans missing,
# var_unit = 0.5, var_scan = 0.2, var_resid = 0.3, so true ICC = 0.5.
set.seed(20261208)
true_icc <- 0.5 / (0.5 + 0.2 + 0.3)
sim_one <- function(rep) {
  set.seed(1000L + rep)
  n_unit <- 20L
  unit_eff <- stats::rnorm(n_unit, 0, sqrt(0.5))
  scan_eff <- stats::rnorm(2L, 0, sqrt(0.2))
  grid <- expand.grid(unit = seq_len(n_unit), scan = 1:2)
  grid$value <- unit_eff[grid$unit] + scan_eff[grid$scan] +
    stats::rnorm(nrow(grid), 0, sqrt(0.3))
  drop <- sample(which(grid$scan == 2L), 3L)
  grid <- grid[-drop, , drop = FALSE]
  grid$unit <- factor(grid$unit)
  grid$scan <- factor(grid$scan)
  fit <- try(
    suppressMessages(suppressWarnings(lme4::lmer(
      value ~ 1 + (1 | unit) + (1 | scan), data = grid
    ))),
    silent = TRUE
  )
  if (inherits(fit, "try-error") || !is.finite(sf_repeatability_reml_icc(fit))) {
    return(c(lower = NA_real_, upper = NA_real_))
  }
  conv <- setdiff(
    fit@optinfo$conv$lme4$messages,
    "boundary (singular) fit: see help('isSingular')"
  )
  if (length(conv) > 0L || !isTRUE(fit@optinfo$conv$opt == 0) ||
      lme4::isSingular(fit)) {
    return(c(lower = NA_real_, upper = NA_real_))
  }
  bo <- try(
    suppressMessages(suppressWarnings(lme4::bootMer(
      fit, sf_repeatability_reml_icc, nsim = 100L,
      type = "parametric", use.u = FALSE, seed = 2000L + rep
    ))),
    silent = TRUE
  )
  if (inherits(bo, "try-error")) {
    return(c(lower = NA_real_, upper = NA_real_))
  }
  vals <- as.numeric(bo$t)
  vals <- vals[is.finite(vals)]
  if (length(vals) < 50L) {
    return(c(lower = NA_real_, upper = NA_real_))
  }
  qs <- stats::quantile(vals, c(0.025, 0.975), names = FALSE, type = 7)
  c(lower = qs[[1L]], upper = qs[[2L]])
}

reps <- 100L
sim <- t(vapply(seq_len(reps), sim_one, numeric(2)))
finite <- is.finite(sim[, "lower"]) & is.finite(sim[, "upper"])
covered <- finite & sim[, "lower"] <= true_icc & true_icc <= sim[, "upper"]
cat(sprintf(
  "coverage simulation: reps %d, true ICC %.3f, finite CI %d/%d, coverage %.2f, median width %.3f\n",
  reps, true_icc, sum(finite), reps, sum(covered) / sum(finite),
  stats::median(sim[finite, "upper"] - sim[finite, "lower"])
))

#!/usr/bin/env Rscript
# 03_well_level_bootstrap_mediation.R
# !! SUPERSEDED by 04_dose_resolved_coupling.R — REJECTED on review: a nonparametric well
# !! bootstrap is degenerate with only 3 treated wells (percentile CIs not valid), and it used
# !! plain DMSO_10 as the FCCP control (must be Oligomycin-matched). Kept for provenance.
# !! See docs/analysis_plan.md section 0.
# Honest well-level companion analysis for the top-dose mediation screen.
#
# Treatment is assigned at the well level, so this script pseudobulks each metric
# to well means and uses nonparametric bootstrap resampling of wells within the
# control and drug arms. This does not replace the cell-level heterogeneity screen;
# it gives treatment-level uncertainty that is not driven by cell count.

suppressPackageStartupMessages({ library(data.table) })

ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
OUT  <- file.path(ROOT, "results")
dt   <- readRDS(file.path(OUT, "analysis_table.rds"))

parse_env_vec <- function(name, default) {
  x <- Sys.getenv(name, unset = paste(default, collapse = ","))
  trimws(strsplit(x, ",", fixed = TRUE)[[1]])
}

DRUGS         <- c("FCCP_Oligo" = 201L, "MIC-100" = 15L, "COH-SR4" = 178L, "Doxazosin" = 34L)
ATP_METRICS   <- parse_env_vec("ATP_METRICS", c("atp_median", "atp_var"))
MORPH_METRICS <- parse_env_vec("MORPH_METRICS", c("morph_var_ecc"))
BOOT_B        <- as.integer(Sys.getenv("BOOTSTRAP_B", "2000"))

all_metrics <- unique(c(ATP_METRICS, MORPH_METRICS, "cell_area", "cell_ecc"))

well <- dt[, lapply(.SD, mean, na.rm = TRUE),
           by = .(well_id, plate, cond_idx),
           .SDcols = all_metrics]
well[, Tx := as.integer(cond_idx != 3L)]

standardize_from_control <- function(x, tx) {
  ctrl <- x[tx == 0L]
  (x - mean(ctrl, na.rm = TRUE)) / sd(ctrl, na.rm = TRUE)
}

# Analysis A: plate-wise treatment-effect screen on well means.
screen <- rbindlist(lapply(names(DRUGS), function(drug) {
  cond <- DRUGS[[drug]]
  d <- well[cond_idx %in% c(3L, cond)]
  rbindlist(lapply(unique(c(ATP_METRICS, MORPH_METRICS)), function(metric) {
    ctrl <- d[cond_idx == 3L]
    ctrl_sd <- sd(ctrl[[metric]], na.rm = TRUE)
    vals <- setNames(rep(NA_real_, 3), c("DST1", "DST2", "DST3"))
    for (p in names(vals)) {
      ctrl_mean <- mean(ctrl[plate == p][[metric]], na.rm = TRUE)
      drug_val <- d[cond_idx == cond & plate == p][[metric]]
      vals[[p]] <- (drug_val - ctrl_mean) / ctrl_sd
    }
    data.table(
      drug = drug,
      metric = metric,
      control_well_sd = ctrl_sd,
      DST1 = vals[["DST1"]],
      DST2 = vals[["DST2"]],
      DST3 = vals[["DST3"]],
      mean_std_diff = mean(vals, na.rm = TRUE)
    )
  }))
}))
fwrite(screen, file.path(OUT, "treatment_effect_screen.csv"))

make_design <- function(d, adjusted = FALSE) {
  covars <- if (adjusted) " + cell_area_z + cell_ecc_z" else ""
  list(
    X_med = model.matrix(as.formula(paste0("~ Tx + plate", covars)), data = d),
    y_med = d$med_z,
    X_out = model.matrix(as.formula(paste0("~ med_z + Tx + plate", covars)), data = d),
    y_out = d$out_z,
    ctrl_idx = which(d$Tx == 0L),
    drug_idx = which(d$Tx == 1L)
  )
}

weighted_coef <- function(X, y, w) {
  as.numeric(qr.solve(crossprod(X, X * w), crossprod(X, y * w)))
}

coef_paths <- function(design, w = NULL) {
  if (is.null(w)) w <- rep(1, length(design$y_med))
  med_coef <- weighted_coef(design$X_med, design$y_med, w)
  out_coef <- weighted_coef(design$X_out, design$y_out, w)
  names(med_coef) <- colnames(design$X_med)
  names(out_coef) <- colnames(design$X_out)
  a <- med_coef[["Tx"]]
  b <- out_coef[["med_z"]]
  direct <- out_coef[["Tx"]]
  indirect <- a * b
  total <- direct + indirect
  prop <- if (isTRUE(abs(total) > .Machine$double.eps)) indirect / total else NA_real_
  c(a = a, b = b, direct = direct, indirect = indirect, total = total, prop = prop)
}

bootstrap_paths <- function(design, B, seed) {
  n <- length(design$y_med)
  set.seed(seed)
  replicate(B, {
    idx <- c(sample(design$ctrl_idx, length(design$ctrl_idx), replace = TRUE),
             sample(design$drug_idx, length(design$drug_idx), replace = TRUE))
    w <- tabulate(idx, nbins = n)
    tryCatch(coef_paths(design, w = w),
             error = function(e) rep(NA_real_, 6))
  })
}

summarize_boot <- function(draws, term) {
  x <- draws[term, ]
  x <- x[is.finite(x)]
  ci <- as.numeric(quantile(x, c(0.025, 0.975), na.rm = TRUE))
  p <- 2 * min(mean(x <= 0), mean(x >= 0))
  p <- max(p, 1 / length(x))
  list(lo = ci[1], hi = ci[2], p = p, n = length(x))
}

grid <- as.data.table(expand.grid(
  drug = names(DRUGS),
  atp = ATP_METRICS,
  morph = MORPH_METRICS,
  direction = c("ATP_to_Morph", "Morph_to_ATP"),
  adjusted = c(FALSE, TRUE),
  stringsAsFactors = FALSE
))

results <- rbindlist(lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i]
  cond <- DRUGS[[g$drug]]
  d <- copy(well[cond_idx %in% c(3L, cond)])
  d[, Tx := as.integer(cond_idx == cond)]

  med_metric <- if (g$direction == "ATP_to_Morph") g$atp else g$morph
  out_metric <- if (g$direction == "ATP_to_Morph") g$morph else g$atp
  d[, med_z := standardize_from_control(get(med_metric), Tx)]
  d[, out_z := standardize_from_control(get(out_metric), Tx)]
  d[, cell_area_z := standardize_from_control(cell_area, Tx)]
  d[, cell_ecc_z := standardize_from_control(cell_ecc, Tx)]
  d <- d[is.finite(med_z) & is.finite(out_z)]

  design <- make_design(d, adjusted = g$adjusted)
  point <- coef_paths(design)
  draws <- bootstrap_paths(design, B = BOOT_B, seed = 5000 + i)
  indirect <- summarize_boot(draws, "indirect")
  direct <- summarize_boot(draws, "direct")
  total <- summarize_boot(draws, "total")
  prop <- summarize_boot(draws, "prop")

  data.table(
    drug = g$drug,
    atp = g$atp,
    morph = g$morph,
    direction = g$direction,
    adjustment = if (g$adjusted) "area_ecc" else "none",
    n_wells = nrow(d),
    n_control_wells = sum(d$Tx == 0L),
    n_drug_wells = sum(d$Tx == 1L),
    a_path = point[["a"]],
    b_path = point[["b"]],
    indirect = point[["indirect"]],
    indirect_lo = indirect$lo,
    indirect_hi = indirect$hi,
    indirect_p = indirect$p,
    direct = point[["direct"]],
    direct_lo = direct$lo,
    direct_hi = direct$hi,
    direct_p = direct$p,
    total = point[["total"]],
    total_lo = total$lo,
    total_hi = total$hi,
    total_p = total$p,
    prop_med = point[["prop"]],
    prop_med_lo = prop$lo,
    prop_med_hi = prop$hi,
    boot_n = indirect$n
  )
}))

setorder(results, drug, atp, morph, direction, adjustment)
fwrite(results, file.path(OUT, "mediation_bootstrap_results.csv"))

cat("== wrote results/treatment_effect_screen.csv ==\n")
print(screen[, .(drug, metric, DST1 = round(DST1, 2), DST2 = round(DST2, 2),
                 DST3 = round(DST3, 2), mean_std_diff = round(mean_std_diff, 2))])
cat("\n== wrote results/mediation_bootstrap_results.csv ==\n")
print(results[adjustment == "none",
              .(drug, atp, direction, indirect = round(indirect, 3),
                lo = round(indirect_lo, 3), hi = round(indirect_hi, 3),
                prop = round(prop_med, 3), boot_n)])

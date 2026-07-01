#!/usr/bin/env Rscript
# exp_03_models.R
# Descriptive diagnostic models on the standardized level effect-space:
#   (A) common through-origin slope   ecc_sd ~ 0 + a_sd
#   (B) free-intercept association    ecc_sd ~ a_sd
#   (C) per compound-window local slope (through-origin, within window)
#   (D) Pearson + Spearman across dose points
#   (E) ratio spread (ecc_sd / a_sd) only where |a_sd| passes a safe-denominator gate
# The dashed through-origin line is a DESCRIPTIVE diagnostic for a shared proportional
# relationship - it does NOT establish causal mediation or direction.
suppressPackageStartupMessages({ library(data.table) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_exp_common.R"))

lvl <- fread(file.path(EXP_OUT, "expanded_effect_space_level_vs_DMSO_standardized.csv"))
# dose-ordered trajectory points: aggregate across plates -> one point per (window, dose)
pts <- lvl[, .(a_sd = mean(a_sd, na.rm = TRUE), ecc_sd = mean(ecc_sd, na.rm = TRUE),
               retention_mean = mean(retention_mean, na.rm = TRUE), n_wells = sum(n_wells), n_cells = sum(n_cells)),
           by = .(blind_compound_id, window_label, window_type, dose_uM)]

fit_block <- function(d, label) {
  d <- d[is.finite(a_sd) & is.finite(ecc_sd)]
  n <- nrow(d)
  out <- data.table(dataset = label, n_points = n,
                    through_origin_slope = NA_real_, through_origin_se = NA_real_, through_origin_p = NA_real_,
                    through_origin_r2_uncentered = NA_real_, through_origin_r2 = NA_real_,
                    free_intercept = NA_real_, free_slope = NA_real_, free_slope_p = NA_real_,
                    pearson = NA_real_, spearman = NA_real_)
  if (n >= 3L && sd(d$a_sd) > 0) {
    f0 <- lm(ecc_sd ~ 0 + a_sd, data = d); s0 <- summary(f0)
    out$through_origin_slope <- coef(f0)[["a_sd"]]; out$through_origin_se <- s0$coefficients["a_sd","Std. Error"]
    out$through_origin_p <- s0$coefficients["a_sd","Pr(>|t|)"]
    # s0$r.squared is R's UNCENTERED no-intercept R^2 (inflated by distance from the origin; NOT a
    # goodness-of-fit). Keep it, but ALSO report the honest MEAN-CENTERED R^2 (can be negative) as
    # `through_origin_r2`, so downstream prose reports a real fit metric rather than the inflated one.
    out$through_origin_r2_uncentered <- s0$r.squared
    ss_res <- sum((d$ecc_sd - coef(f0)[["a_sd"]] * d$a_sd)^2)
    ss_tot <- sum((d$ecc_sd - mean(d$ecc_sd))^2)
    out$through_origin_r2 <- if (ss_tot > 0) 1 - ss_res / ss_tot else NA_real_
    f1 <- lm(ecc_sd ~ a_sd, data = d); s1 <- summary(f1)
    out$free_intercept <- coef(f1)[["(Intercept)"]]; out$free_slope <- coef(f1)[["a_sd"]]
    out$free_slope_p <- if ("a_sd" %in% rownames(s1$coefficients)) s1$coefficients["a_sd","Pr(>|t|)"] else NA_real_
    out$pearson <- suppressWarnings(cor(d$a_sd, d$ecc_sd, method = "pearson"))
    out$spearman <- suppressWarnings(cor(d$a_sd, d$ecc_sd, method = "spearman"))
  }
  out
}

# dataset labels are BLINDED (blind_compound_id + window type); real-name decode is in the internal package.
DATASETS <- list(
  all_consolidated_full = pts[window_type == "full"],
  Compound_017_full = pts[window_label == "Compound_017_full"], Compound_017_high = pts[window_label == "Compound_017_high"],
  Compound_018_full = pts[window_label == "Compound_018_full"], Compound_018_low = pts[window_label == "Compound_018_low"],
  Compound_018_high = pts[window_label == "Compound_018_high"],
  Compound_015_full = pts[window_label == "Compound_015_full"], Compound_015_low = pts[window_label == "Compound_015_low"],
  Compound_015_high = pts[window_label == "Compound_015_high"],
  Compound_011_full = pts[window_label == "Compound_011_full"], Compound_011_high = pts[window_label == "Compound_011_high"],
  Compound_016_full = pts[window_label == "Compound_016_full"], Compound_002_full = pts[window_label == "Compound_002_full"],
  Compound_009_full = pts[window_label == "Compound_009_full"])
model_summary <- rbindlist(lapply(names(DATASETS), function(k) fit_block(DATASETS[[k]], k)), fill = TRUE)
exp_fwrite_pub(model_summary, "expanded_effect_space_model_summary.csv")

# (E) ratio spread with safe-denominator gate |a_sd| >= DENOM_SAFE_ASD
ratio_rows <- rbindlist(lapply(names(DATASETS), function(k) {
  d <- DATASETS[[k]][is.finite(a_sd) & is.finite(ecc_sd)]
  usable <- d[abs(a_sd) >= DENOM_SAFE_ASD]
  r <- usable[, ecc_sd / a_sd]
  data.table(dataset = k, n_points = nrow(d), n_points_safe_denominator = nrow(usable),
             ratio_median = if (length(r)) median(r) else NA_real_, ratio_iqr = if (length(r)) IQR(r) else NA_real_,
             ratio_min = if (length(r)) min(r) else NA_real_, ratio_max = if (length(r)) max(r) else NA_real_,
             denominator_gate_uM_note = sprintf("ratio ecc_sd/a_sd only where |a_sd|>=%.2f", DENOM_SAFE_ASD))
}), fill = TRUE)
exp_fwrite_pub(ratio_rows, "expanded_effect_space_ratio_summary.csv")

# (C) per-window local through-origin slope summary (all consolidated windows)
win_slope <- rbindlist(lapply(EXP_WINDOWS$window_label, function(wl) {
  b <- fit_block(pts[window_label == wl], wl)
  b[, `:=`(window_label = wl, blind_compound_id = EXP_WINDOWS[window_label == wl, blind_compound_id],
           window_type = EXP_WINDOWS[window_label == wl, window_type])]
  b[, .(window_label, blind_compound_id, window_type, n_points, local_through_origin_slope = through_origin_slope,
        through_origin_r2, pearson, spearman)]
}), fill = TRUE)
exp_fwrite_pub(win_slope, "expanded_effect_space_window_slope_summary.csv")

# ---- per-window local dose-response slopes + strict gates (for slope-space + QC matrix + ladder) ----
ws2 <- readRDS(file.path(PUB, "well_summary_v2_clean_cells.rds")); setDT(ws2)
gate_rows <- list()
for (i in seq_len(nrow(EXP_WINDOWS))) {
  w <- EXP_WINDOWS[i]
  cm <- ws2[blind_compound_id == w$blind_compound_id & eligible_for_dose_axis == TRUE & is.finite(dose_uM)]
  used <- select_doses(sort(unique(cm$dose_uM)), w$selector, w$dose_min, w$dose_max); wdt <- cm[dose_uM %in% used]
  if (!nrow(wdt)) next
  multi_regime <- w$selector == "full" || uniqueN(wdt$solvent_regime) > 1L || uniqueN(wdt$matched_baseline_condition_id) > 1L
  min_ret <- suppressWarnings(min(wdt$retention, na.rm = TRUE)); retention_ok <- is.finite(min_ret) && min_ret >= RETENTION_MIN
  rr <- fit_pair(wdt, list(endpoint_family = "level", A_endpoint = "A_level_well_winsor_mean",
                           M_endpoint = "M_ecc_level_well_winsor_mean", single_cell_driven = FALSE))
  re <- fit_pair(wdt, list(endpoint_family = "entropy", A_endpoint = "A_level_well_winsor_mean",
                           M_endpoint = "M_thickness_entropy_level_well_winsor_mean", single_cell_driven = TRUE))
  Aresp <- response_flag(rr$tA); Mresp <- response_flag(rr$tM); both <- Aresp && Mresp
  ratio_ok <- isTRUE(rr$ratio_reportable) && !multi_regime && retention_ok
  lad <- ladder_for_window(TRUE, both, ratio_ok, FALSE, FALSE, Aresp, Mresp, retention_ok, multi_regime)
  gate_rows[[length(gate_rows) + 1L]] <- data.table(
    window_label = w$window_label, blind_compound_id = w$blind_compound_id, window_type = w$window_type,
    n_dose_levels = rr$n_dose_levels, n_wells = rr$n_wells, n_plates = rr$n_plates,
    bA = rr$bA, tA = rr$tA, bM = rr$bM, tM = rr$tM, ratio_bM_over_bA = rr$ratio_bM_over_bA,
    fieller_low = rr$fieller_low, fieller_high = rr$fieller_high, fieller_bounded = rr$fieller_type == "bounded",
    A_response = Aresp, M_response = Mresp, denominator_gate = isTRUE(rr$denominator_gate_pass),
    one_slope_adequacy = isTRUE(rr$one_slope_adequacy), plate_consistency = isTRUE(rr$plate_consistency),
    leave_one_plate_ok = !isTRUE(rr$leave_one_plate_fragility), saturation_qc = isTRUE(rr$saturation_qc),
    min_retention = min_ret, retention_qc = retention_ok, multi_regime = multi_regime, single_regime = !multi_regime,
    ratio_reportable = ratio_ok, evidence_level = lad$level, highest_allowed_conclusion = lad$hac,
    entropy_bA = re$bA, entropy_tA = re$tA, entropy_bM = re$bM, entropy_tM = re$tM,
    entropy_ratio_reportable = isTRUE(re$ratio_reportable) && !multi_regime && retention_ok)
}
gates <- rbindlist(gate_rows, fill = TRUE)
exp_fwrite_pub(gates, "expanded_window_local_slopes_and_gates.csv")

# ---- Compound_017 full-vs-high focused summary (blinded; real name only in internal) --------
# Directly compares the full range and the 3-10 uM high range: local descriptive
# effect-space slope, distance to the common dashed line, local dose-response
# slopes/gates, and whether strict gates support reportable proportional local
# coupling. Public file is name-free (Compound_017); the internal copy carries
# the real-name filename requested by the spec.
common_slope0 <- model_summary[dataset == "all_consolidated_full", through_origin_slope]
mic_pts  <- pts[blind_compound_id == "Compound_017"]
mic_dist <- mic_pts[, .(dist = mean(abs(ecc_sd - common_slope0 * a_sd), na.rm = TRUE)), by = window_label]
mic_sum <- rbindlist(lapply(c("Compound_017_full", "Compound_017_high"), function(wl) {
  g <- gates[window_label == wl]; ms <- model_summary[dataset == wl]
  data.table(
    window_label = wl, window_type = g$window_type,
    n_dose_levels = g$n_dose_levels, n_plates = g$n_plates,
    min_retention = round(g$min_retention, 3), retention_qc = g$retention_qc,
    local_effect_space_through_origin_slope = round(ms$through_origin_slope, 4),
    common_line_slope = round(common_slope0, 4),
    distance_to_common_line = round(mic_dist[window_label == wl, dist], 3),
    local_bA = round(g$bA, 4), local_tA = round(g$tA, 2),
    local_bM = round(g$bM, 4), local_tM = round(g$tM, 2),
    slope_ratio_bM_over_bA = round(g$ratio_bM_over_bA, 4),
    denominator_gate = g$denominator_gate, one_slope_adequacy = g$one_slope_adequacy,
    plate_consistency = g$plate_consistency, fieller_bounded = g$fieller_bounded,
    single_regime = g$single_regime, slope_ratio_reportable = g$ratio_reportable,
    evidence_level = g$evidence_level, highest_allowed_conclusion = g$highest_allowed_conclusion)
}), fill = TRUE)
exp_fwrite_pub(mic_sum, "expanded_effect_space_Compound_017_full_vs_high_summary.csv")
.focus_real <- EXP_COMPOUNDS$real_display[match("Compound_017", EXP_COMPOUNDS$blind_compound_id)]
mic_sum_int <- copy(mic_sum)[, real_compound := .focus_real]
exp_fwrite_int(mic_sum_int, sprintf("expanded_effect_space_%s_full_vs_high_summary.csv", gsub("[^A-Za-z0-9]+", "", .focus_real)))

# console
cat("[exp_03] model summary (key datasets):\n")
print(model_summary[, .(dataset, n_points, thru_origin = round(through_origin_slope,3), r2 = round(through_origin_r2,2),
                        pearson = round(pearson,2), spearman = round(spearman,2))])
common_slope <- model_summary[dataset == "all_consolidated_full", through_origin_slope]
mic_full <- model_summary[dataset == "Compound_017_full", through_origin_slope]; mic_high <- model_summary[dataset == "Compound_017_high", through_origin_slope]
cat(sprintf("\n[exp_03] common through-origin slope (all full-range): %.4f\n", common_slope))
cat(sprintf("[exp_03] Compound_017 full slope: %.4f | Compound_017 high(3-10) slope: %.4f\n", mic_full, mic_high))
cat("[exp_03] DONE\n")

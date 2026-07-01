#!/usr/bin/env Rscript
# v2_04_heterogeneity.R
# v2 heterogeneity analysis, preserving the v1 distinction:
#   * CELL-TO-CELL heterogeneity = spread BETWEEN cells within a well, computed
#     from per-cell LEVEL features (variance / IQR / q90-q10 across cells).
#   * WITHIN-CELL heterogeneity   = spatial variation INSIDE each cell, the raw
#     per-cell variance features (aggregated to the well by Winsorized mean).
# Primary heterogeneity transition uses the cell-to-cell VARIANCE of A_level,
# M_ecc_level, and thickness-entropy level (IQR and q90-q10 as context). Flags a
# transition when the location/mean response is weak/flat but spread changes with dose.
suppressPackageStartupMessages({ library(data.table) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_feature_config_v2_clean_cells.R"))
source(file.path(sd, "_v2_common.R"))
set.seed(SEED)

ws_all <- readRDS(file.path(PUB, "well_summary_v2_clean_cells.rds")); setDT(ws_all)

# per-window well subsets (same selection as v2_03)
win_wells <- list()
for (i in seq_len(nrow(WINDOWS))) {
  w <- WINDOWS[i]
  cm <- ws_all[blind_compound_id == w$blind_compound_id & eligible_for_dose_axis == TRUE & is.finite(dose_uM)]
  used <- select_doses(sort(unique(cm$dose_uM)), w$selector, w$dose_min, w$dose_max)
  sub <- cm[dose_uM %in% used]
  if (nrow(sub)) { sub[, `:=`(analysis_id = w$analysis_id, window_label_blinded = w$window_label_blinded,
                              blind_compound_id = w$blind_compound_id, regime_tag = w$regime_tag)]; win_wells[[i]] <- sub }
}
assignments <- rbindlist(win_wells, fill = TRUE)

# feature -> (location, cell-to-cell variance, IQR, q90-q10, within-cell variance) columns
FEAT <- list(
  A       = list(loc = "A_level_well_winsor_mean",   ccv = "A_level_cell_to_cell_variance",
                 iqr = "A_level_cell_to_cell_IQR",   q9010 = "A_level_cell_to_cell_q90_minus_q10",
                 wcv = "A_within_cell_variance_well_winsor_mean"),
  M_ecc   = list(loc = "M_ecc_level_well_winsor_mean", ccv = "M_ecc_level_cell_to_cell_variance",
                 iqr = "M_ecc_level_cell_to_cell_IQR", q9010 = "M_ecc_level_cell_to_cell_q90_minus_q10",
                 wcv = "M_ecc_within_cell_variance_well_winsor_mean"),
  entropy = list(loc = "M_thickness_entropy_level_well_winsor_mean", ccv = "M_thickness_entropy_level_cell_to_cell_variance",
                 iqr = "M_thickness_entropy_level_cell_to_cell_IQR", q9010 = "M_thickness_entropy_level_cell_to_cell_q90_minus_q10",
                 wcv = "M_thickness_entropy_variance_well_winsor_mean"))

slope_of <- function(wdt, col) { f <- fit_endpoint(wdt, col); list(b = f$b, t = f$t, resp = response_flag(f$t)) }
interior_peak <- function(wdt, col) {
  bydose <- wdt[, .(m = median(get(col), na.rm = TRUE)), by = dose_uM][order(dose_uM)]
  if (nrow(bydose) < 3L) return(FALSE)
  mx <- which.max(bydose$m); mx > 1L && mx < nrow(bydose) && bydose$m[mx] > max(bydose$m[c(1L, nrow(bydose))], na.rm = TRUE)
}

# ---- 1. cell-to-cell heterogeneity transition (winsor level vs variance) -----
het_rows <- list()
for (aid in unique(assignments$analysis_id)) {
  wdt <- assignments[analysis_id == aid]
  for (fn in names(FEAT)) {
    cc <- FEAT[[fn]]
    loc <- slope_of(wdt, cc$loc); ccv <- slope_of(wdt, cc$ccv); iq <- slope_of(wdt, cc$iqr); q9 <- slope_of(wdt, cc$q9010)
    het_rows[[length(het_rows) + 1L]] <- data.table(
      analysis_id = aid, blind_compound_id = wdt$blind_compound_id[1], window_label_blinded = wdt$window_label_blinded[1],
      feature = fn,
      location_slope = loc$b, location_t = loc$t, location_response = loc$resp,
      cell_to_cell_variance_slope = ccv$b, cell_to_cell_variance_t = ccv$t, cell_to_cell_variance_response = ccv$resp,
      cell_to_cell_IQR_slope = iq$b, cell_to_cell_IQR_t = iq$t,
      cell_to_cell_q90_minus_q10_slope = q9$b, cell_to_cell_q90_minus_q10_t = q9$t,
      variance_transition_peak = interior_peak(wdt, cc$ccv),
      heterogeneity_without_mean_shift = isTRUE(ccv$resp) && !isTRUE(loc$resp),
      pattern = if (!isTRUE(ccv$resp)) "no_nominal_spread_slope" else if (ccv$b > 0) "spread_increases_with_dose" else "spread_decreases_with_dose")
  }
}
het <- rbindlist(het_rows, fill = TRUE)
safe_fwrite_v2(het, file.path(PUB, "heterogeneity_transition_v2_winsor_variance.csv"))

# ---- 2. within-cell variance extension (raw per-cell variance -> well) --------
wcv_rows <- list()
for (aid in unique(assignments$analysis_id)) {
  wdt <- assignments[analysis_id == aid]
  for (fn in c("A", "M_ecc")) {
    cc <- FEAT[[fn]]; loc <- slope_of(wdt, cc$loc); wc <- slope_of(wdt, cc$wcv)
    wcv_rows[[length(wcv_rows) + 1L]] <- data.table(
      analysis_id = aid, blind_compound_id = wdt$blind_compound_id[1], window_label_blinded = wdt$window_label_blinded[1],
      feature = fn, within_cell_variance_endpoint = cc$wcv,
      location_slope = loc$b, location_t = loc$t, location_response = loc$resp,
      within_cell_variance_slope = wc$b, within_cell_variance_t = wc$t, within_cell_variance_response = wc$resp,
      within_cell_spread_without_mean_shift = isTRUE(wc$resp) && !isTRUE(loc$resp),
      note = "within-cell variance = spatial variation INSIDE each cell, aggregated to the well by Winsorized mean; distinct from cell-to-cell spread")
  }
}
wcv <- rbindlist(wcv_rows, fill = TRUE)
safe_fwrite_v2(wcv, file.path(PUB, "within_cell_variance_extension_v2.csv"))

# ---- 3. entropy-specific heterogeneity transition ----------------------------
ent <- het[feature == "entropy"]
ent_out <- ent[, .(analysis_id, blind_compound_id, window_label_blinded,
                   entropy_location_slope = location_slope, entropy_location_t = location_t, entropy_location_response = location_response,
                   entropy_cell_to_cell_variance_slope = cell_to_cell_variance_slope, entropy_cell_to_cell_variance_t = cell_to_cell_variance_t,
                   entropy_cell_to_cell_variance_response = cell_to_cell_variance_response,
                   entropy_transition_peak = variance_transition_peak,
                   entropy_heterogeneity_without_mean_shift = heterogeneity_without_mean_shift, pattern)]
safe_fwrite_v2(ent_out, file.path(PUB, "entropy_heterogeneity_transition_v2.csv"))

# ---- 4. per-window heterogeneity flag summary --------------------------------
flag_rows <- lapply(unique(assignments$analysis_id), function(aid) {
  a <- het[analysis_id == aid & feature == "A"]; m <- het[analysis_id == aid & feature == "M_ecc"]; e <- het[analysis_id == aid & feature == "entropy"]
  data.table(analysis_id = aid, blind_compound_id = a$blind_compound_id, window_label_blinded = a$window_label_blinded,
             A_location_response = a$location_response, A_cell_to_cell_variance_response = a$cell_to_cell_variance_response,
             M_ecc_location_response = m$location_response, M_ecc_cell_to_cell_variance_response = m$cell_to_cell_variance_response,
             entropy_location_response = e$location_response, entropy_cell_to_cell_variance_response = e$cell_to_cell_variance_response,
             heterogeneity_without_mean_shift_A = a$heterogeneity_without_mean_shift,
             heterogeneity_without_mean_shift_M_ecc = m$heterogeneity_without_mean_shift,
             heterogeneity_without_mean_shift_entropy = e$heterogeneity_without_mean_shift)
})
flags <- rbindlist(flag_rows, fill = TRUE)
safe_fwrite_v2(flags, file.path(PUB, "heterogeneity_flags_by_window_v2.csv"))

cat("[v2_04] heterogeneity-without-mean-shift tallies:\n")
print(flags[, .(A = sum(heterogeneity_without_mean_shift_A), M_ecc = sum(heterogeneity_without_mean_shift_M_ecc),
                entropy = sum(heterogeneity_without_mean_shift_entropy))])
cat("[v2_04] cell-to-cell variance response tallies:\n")
print(flags[, .(A = sum(A_cell_to_cell_variance_response), M_ecc = sum(M_ecc_cell_to_cell_variance_response),
                entropy = sum(entropy_cell_to_cell_variance_response))])
cat("[v2_04] DONE\n")

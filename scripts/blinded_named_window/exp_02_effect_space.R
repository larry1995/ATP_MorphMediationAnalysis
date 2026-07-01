#!/usr/bin/env Rscript
# exp_02_effect_space.R
# Three plate-matched, DMSO-standardized effect-space tables for the expanded
# consolidated compound/window set: (A) level, (B) cell-to-cell spread, (C) entropy.
# Standardization (same plate-matched logic as the strict v2 effect-space tables):
#   for endpoint E, plate p: ref_p = mean_over_DMSO(E), sd_p = sd_over_DMSO(E)
#   per compound-window well: raw effect  = E_well - ref_p ; standardized (a_sd) = (E_well - ref_p)/sd_p
#   the DMSO reference is the main vehicle control (highest-DMSO) on the SAME plate.
suppressPackageStartupMessages({ library(data.table) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_exp_common.R"))

ws <- readRDS(file.path(PUB, "well_summary_v2_clean_cells.rds")); setDT(ws)

# ---- per-plate DMSO reference (mean + sd) for every endpoint we standardize ----
veh <- ws[analysis_role == "main_vehicle_control"]
ep_cols <- c(A = "A_level_well_winsor_mean", Mecc = "M_ecc_level_well_winsor_mean",
             Ent = "M_thickness_entropy_level_well_winsor_mean", EntLogit = "M_thickness_entropy_logit_well_winsor_mean",
             Aspr = "A_level_cell_to_cell_variance", Meccspr = "M_ecc_level_cell_to_cell_variance",
             Entspr = "M_thickness_entropy_level_cell_to_cell_variance")
ref <- veh[, {
  as.data.table(c(setNames(lapply(ep_cols, function(cc) mean(get(cc), na.rm = TRUE)), paste0("ref_", names(ep_cols))),
                  setNames(lapply(ep_cols, function(cc) sd(get(cc),   na.rm = TRUE)), paste0("sd_",  names(ep_cols)))))
}, by = plate_id]
sd_plate_median <- ref[, lapply(.SD, median, na.rm = TRUE), .SDcols = patterns("^sd_")]

# ---- gather all expanded-window wells (one row per window x well) ----
wl <- list()
for (i in seq_len(nrow(EXP_WINDOWS))) {
  w <- EXP_WINDOWS[i]; cm <- ws[blind_compound_id == w$blind_compound_id & eligible_for_dose_axis == TRUE & is.finite(dose_uM)]
  used <- select_doses(sort(unique(cm$dose_uM)), w$selector, w$dose_min, w$dose_max)
  sub <- cm[dose_uM %in% used]
  if (nrow(sub)) { sub[, `:=`(window_label = w$window_label, window_type = w$window_type,
                              include_main = w$include_in_main_effect_space)]; wl[[i]] <- sub }
}
allw <- rbindlist(wl, fill = TRUE)
allw <- merge(allw, ref, by = "plate_id")

z <- function(x, r, s) (x - r) / s
# PER-ROW exclusion reason (vectorized). NOTE: the shared paste_reasons() collapses its vector args to a
# single scalar (unlist->unique->paste), which recycled ONE constant string onto every excluded row; this
# builds each row's own reasons from the applicable non-empty tokens. Shared paste_reasons() is left as-is.
row_reasons <- function(...) { m <- cbind(...); apply(m, 1L, function(r) paste(r[nzchar(r)], collapse = "; ")) }
# ============ (A) LEVEL effect space ============
A_rows <- allw[, .(
  compound_display = blind_compound_id[1], compound_key = blind_compound_id[1], blind_compound_id = blind_compound_id[1],
  n_wells = uniqueN(well_id), n_cells = sum(n_cells), retention_mean = mean(retention, na.rm = TRUE),
  A_level_effect_vs_DMSO = mean(A_level_well_winsor_mean - ref_A, na.rm = TRUE),
  M_ecc_effect_vs_DMSO   = mean(M_ecc_level_well_winsor_mean - ref_Mecc, na.rm = TRUE),
  a_sd   = mean(z(A_level_well_winsor_mean, ref_A, sd_A), na.rm = TRUE),
  ecc_sd = mean(z(M_ecc_level_well_winsor_mean, ref_Mecc, sd_Mecc), na.rm = TRUE),
  a_sd_plate_median = sd_plate_median$sd_A, ecc_sd_plate_median = sd_plate_median$sd_Mecc
), by = .(window_label, window_type, dose_uM, plate_id, include_main)]
A_rows[, include_primary := include_main & is.finite(a_sd) & is.finite(ecc_sd) & retention_mean >= RETENTION_MIN]
A_rows[, exclusion_reason := fifelse(include_primary, "",
  row_reasons(fifelse(!include_main, "not_full_range_window", ""),
                fifelse(!(is.finite(a_sd) & is.finite(ecc_sd)), "effect_not_estimable", ""),
                fifelse(retention_mean < RETENTION_MIN, "retention_below_0.60", "")))]
A_rows[, include_main := NULL]
A_rows[, source_feature_profile := PROFILE_NAME]
exp_fwrite_pub(A_rows, "expanded_effect_space_level_vs_DMSO_standardized.csv")

# ============ (B) CELL-TO-CELL SPREAD effect space ============
# cell-to-cell spread = variance of the per-well single-cell distribution (differences BETWEEN
# cells in the same well), standardized vs the plate-matched DMSO cell-to-cell spread.
B_rows <- allw[, .(
  compound_display = blind_compound_id[1], compound_key = blind_compound_id[1], blind_compound_id = blind_compound_id[1],
  spread_metric = "cell_to_cell_variance",
  n_wells = uniqueN(well_id), n_cells = sum(n_cells), retention_mean = mean(retention, na.rm = TRUE),
  A_spread_effect_vs_DMSO = mean(A_level_cell_to_cell_variance - ref_Aspr, na.rm = TRUE),
  M_spread_effect_vs_DMSO = mean(M_ecc_level_cell_to_cell_variance - ref_Meccspr, na.rm = TRUE),
  entropy_spread_effect_vs_DMSO = mean(M_thickness_entropy_level_cell_to_cell_variance - ref_Entspr, na.rm = TRUE),
  a_spread_sd = mean(z(A_level_cell_to_cell_variance, ref_Aspr, sd_Aspr), na.rm = TRUE),
  m_spread_sd = mean(z(M_ecc_level_cell_to_cell_variance, ref_Meccspr, sd_Meccspr), na.rm = TRUE),
  entropy_spread_sd = mean(z(M_thickness_entropy_level_cell_to_cell_variance, ref_Entspr, sd_Entspr), na.rm = TRUE)
), by = .(window_label, window_type, dose_uM, plate_id, include_main)]
B_rows[, include_primary := include_main & is.finite(a_spread_sd) & is.finite(m_spread_sd) & retention_mean >= RETENTION_MIN]
B_rows[, exclusion_reason := fifelse(include_primary, "",
  row_reasons(fifelse(!include_main, "not_full_range_window", ""),
                fifelse(!(is.finite(a_spread_sd) & is.finite(m_spread_sd)), "spread_effect_not_estimable", ""),
                fifelse(retention_mean < RETENTION_MIN, "retention_below_0.60", "")))]
B_rows[, include_main := NULL]
B_rows[, source_feature_profile := PROFILE_NAME]
exp_fwrite_pub(B_rows, "expanded_effect_space_cell_to_cell_spread_vs_DMSO_standardized.csv")

# ============ (C) ENTROPY effect space ============
C_rows <- allw[, .(
  compound_display = blind_compound_id[1], compound_key = blind_compound_id[1], blind_compound_id = blind_compound_id[1],
  n_wells = uniqueN(well_id), n_cells = sum(n_cells), retention_mean = mean(retention, na.rm = TRUE),
  A_level_effect_vs_DMSO = mean(A_level_well_winsor_mean - ref_A, na.rm = TRUE),
  entropy_effect_vs_DMSO = mean(M_thickness_entropy_level_well_winsor_mean - ref_Ent, na.rm = TRUE),
  a_sd = mean(z(A_level_well_winsor_mean, ref_A, sd_A), na.rm = TRUE),
  entropy_sd = mean(z(M_thickness_entropy_level_well_winsor_mean, ref_Ent, sd_Ent), na.rm = TRUE),
  entropy_logit_sd = mean(z(M_thickness_entropy_logit_well_winsor_mean, ref_EntLogit, sd_EntLogit), na.rm = TRUE),
  a_sd_plate_median = sd_plate_median$sd_A, entropy_sd_plate_median = sd_plate_median$sd_Ent
), by = .(window_label, window_type, dose_uM, plate_id, include_main)]
C_rows[, include_primary := include_main & is.finite(a_sd) & is.finite(entropy_sd) & retention_mean >= RETENTION_MIN]
C_rows[, exclusion_reason := fifelse(include_primary, "",
  row_reasons(fifelse(!include_main, "not_full_range_window", ""),
                fifelse(!(is.finite(a_sd) & is.finite(entropy_sd)), "effect_not_estimable", ""),
                fifelse(retention_mean < RETENTION_MIN, "retention_below_0.60", "")))]
C_rows[, include_main := NULL]
C_rows[, source_feature_profile := PROFILE_NAME]
exp_fwrite_pub(C_rows, "expanded_effect_space_ATeam_vs_entropy_vs_DMSO_standardized.csv")

cat(sprintf("[exp_02] level rows=%d spread rows=%d entropy rows=%d | plate-median vehicle SD: A=%.4f ecc=%.4f entropy=%.5f\n",
            nrow(A_rows), nrow(B_rows), nrow(C_rows), sd_plate_median$sd_A, sd_plate_median$sd_Mecc, sd_plate_median$sd_Ent))
cat("[exp_02] Compound_017 full-range level effect space (dose-ordered):\n")
print(A_rows[window_label == "Compound_017_full", .(dose_uM, plate_id, a_sd = round(a_sd,2), ecc_sd = round(ecc_sd,2), retention_mean = round(retention_mean,2))][order(dose_uM, plate_id)])
cat("[exp_02] DONE\n")

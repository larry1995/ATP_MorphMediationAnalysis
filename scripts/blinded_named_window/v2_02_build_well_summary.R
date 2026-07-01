#!/usr/bin/env Rscript
# v2_02_build_well_summary.R
# Per-well summaries + survival/retention QC for the v2 clean-cells rebuild.
# Recomputes retention / baseline-reference / ceiling-floor-accum / low-count /
# plate-outlier flags FROM v2 CELLS (v1 blinded/03 logic, IDENTICAL thresholds),
# and builds the well-level endpoint columns used by the named-window analysis:
#   * level  = Winsorized-mean-ACROSS-CELLS of the per-cell Winsorized-mean level
#   * within-cell variance = Winsorized-mean-across-cells of the per-cell variance
#   * cell-to-cell spread = variance / IQR / q90-q10 ACROSS cells of the per-cell level
#   * entropy (raw + logit bounded-sensitivity)
# plus within-well A-M associations (A vs eccentricity, A vs entropy).
suppressPackageStartupMessages({ library(data.table) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_feature_config_v2_clean_cells.R"))
source(file.path(sd, "_v2_common.R"))
set.seed(SEED)
STOP <- function(...) stop(sprintf(...), call. = FALSE)

cells <- readRDS(file.path(PUB, "cell_table_v2_clean_cells.rds")); setDT(cells)
well_meta <- readRDS(file.path(PUB, "well_meta_v2.rds")); setDT(well_meta)
setnames(cells, "cell_id", "object_id")   # restore per-cell index name

# clamp float-noise negative within-cell variances to 0 (mirror v1 03)
for (f in grep("within_cell_variance$", names(cells), value = TRUE)) {
  v <- cells[[f]]; v[!is.na(v) & v < 0 & v > -1e-9] <- 0; set(cells, j = f, value = v)
}
# per-cell logit entropy (bounded sensitivity; spec Section 5)
cells[, entropy_logit := qlogis(pmin(pmax(M_thickness_entropy_level, ENTROPY_CLIP_EPS), 1 - ENTROPY_CLIP_EPS))]

# ---------------------------------------------------------------------------
# 1. Retention + baseline reference (v1 03 logic on v2 cells).
# ---------------------------------------------------------------------------
well_n <- cells[, .(n_cells_well = .N), by = well_id]
baseline_ids <- sort(unique(well_meta$matched_baseline_condition_id))
if (!all(baseline_ids %in% cells$blind_condition_id)) STOP("a matched_baseline_condition_id is not itself a condition present in cells")
base_w  <- unique(cells[blind_condition_id %in% baseline_ids, .(blind_condition_id, plate_id, well_id)])
base_w  <- merge(base_w, well_n, by = "well_id")
base_cpw <- base_w[, .(base_cpw = mean(n_cells_well), n_base_wells = .N),
                   by = .(matched_baseline_condition_id = blind_condition_id, plate_id)]

wm <- merge(well_meta, well_n, by = "well_id")
wm <- merge(wm, base_cpw, by = c("matched_baseline_condition_id", "plate_id"), all.x = TRUE)
if (anyNA(wm$base_cpw)) STOP("%d well(s) have no per-plate matched baseline", sum(is.na(wm$base_cpw)))
wm[, `:=`(retention = n_cells_well / base_cpw,
          baseline_reference_n_wells = n_base_wells,
          baseline_reference_is_singleton = n_base_wells == 1L,
          retention_reference_n_wells = n_base_wells,
          retention_reference_is_singleton = n_base_wells == 1L)]

# ceiling / floor accumulation on A_level (winsor-mean reporter)
afrac <- cells[, .(frac_A_ceiling = mean(A_level >= ATEAM_CEIL, na.rm = TRUE),
                   frac_A_floor   = mean(A_level <= ATEAM_FLOOR, na.rm = TRUE)), by = well_id]
wm <- merge(wm, afrac, by = "well_id")

# ---------------------------------------------------------------------------
# 2. Well-level endpoint columns (level / within-cell variance / cell-to-cell
#    spread / entropy) + within-well A-M associations.  One pass by well.
# ---------------------------------------------------------------------------
ws <- cells[, {
  A  <- A_level; Av <- A_within_cell_variance
  Me <- M_ecc_level; Mev <- M_ecc_within_cell_variance
  Mfl <- M_fiber_length_level; Mflv <- M_fiber_length_within_cell_variance
  Mla <- M_ln_area_level; Mlav <- M_ln_area_within_cell_variance
  En <- M_thickness_entropy_level; Env <- M_thickness_entropy_variance; Enl <- entropy_logit
  .(
    n_cells = .N,
    # ---- ATeam level ----
    A_level_well_winsor_mean = winsor_mean(A), A_level_well_mean = mean(A, na.rm = TRUE),
    A_level_cell_to_cell_variance = var(A[is.finite(A)]),
    A_level_cell_to_cell_IQR = iqr1(A),
    A_level_cell_to_cell_q90_minus_q10 = qv(A, 0.90) - qv(A, 0.10),
    # ---- ATeam within-cell variance ----
    A_within_cell_variance_well_winsor_mean = winsor_mean(Av), A_within_cell_variance_well_mean = mean(Av, na.rm = TRUE),
    A_within_cell_variance_cell_to_cell_variance = var(Av[is.finite(Av)]),
    # ---- morphology eccentricity level ----
    M_ecc_level_well_winsor_mean = winsor_mean(Me), M_ecc_level_well_mean = mean(Me, na.rm = TRUE),
    M_ecc_level_cell_to_cell_variance = var(Me[is.finite(Me)]),
    M_ecc_level_cell_to_cell_IQR = iqr1(Me),
    M_ecc_level_cell_to_cell_q90_minus_q10 = qv(Me, 0.90) - qv(Me, 0.10),
    # ---- morphology eccentricity within-cell variance ----
    M_ecc_within_cell_variance_well_winsor_mean = winsor_mean(Mev), M_ecc_within_cell_variance_well_mean = mean(Mev, na.rm = TRUE),
    M_ecc_within_cell_variance_cell_to_cell_variance = var(Mev[is.finite(Mev)]),
    # ---- optional morphology (fiber length, ln area) ----
    M_fiber_length_level_well_winsor_mean = winsor_mean(Mfl),
    M_fiber_length_within_cell_variance_well_winsor_mean = winsor_mean(Mflv),
    M_ln_area_level_well_winsor_mean = winsor_mean(Mla),
    M_ln_area_within_cell_variance_well_winsor_mean = winsor_mean(Mlav),
    # ---- intramitochondrial-thickness entropy (raw) ----
    M_thickness_entropy_level_well_winsor_mean = winsor_mean(En), M_thickness_entropy_level_well_mean = mean(En, na.rm = TRUE),
    M_thickness_entropy_level_cell_to_cell_variance = var(En[is.finite(En)]),
    M_thickness_entropy_level_cell_to_cell_IQR = iqr1(En),
    M_thickness_entropy_level_cell_to_cell_q90_minus_q10 = qv(En, 0.90) - qv(En, 0.10),
    M_thickness_entropy_variance_well_winsor_mean = winsor_mean(Env),
    # ---- entropy bounded sensitivity (logit) ----
    M_thickness_entropy_logit_well_winsor_mean = winsor_mean(Enl),
    M_thickness_entropy_logit_cell_to_cell_variance = var(Enl[is.finite(Enl)]),
    # ---- reporter saturation context ----
    A_ceiling_fraction = mean(A >= ATEAM_CEIL, na.rm = TRUE), A_floor_fraction = mean(A <= ATEAM_FLOOR, na.rm = TRUE),
    # ---- within-well single-cell A-M associations (correlation, NOT dose coupling) ----
    AM_ecc_spearman = safe_cor(A, Me, "spearman"), AM_ecc_pearson = safe_cor(A, Me, "pearson"),
    AM_entropy_spearman = safe_cor(A, En, "spearman"), AM_entropy_pearson = safe_cor(A, En, "pearson"),
    cell_area_median = median(cell_area, na.rm = TRUE)
  )
}, by = well_id]

# ---------------------------------------------------------------------------
# 3. Plate-outlier flag (robust-z of well level within condition; >= MINWELLS).
# ---------------------------------------------------------------------------
mw <- merge(ws[, .(well_id, A_level_well_winsor_mean, M_ecc_level_well_winsor_mean)],
            well_meta[, .(well_id, blind_condition_id)], by = "well_id")
mw[, n_w := .N, by = blind_condition_id]
robz <- function(v) { s <- mad(v); if (!is.finite(s) || s == 0) rep(0, length(v)) else (v - median(v)) / s }
mw[, `:=`(zA = 0, zM = 0)]
mw[n_w >= PLATE_OUTLIER_MINWELLS, `:=`(zA = robz(A_level_well_winsor_mean), zM = robz(M_ecc_level_well_winsor_mean)), by = blind_condition_id]
mw[, flag_plate_outlier := n_w >= PLATE_OUTLIER_MINWELLS & (abs(zA) >= PLATE_OUTLIER_K | abs(zM) >= PLATE_OUTLIER_K)]

# ---------------------------------------------------------------------------
# 4. Assemble well summary + flags.
# ---------------------------------------------------------------------------
flags <- wm[, .(well_id, blind_compound_id, blind_condition_id, plate_id, dose_uM, solvent_regime,
                analysis_role, is_vehicle, eligible_for_dose_axis, matched_baseline_condition_id,
                n_cells_well, base_cpw, n_base_wells, retention,
                baseline_reference_n_wells, baseline_reference_is_singleton,
                retention_reference_n_wells, retention_reference_is_singleton,
                frac_A_ceiling, frac_A_floor)]
flags <- merge(flags, mw[, .(well_id, flag_plate_outlier)], by = "well_id")
flags[, `:=`(flag_low_retention       = retention < RETENTION_MIN,
             flag_low_count           = n_cells_well < MIN_CELLS_PER_WELL,
             flag_ateam_ceiling_accum = frac_A_ceiling > ACCUM_TAU,
             flag_ateam_floor_accum   = frac_A_floor   > ACCUM_TAU)]

well_summary <- merge(
  well_meta[, .(well_id, blind_compound_id, blind_condition_id, plate_id, dose_uM, dose_rank,
                within_regime_dose_rank, solvent_regime, background_id, analysis_role, is_vehicle,
                eligible_for_dose_axis, eligible_for_transition_analysis, eligible_for_local_slope,
                eligible_for_slope_ratio, analysis_status, is_combination, chemical_arity,
                matched_baseline_condition_id, local_reference_condition_id)],
  ws, by = "well_id")
well_summary <- merge(well_summary, flags[, .(well_id, n_cells_well, base_cpw, n_base_wells, retention,
                                              baseline_reference_n_wells, baseline_reference_is_singleton,
                                              retention_reference_n_wells, retention_reference_is_singleton,
                                              frac_A_ceiling, frac_A_floor, flag_low_retention, flag_low_count,
                                              flag_ateam_ceiling_accum, flag_ateam_floor_accum, flag_plate_outlier)],
                      by = "well_id")
well_summary[, input_feature_profile := PROFILE_NAME]
setcolorder(well_summary, c("well_id", "blind_compound_id", "blind_condition_id", "plate_id", "dose_uM",
                            "analysis_role", "is_vehicle", "eligible_for_dose_axis", "n_cells"))

# entropy-rule guard on the primary well summary (no entropy median/MAD tokens)
assert_no_entropy_median_mad(well_summary, "well_summary_v2_clean_cells")

safe_fwrite_v2(well_summary, file.path(PUB, "well_summary_v2_clean_cells.csv"))
safe_saveRDS_v2(well_summary, file.path(PUB, "well_summary_v2_clean_cells.rds"))
safe_fwrite_v2(flags, file.path(PUB, "well_survival_flags_v2.csv"))

# ---- console report ----
cat(sprintf("[v2_02] wells=%d | baseline wells/plate set={%s}\n", nrow(well_summary),
            paste(sort(unique(flags$n_base_wells)), collapse = ",")))
cat("[v2_02] flag tallies:\n")
print(flags[, .(low_retention = sum(flag_low_retention), low_count = sum(flag_low_count),
                ceiling_accum = sum(flag_ateam_ceiling_accum), floor_accum = sum(flag_ateam_floor_accum),
                plate_outlier = sum(flag_plate_outlier), singleton_baseline = sum(baseline_reference_is_singleton))])
cat("[v2_02] retention summary (all wells):\n"); print(summary(flags$retention))
cat(sprintf("[v2_02] entropy winsor-mean range across wells: [%.4f, %.4f]; logit winsor-mean range: [%.3f, %.3f]\n",
            min(well_summary$M_thickness_entropy_level_well_winsor_mean, na.rm = TRUE),
            max(well_summary$M_thickness_entropy_level_well_winsor_mean, na.rm = TRUE),
            min(well_summary$M_thickness_entropy_logit_well_winsor_mean, na.rm = TRUE),
            max(well_summary$M_thickness_entropy_logit_well_winsor_mean, na.rm = TRUE)))
cat("[v2_02] DONE\n")

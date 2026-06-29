#!/usr/bin/env Rscript
# 03_build_well_summaries.R - PHASE 03: per-well per-feature summaries + survival/retention QC.
# BLINDED tier: reads ONLY results/blinded/ artifacts (cell table + manifest); never the private key or
# raw MetaData. Every baseline/exclusion is DERIVED from blinded columns (matched_baseline_condition_id,
# solvent_regime, is_combination, eligible_for_dose_axis, within_regime_dose_rank) — NO private cond ids.
#
# Distinction preserved: a well's summary of a within-cell-dispersion FEATURE (e.g. median of
# A_within_cell_variance) = typical within-cell dispersion; the ACROSS-cell sd/mad/iqr/logit_sd of a
# feature = across-cell heterogeneity. Both emitted in long form (well x feature x stats).
#
# Inputs : results/blinded/02_cell_table.rds + results/blinded/01_blinded_condition_manifest.csv.
# Outputs: results/blinded/03_well_level_metrics.csv (long: well x feature) +
#          results/blinded/03_well_survival_flags.csv (per well: retention + flags).

.phase_script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
if (is.na(.phase_script_path) || !nzchar(.phase_script_path)) stop("Cannot resolve script path", call. = FALSE)
.phase_script_dir <- dirname(normalizePath(.phase_script_path, mustWork = TRUE))
source(file.path(.phase_script_dir, "_common.R"))
SCRIPT <- "03_build_well_summaries"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")
feat <- names(SPEC_FEATURES); EPS <- 1e-9

cells <- readRDS(file.path(OUT, "02_cell_table.rds"))
assert_or_stop(nrow(cells) == EXPECT$n_cells && uniqueN(cells$well_id) == EXPECT$n_wells &&
               uniqueN(cells$blind_condition_id) == EXPECT$n_conditions, "cell table dims off — re-run Phase 3")
assert_or_stop(all(MANIFEST_COLUMNS %in% names(cells)), "cell table is missing manifest schema columns")
# clamp float-noise negative within-cell variances to 0 before any min/quantile/positivity logic
for (f in c("A_within_cell_variance","M_within_cell_variance")) {
  v <- cells[[f]]; v[!is.na(v) & v < 0 & v > -EPS] <- 0; set(cells, j = f, value = v)
}

# ---- well cell counts + DERIVED baselines (from blinded columns only) ----
well_n <- cells[, .(n_cells_well = .N), by = well_id]
baseline_ids <- sort(unique(cells$matched_baseline_condition_id))
assert_or_stop(all(baseline_ids %in% cells$blind_condition_id),
               "a matched_baseline_condition_id is not itself a condition")
# base_cpw = mean cells/well over the BASELINE conditions' OWN wells, by (baseline, plate)
base_w  <- unique(cells[blind_condition_id %in% baseline_ids, .(blind_condition_id, plate_id, well_id)])
base_w  <- merge(base_w, well_n, by = "well_id")
base_cpw <- base_w[, .(base_cpw = mean(n_cells_well), n_base_wells = .N),
                   by = .(matched_baseline_condition_id = blind_condition_id, plate_id)]
assert_or_stop(all(base_cpw$n_base_wells %in% c(1L, 2L, 22L)),
               sprintf("baseline wells/plate not in {1,2,22}: %s", paste(sort(unique(base_cpw$n_base_wells)), collapse=",")))

# ---- per-well metadata + retention ----
wm <- unique(cells[, .(well_id, blind_condition_id, blind_compound_id, chemical_arity, analysis_role,
                       titrated_agent_count, constant_background_count, plate_id, dose_uM, solvent_regime,
                       background_id, eligible_for_dose_axis, eligible_for_transition_analysis,
                       eligible_for_local_slope, eligible_for_slope_ratio, analysis_status,
                       is_combination, matched_baseline_condition_id, within_regime_dose_rank)])
wm <- merge(wm, well_n, by = "well_id")
wm <- merge(wm, base_cpw, by = c("matched_baseline_condition_id","plate_id"), all.x = TRUE)
assert_or_stop(!anyNA(wm$base_cpw), "a well has no per-plate baseline (missing baseline well on that plate)")
wm[, retention := n_cells_well / base_cpw]
wm[, baseline_singleton := n_base_wells == 1L]
wm[, `:=`(
  baseline_reference_n_wells = n_base_wells,
  baseline_reference_is_singleton = n_base_wells == 1L,
  baseline_reference_method = "matched_condition_plate_mean_cells_per_well",
  baseline_reference_plate = plate_id,
  retention_reference_n_wells = n_base_wells,
  retention_reference_is_singleton = n_base_wells == 1L
)]

# ---- per (well, feature) summaries (long) ----
long <- melt(cells, id.vars = "well_id", measure.vars = feat, variable.name = "feature", value.name = "x")
long[, feature := as.character(feature)]
summ <- long[, {
  xv <- x[is.finite(x)]; q <- quantile(xv, c(.05,.25,.75,.95), names = FALSE, na.rm = TRUE)
  .(n_cells_well = .N, n_valid = length(xv), median = median(xv), mean = mean(xv), sd = sd(xv),
    mad = mad(xv), iqr = IQR(xv, na.rm = TRUE), q05 = q[1], q25 = q[2], q75 = q[3], q95 = q[4])
}, by = .(well_id, feature)]
summ[, cv := NA_real_]
summ[feature %in% CV_FEATURES & abs(mean) > EPS, cv := sd / abs(mean)]            # CV allowlist only
# logit-scale spread for bounded eccentricity feature(s) (ECC_BOUNDED), per (well, feature)
ml <- long[feature %in% ECC_BOUNDED, {
  xv <- x[is.finite(x)]; e <- 1e-4
  .(logit_sd = sd(qlogis(pmin(pmax(xv, e), 1 - e))))
}, by = .(well_id, feature)]
summ <- merge(summ, ml, by = c("well_id","feature"), all.x = TRUE)
summ <- merge(summ, wm[, .(well_id, blind_compound_id, blind_condition_id, chemical_arity, analysis_role,
                           titrated_agent_count, constant_background_count, plate_id, dose_uM,
                           background_id, solvent_regime, eligible_for_dose_axis,
                           eligible_for_transition_analysis, eligible_for_local_slope,
                           eligible_for_slope_ratio, analysis_status, is_combination,
                           baseline_reference_n_wells, baseline_reference_is_singleton,
                           baseline_reference_method, baseline_reference_plate,
                           retention_reference_n_wells, retention_reference_is_singleton)], by = "well_id")
setcolorder(summ, c("blind_compound_id","blind_condition_id","chemical_arity","analysis_role",
                    "titrated_agent_count","constant_background_count","plate_id","well_id","dose_uM",
                    "background_id","solvent_regime","eligible_for_dose_axis",
                    "eligible_for_transition_analysis","eligible_for_local_slope",
                    "eligible_for_slope_ratio","analysis_status","is_combination",
                    "baseline_reference_n_wells","baseline_reference_is_singleton",
                    "baseline_reference_method","baseline_reference_plate",
                    "retention_reference_n_wells","retention_reference_is_singleton",
                    "feature","n_cells_well","n_valid","median","mean","sd","mad","iqr",
                    "q05","q25","q75","q95","cv","logit_sd"))

# ---- reporter ceiling/floor accumulation (A_level, both ends) ----
afrac <- cells[, .(frac_A_ceiling = mean(A_level >= ATEAM_SAT_CEIL, na.rm = TRUE),
                   frac_A_floor   = mean(A_level <= ATEAM_SAT_FLOOR, na.rm = TRUE)), by = well_id]
wm <- merge(wm, afrac, by = "well_id")

# ---- plate-outlier (robust-z of well median; only for >= MINWELLS conditions; MAD==0 -> no flag) ----
mw <- dcast(summ[feature %in% c("A_level","M_level")], well_id ~ feature, value.var = "median")
mw <- merge(mw, wm[, .(well_id, blind_condition_id)], by = "well_id")
mw[, n_w := .N, by = blind_condition_id]
robz <- function(v) { s <- mad(v); if (!is.finite(s) || s == 0) rep(0, length(v)) else (v - median(v)) / s }
mw[, `:=`(zA = 0, zM = 0)]
mw[n_w >= PLATE_OUTLIER_MINWELLS, `:=`(zA = robz(A_level), zM = robz(M_level)), by = blind_condition_id]
mw[, flag_plate_outlier := n_w >= PLATE_OUTLIER_MINWELLS & (abs(zA) >= PLATE_OUTLIER_K | abs(zM) >= PLATE_OUTLIER_K)]
wm <- merge(wm, mw[, .(well_id, flag_plate_outlier)], by = "well_id")

# ---- incomplete-dose-series (regime-aware; compound-level, broadcast to wells) ----
elig <- wm[eligible_for_dose_axis == TRUE]
obs <- elig[, {
  g <- PUBLIC_REGIME_GRID[[solvent_regime[1]]]
  .(complete = if (is.null(g)) NA else all(g %in% within_regime_dose_rank))
}, by = .(blind_compound_id, solvent_regime)]
assert_or_stop(!anyNA(obs$complete), "eligible compound with an unexpected solvent_regime (no PUBLIC_REGIME_GRID key)")
inckey <- obs[complete == FALSE, paste(blind_compound_id, solvent_regime)]
wm[, flag_incomplete_series := paste(blind_compound_id, solvent_regime) %in% inckey]

# ---- per-well flags ----
wm[, `:=`(flag_low_retention        = retention < RETENTION_MIN,
          flag_low_count            = n_cells_well < MIN_CELLS_PER_WELL,
          flag_ateam_ceiling_accum  = frac_A_ceiling > ACCUM_TAU,
          flag_ateam_floor_accum    = frac_A_floor   > ACCUM_TAU)]
flags <- wm[, .(blind_compound_id, blind_condition_id, chemical_arity, analysis_role,
                titrated_agent_count, constant_background_count, plate_id, well_id, dose_uM,
                background_id, solvent_regime, eligible_for_dose_axis, eligible_for_transition_analysis,
                eligible_for_local_slope, eligible_for_slope_ratio, analysis_status, is_combination,
                n_cells_well, matched_baseline_condition_id, n_base_wells, base_cpw, retention,
                baseline_singleton, baseline_reference_n_wells, baseline_reference_is_singleton,
                baseline_reference_method, baseline_reference_plate,
                retention_reference_n_wells, retention_reference_is_singleton,
                frac_A_ceiling, frac_A_floor,
                flag_low_retention, flag_low_count, flag_ateam_ceiling_accum, flag_ateam_floor_accum,
                flag_plate_outlier, flag_incomplete_series)]
setorder(flags, blind_condition_id, plate_id, well_id)

# ---- gates ----
g <- list(); addg <- function(c, p, d = "") g[[length(g)+1]] <<- data.table(check=c, pass=isTRUE(p), detail=d)
addg("metrics_rows", nrow(summ) == EXPECT$n_wells * length(feat), sprintf("%d", nrow(summ)))
addg("flags_rows",   nrow(flags) == EXPECT$n_wells, sprintf("%d", nrow(flags)))
addg("baseline_ids_3", length(baseline_ids) == 3 && all(base_cpw$n_base_wells %in% c(1,2,22)),
     sprintf("%d ids", length(baseline_ids)))
addg("retention_finite", all(is.finite(flags$retention)), "")
addg("logit_sd_finite_for_bounded", all(is.finite(summ[feature %in% ECC_BOUNDED, logit_sd])), "")
addg("cv_only_allowlist", summ[!(feature %in% CV_FEATURES) & !is.na(cv), .N] == 0, "")
addg("anonymous_plate_ids", all(grepl("^Plate_[0-9]{2}$", flags$plate_id)), "")
addg("anonymous_background_ids", all(grepl("^BG_[0-9]{2}$", flags$background_id)), "")
addg("anonymous_solvent_regimes", all(grepl("^SolventRegime_[0-9]{2}$", flags$solvent_regime)), "")
gdt <- rbindlist(g)

log_line(SCRIPT, sprintf("metrics %d rows | flags %d wells | baselines {%s} | retention<0.6: %d | low-count: %d | ceiling-accum: %d | %d gates %d fail",
                         nrow(summ), nrow(flags), paste(base_cpw[, sprintf("%s/%s=%dw", matched_baseline_condition_id, plate_id, n_base_wells)][1:3], collapse=" "),
                         flags[flag_low_retention==TRUE,.N], flags[flag_low_count==TRUE,.N],
                         flags[flag_ateam_ceiling_accum==TRUE,.N], nrow(gdt), gdt[pass==FALSE,.N]))
cat("\n-- baseline wells/plate (derived) --\n"); print(base_cpw)
cat("\n-- flag tallies --\n")
print(flags[, .(low_retention=sum(flag_low_retention), low_count=sum(flag_low_count),
                ceiling=sum(flag_ateam_ceiling_accum), floor=sum(flag_ateam_floor_accum),
                plate_outlier=sum(flag_plate_outlier), incomplete=sum(flag_incomplete_series),
                singleton_baseline=sum(baseline_singleton))])
cat("\n-- gates --\n"); print(gdt)

fails <- gdt[pass == FALSE]
if (nrow(fails)) { log_line(SCRIPT, sprintf("FAIL: %d gates", nrow(fails)))
  stop(sprintf("PHASE 03 FAILED:\n%s", paste(sprintf("  - %s [%s]", fails$check, fails$detail), collapse="\n")), call.=FALSE) }
safe_fwrite(summ,  safe_public_path("03_well_level_metrics.csv"))    # fail-closed: write ONLY after all gates pass
safe_fwrite(flags, safe_public_path("03_well_survival_flags.csv"))
log_line(SCRIPT, "PASS: well summaries + survival flags written (baselines derived; denom from baseline-own wells)")
cat("\n== PHASE 03 PASSED ==\n")

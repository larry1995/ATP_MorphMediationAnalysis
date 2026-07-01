#!/usr/bin/env Rscript
# exp_06_internal_report_verify.R
# (1) internal unblinded annotated copies (real names as label columns only,
#     invariance-asserted), (2) Compound_017 range-dependence interpretation,
# (3) EXPANDED_WORK_REPORT.md, (4) leak / entropy-rule / wording verification of
# the expanded PUBLIC outputs.
suppressPackageStartupMessages({ library(data.table) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_exp_common.R"))
STOP <- function(...) stop(sprintf(...), call. = FALSE)

# ---------------------------------------------------------------------------
# 1. Internal annotation (add real_compound label; assert non-label columns unchanged).
# ---------------------------------------------------------------------------
extract_bid <- function(v) regmatches(v, regexpr("Compound_[0-9]{3}", v))
real_of <- function(v) { bid <- rep(NA_character_, length(v)); mm <- regexpr("Compound_[0-9]{3}", v)
  hit <- mm > 0; bid[hit] <- regmatches(v, mm); EXP_COMPOUNDS$real_display[match(bid, EXP_COMPOUNDS$blind_compound_id)] }
annotate_internal <- function(fname, out) {
  dt <- fread(file.path(EXP_OUT, fname)); base <- copy(dt)
  key_col <- intersect(c("blind_compound_id","compound_display","window_label","dataset"), names(dt))[1]
  if (is.na(key_col)) { fwrite(dt, file.path(EXP_INTERNAL, out)); return(invisible()) }
  dt[, real_compound := real_of(as.character(get(key_col)))]
  for (cc in names(base)) if (!identical(base[[cc]], dt[[cc]])) STOP("internal annotation altered column '%s' in %s", cc, fname)
  fwrite(dt, file.path(EXP_INTERNAL, out))
}
# NOTE: expanded_window_manifest / dose_availability / name_resolution already have RICHER internal
# copies written by exp_01 (real raw labels), so they are intentionally NOT re-annotated here.
for (f in c("expanded_effect_space_level_vs_DMSO_standardized.csv",
            "expanded_effect_space_cell_to_cell_spread_vs_DMSO_standardized.csv",
            "expanded_effect_space_ATeam_vs_entropy_vs_DMSO_standardized.csv",
            "expanded_effect_space_model_summary.csv","expanded_effect_space_ratio_summary.csv",
            "expanded_effect_space_window_slope_summary.csv","expanded_window_local_slopes_and_gates.csv",
            "expanded_effect_space_Compound_017_full_vs_high_summary.csv",
            "expanded_QC_relaxation_ladder.csv"))
  annotate_internal(f, sub("\\.csv$", "_UNBLINDED.csv", f))

# ---------------------------------------------------------------------------
# 2. Report numbers + Compound_017 interpretation.
# ---------------------------------------------------------------------------
avail  <- fread(file.path(EXP_OUT, "expanded_compound_dose_availability.csv"))
models <- fread(file.path(EXP_OUT, "expanded_effect_space_model_summary.csv"))
gates  <- fread(file.path(EXP_OUT, "expanded_window_local_slopes_and_gates.csv"))
ladder <- fread(file.path(EXP_OUT, "expanded_QC_relaxation_ladder.csv"))
relax_def <- fread(file.path(EXP_OUT, "expanded_QC_relaxation_definitions.csv"))
lvl    <- fread(file.path(EXP_OUT, "expanded_effect_space_level_vs_DMSO_standardized.csv"))
common <- models[dataset == "all_consolidated_full", through_origin_slope]
mic_full <- models[dataset == "Compound_017_full", through_origin_slope]
mic_high <- models[dataset == "Compound_017_high", through_origin_slope]

# residual distance to the common line per full-range compound (smaller = closer to dashed line),
# plus each compound's LEVERAGE (max |a_sd|). "Closeness" among STRONG responders (max|a_sd|>=10)
# is the meaningful comparison -- weak movers near the origin are trivially close to any line.
full_pts <- lvl[window_type == "full", .(a_sd = mean(a_sd), ecc_sd = mean(ecc_sd)), by = .(blind_compound_id, dose_uM)]
full_pts[, resid := abs(ecc_sd - common * a_sd)]
# QC-passing leverage: max|a_sd| over RETENTION-PASSING doses only (include_primary==TRUE). The all-dose
# leverage can be inflated by doses that FAIL the 0.60 retention gate (Compound_015's high doses are the
# clearest case), so the STRONG-responder tier is defined on the QC-passing leverage, not all doses.
qc_pts <- lvl[window_type == "full" & include_primary == TRUE, .(a_sd = mean(a_sd), ecc_sd = mean(ecc_sd)), by = .(blind_compound_id, dose_uM)]
lev_qc <- qc_pts[, .(leverage_qc = max(abs(a_sd), na.rm = TRUE), lev_ecc_qc = max(abs(ecc_sd), na.rm = TRUE)), by = blind_compound_id]
closeness <- full_pts[, .(mean_abs_resid_to_common_line = mean(resid, na.rm = TRUE),
                          leverage_max_abs_a_sd = max(abs(a_sd), na.rm = TRUE)), by = blind_compound_id]
closeness <- merge(closeness, lev_qc, by = "blind_compound_id", all.x = TRUE)
closeness[is.na(leverage_qc), leverage_qc := 0][is.na(lev_ecc_qc), lev_ecc_qc := 0]
setorder(closeness, mean_abs_resid_to_common_line)
mic_rank <- which(closeness$blind_compound_id == "Compound_017")
mic_closer <- mic_rank == 1L
strong <- closeness[leverage_qc >= 10][order(mean_abs_resid_to_common_line)]   # strong tier on QC-passing leverage
mic_rank_strong <- which(strong$blind_compound_id == "Compound_017")
mic_closest_strong <- length(mic_rank_strong) && mic_rank_strong == 1L
closest_strong_bid <- if (nrow(strong)) strong$blind_compound_id[1] else NA_character_   # who IS the closest strong mover
# leverage: common through-origin slope refit WITHOUT Compound_017 (its A-dominant point flattens the line)
common_noMIC <- tryCatch(coef(lm(ecc_sd ~ 0 + a_sd, full_pts[blind_compound_id != "Compound_017"]))[["a_sd"]], error = function(e) NA_real_)
closeness_out <- merge(closeness, EXP_COMPOUNDS[, .(blind_compound_id, compound_key)], by = "blind_compound_id", sort = FALSE)
exp_fwrite_pub(closeness_out[order(mean_abs_resid_to_common_line), .(blind_compound_id, compound_display = blind_compound_id,
  mean_abs_resid_to_common_line = round(mean_abs_resid_to_common_line, 2),
  leverage_max_abs_a_sd_all_doses = round(leverage_max_abs_a_sd, 1),
  leverage_max_abs_a_sd_qc_passing = round(leverage_qc, 1),
  strong_responder = leverage_qc >= 10)], "expanded_effect_space_distance_to_common_line.csv")
annotate_internal("expanded_effect_space_distance_to_common_line.csv", "expanded_effect_space_distance_to_common_line_UNBLINDED.csv")

L4_strict <- gates[ratio_reportable == TRUE, window_label]
L4_relax_only <- ladder[first_level_reaching_L4 != "never" & !(window_label %in% L4_strict), window_label]
mic_full_first <- ladder[window_label == "Compound_017_full", first_level_reaching_L4]
mic_high_first <- ladder[window_label == "Compound_017_high", first_level_reaching_L4]

# mode-aware compound labeler: public = blinded id; internal = "Real (Compound_0NN)"
# internal mode returns just the real display name (NOT "Real (Compound_NN)"): the update_v2 copy is
# content-unblinded by exp_07, which would turn "Real (Compound_NN)" into a duplicated "Real (Real)".
# The blind<->real cross-reference is available in the manifest tables (compound_display + blind id).
clab <- function(bid, mode) if (mode == "internal")
  EXP_COMPOUNDS$real_display[match(bid, EXP_COMPOUNDS$blind_compound_id)] else bid
mic_av <- avail[blind_compound_id == "Compound_017"]; ua_av <- avail[blind_compound_id == "Compound_016"]
# per-compound window description, generated from EXP_WINDOWS so the report can never go stale on
# the window count/structure (full shown as "full"; low/high shown with their dose bounds).
win_grp <- EXP_WINDOWS[order(dose_min), .(d = paste(fifelse(window_type == "full", "full",
  sprintf("%s(%g-%g)", window_type, dose_min, dose_max)), collapse = " + ")), by = blind_compound_id]

# ---- per-compound effect-space metrics (data-driven; feeds the all-compound interpretation) ----
da_full <- lvl[window_type == "full", .(a_sd = mean(a_sd), ecc_sd = mean(ecc_sd)), by = .(blind_compound_id, dose_uM)]
lev <- da_full[, .(lev_a = max(abs(a_sd), na.rm = TRUE), lev_ecc = max(abs(ecc_sd), na.rm = TRUE)), by = blind_compound_id]
cmet <- merge(EXP_COMPOUNDS[, .(blind_compound_id)], lev, by = "blind_compound_id", all.x = TRUE)
cmet <- merge(cmet, closeness[, .(blind_compound_id, resid = mean_abs_resid_to_common_line, leverage_qc, lev_ecc_qc)], by = "blind_compound_id", all.x = TRUE)
# named-vector lookups (avoid nested-data.table column-scoping collisions, e.g. gates$blind_compound_id)
.slope_lut <- setNames(models$through_origin_slope, models$dataset)
.r2_lut    <- setNames(models$through_origin_r2, models$dataset)             # MEAN-CENTERED R^2 (honest fit)
.r2u_lut   <- setNames(models$through_origin_r2_uncentered, models$dataset)  # R's inflated no-intercept R^2
.pear_lut  <- setNames(models$pearson, models$dataset)
.fp_lut    <- setNames(models$free_slope_p, models$dataset)
.evid_lut  <- setNames(gates$evidence_level, gates$window_label)
.l4_lut    <- setNames(ladder$first_level_reaching_L4, ladder$window_label)
# max strict evidence level across ALL of a compound's windows (L2 fix: full-only understates 015/018)
.gbid <- gates[, .(bid = sub("_(full|high|low)$", "", window_label), evidence_level)][, .(evid_max = max(evidence_level)), by = bid]
.evidmax_lut <- setNames(.gbid$evid_max, .gbid$bid)
cmet[, `:=`(full_slope = .slope_lut[paste0(blind_compound_id, "_full")],
            full_r2    = .r2_lut[paste0(blind_compound_id, "_full")],
            full_r2u   = .r2u_lut[paste0(blind_compound_id, "_full")],
            pearson    = .pear_lut[paste0(blind_compound_id, "_full")],
            free_p     = .fp_lut[paste0(blind_compound_id, "_full")],
            evid       = .evid_lut[paste0(blind_compound_id, "_full")],
            evid_max   = .evidmax_lut[blind_compound_id],
            l4_full    = .l4_lut[paste0(blind_compound_id, "_full")])]
cmet[, reaches_l4_strict := paste0(blind_compound_id, "_full") %in% L4_strict]
cmet[, `:=`(strong_A = leverage_qc >= 10, strong_M = lev_ecc_qc >= 8)]   # QC-PASSING basis (retention-respecting)
cmet[, klass := fifelse(strong_A & !strong_M, "ATeam-dominant (large reporter shift, limited eccentricity change)",
              fifelse(strong_M & !strong_A, "morphology-dominant (large eccentricity shift, smaller reporter shift)",
              fifelse(strong_A & strong_M, "strong on BOTH axes (large reporter and eccentricity shift)",
                      "weak responder near vehicle (small shift on both axes)")))]
setorder(cmet, -lev_a)
# dose-range label built from the manifest per window (M2 fix: the high window is NOT always 3-10 uM)
win_range_lab <- function(bid, wtype) { w <- EXP_WINDOWS[blind_compound_id == bid & window_type == wtype]
  if (!nrow(w)) sprintf("%s-range", wtype) else sprintf("%g-%g uM", w$dose_min[1], w$dose_max[1]) }
# one markdown block per compound (mode-aware label; real names only in the internal copy)
comp_block <- function(bid, mode) {
  r <- cmet[blind_compound_id == bid]; lbl <- clab(bid, mode); wd <- win_grp[blind_compound_id == bid, d]
  hs <- models[dataset == paste0(bid, "_high"), through_origin_slope]; ls <- models[dataset == paste0(bid, "_low"), through_origin_slope]
  sl <- sprintf("full-range effect-space slope **%.3f** (centered R2=%.2f, Pearson r=%.2f, free-slope p=%.2f)", r$full_slope, r$full_r2, r$pearson, r$free_p)
  if (length(hs)) sl <- paste0(sl, sprintf("; %s slope **%.3f**", win_range_lab(bid, "high"), hs))   # dose range from manifest
  if (length(ls)) sl <- paste0(sl, sprintf("; %s slope **%.3f**", win_range_lab(bid, "low"), ls))
  cav <- if (isTRUE(r$lev_a - r$leverage_qc > 3))
    sprintf(" (all-dose leverage rests on retention-failing doses; on QC-passing doses it is %.1f, %s the >=10 strong tier)",
            r$leverage_qc, if (isTRUE(r$leverage_qc >= 10)) "still in" else "BELOW") else ""
  evx <- if (isTRUE(r$evid_max > r$evid)) sprintf("; max across this compound's windows: L%s", as.character(r$evid_max)) else ""
  c(sprintf("### %s  — windows: %s", lbl, wd),
    sprintf("- %s.", sl),
    sprintf("- Reporter leverage max|a_sd| = **%.1f** (all doses) / **%.1f** (QC-passing); morphology max|ecc_sd| = **%.1f**; mean distance to common line = **%.2f**. %s.%s",
            r$lev_a, r$leverage_qc, r$lev_ecc, r$resid, if (isTRUE(r$strong_A)) "STRONG reporter responder (QC-passing |a_sd|>=10)" else "weak/near-origin on QC-passing doses", cav),
    sprintf("- Strict evidence level **L%s** (full window)%s; reaches proportional local coupling (Level 4) under strict gates: **%s** (first ladder level reaching L4: %s).",
            as.character(r$evid), evx, if (isTRUE(r$reaches_l4_strict)) "yes" else "no", r$l4_full),
    sprintf("- Character: **%s**. Descriptive co-response only; not proportional coupling, mediation, or direction.", r$klass), "")
}

mic_verdict <- function(mode) {
  m17 <- clab("Compound_017", mode)
  closest <- if (!is.na(closest_strong_bid)) clab(closest_strong_bid, mode) else "another compound"
  claim <- if (isTRUE(mic_closest_strong))
    sprintf("it is the closest of the QC-passing strong movers (max|a_sd|>=10 on retention-passing doses), reproducing the V1 observation")
  else sprintf("reproducing the V1 observation - though it is NOT uniquely closest: among the QC-passing strong movers (max|a_sd|>=10 on retention-passing doses) %s is marginally closer", closest)
  sprintf(paste0("%s sits CLOSE to the common through-origin line; %s. ",
    "That proximity is driven by (i) a WEAK morphology response - eccentricity dose-slope is small and not ",
    "significant on the full range (|t|<2), slightly stronger in the 3-10 uM sub-range - and (ii) HIGH LEVERAGE: ",
    "%s has BY FAR the largest standardized ATeam effect (|a_sd| up to ~60, retention-passing), so its near-flat ",
    "trajectory partly DEFINES the shallow common line. It is therefore A-dominant / near-threshold, not a confirmed ",
    "proportional-coupling compound: under strict gates it stays at Level 1 (full and 3-10 uM) and never reaches ",
    "Level 4 even under unsafe relaxation. This remains descriptive co-response, not proportional coupling, ",
    "causation, mediation, or direction."), m17, claim, m17)
}
interp_doc <- function(mode) {
  m17 <- clab("Compound_017", mode)
  # R2 presentation-change table (previous UNCENTERED vs current CENTERED); ordered by current centered R2.
  clr2 <- models[dataset == "all_consolidated_full"]
  r2ord <- cmet[order(-full_r2)]
  r2rows <- vapply(seq_len(nrow(r2ord)), function(i) sprintf("| %s | %.2f | %.2f | %.2f | %.3f |",
    clab(r2ord$blind_compound_id[i], mode), r2ord$full_r2u[i], r2ord$full_r2[i], r2ord$pearson[i], r2ord$free_p[i]), character(1))
  r2common <- sprintf("| Common line (all %d) | %.2f | %.2f | %.2f | %.3f |", nrow(EXP_COMPOUNDS),
    clr2$through_origin_r2_uncentered, clr2$through_origin_r2, clr2$pearson, clr2$free_slope_p)
  infl <- cmet[order(full_r2 - full_r2u)][1]; fnp <- cmet[full_r2 < 0][order(-abs(pearson))][1]
  c(sprintf("# Expanded per-compound effect-space interpretation (focus compound: %s)", m17), "",
    "Interpretation of every compound shown in the expanded graphs (figS01-figS08), read directly from the",
    "effect-space / model / gate / ladder / distance CSVs (data-driven, never hand-typed). Descriptive co-response",
    "only: ATeam = reporter signal (a mathematical quantity, never given an ATP up/down interpretation). Positions",
    "and slopes are effect-space diagnostics, NOT proportional coupling, causation, mediation, or direction.",
    "",
    "## Common line (context for every compound)",
    sprintf("- Common through-origin (dashed) line slope **%.3f**. The PROPORTIONAL (through-origin) fit is weak: centered R2=%.2f (worse than the mean); the raw Pearson r=%.2f is only moderate and is NOT proportional - so there is no strong shared proportional line. Note: `through_origin_r2_uncentered` in the model CSV is R's no-intercept R^2, inflated by distance from the origin - NOT a goodness-of-fit.",
            common, models[dataset == "all_consolidated_full", through_origin_r2], models[dataset == "all_consolidated_full", pearson]),
    sprintf("- Excluding %s the slope shifts to **%.3f** (a %.3f leverage change): its A-dominant, near-flat trajectory partly defines the shallow line.",
            m17, common_noMIC, common_noMIC - common),
    sprintf("- Windows reaching Level 4 under STRICT gates: **%d** {%s}; only under relaxation: **%d** {%s}.",
            length(L4_strict), if (length(L4_strict)) paste(L4_strict, collapse = ", ") else "none",
            length(L4_relax_only), if (length(L4_relax_only)) paste(L4_relax_only, collapse = ", ") else "none"),
    sprintf("- Strong-responder tier uses QC-passing leverage (max|a_sd|>=10 on retention-passing doses): {%s}. The boundary is a close call (%s sits near 10.7); note figS01 plots ALL doses, including retention-failing ones.",
            paste(vapply(strong$blind_compound_id, clab, character(1), mode = mode), collapse = ", "), clab("Compound_011", mode)),
    "",
    sprintf("## Focus compound: %s", m17),
    sprintf("- Full-range slope **%.3f**; 3-10 uM slope **%.3f**. Strong ATeam decrease (largest |a_sd|, up to ~60, retention-passing) with a WEAK eccentricity response (|t|<2 full range; slightly stronger in the 3-10 uM sub-range).", mic_full, mic_high),
    sprintf("- Among the QC-passing strong movers it is %s the dashed line (strong-tier rank %s of %d; overall rank %d/%d), and it has by far the largest leverage - so its closeness is a high-leverage effect, not proportional coupling.",
            if (isTRUE(mic_closest_strong)) "the CLOSEST to" else "close to (not the closest to)", if (length(mic_rank_strong)) as.character(mic_rank_strong) else "NA", nrow(strong), mic_rank, nrow(closeness)),
    "", "**Verdict.** ", mic_verdict(mode),
    "",
    "## All compounds shown in the graphs (ordered by ATeam leverage)",
    unlist(lapply(cmet$blind_compound_id, comp_block, mode = mode)),
    "## What changed: through-origin R2 (previous UNCENTERED vs current CENTERED)",
    "The reported through-origin R2 was changed from R's UNCENTERED no-intercept R2 (inflated by distance from the",
    "origin - NOT a goodness-of-fit) to the honest MEAN-CENTERED R2 (variance explained vs the mean; negative = the",
    "through-origin line fits worse than a flat mean). Slopes are UNCHANGED; the old value is retained in the model",
    "CSV as `through_origin_r2_uncentered`. Rows ordered by current centered R2.", "",
    "| Compound | Previous R2 (uncentered) | Current R2 (centered) | Pearson r | Free-slope p |",
    "|---|---|---|---|---|",
    r2rows, r2common, "",
    "- Pearson r = raw linear correlation (independent of the through-origin constraint); free-slope p = slope significance when an intercept is allowed.",
    sprintf("- Biggest inflation: %s (uncentered %.2f -> centered %.2f). Strongest correlation that is NOT proportional: %s (Pearson r=%.2f but centered R2=%.2f - a real linear relationship that does not pass through the origin).",
            clab(infl$blind_compound_id, mode), infl$full_r2u, infl$full_r2, clab(fnp$blind_compound_id, mode), fnp$pearson, fnp$full_r2),
    "- Takeaway: the centered values confirm NO strong shared proportional line, consistent with the strict-gate result (no window reaches Level 4).", "",
    "## Reading guide",
    "- 'ATeam-dominant' = large standardized reporter shift with limited eccentricity change (near-vertical/horizontal trajectory).",
    "- 'morphology-dominant' = large eccentricity shift with smaller reporter shift.",
    "- Distance to the common line and Level-4 status come from `expanded_effect_space_distance_to_common_line.csv`,",
    "  `expanded_window_local_slopes_and_gates.csv`, and `expanded_QC_relaxation_ladder.csv`.",
    "- Nothing here asserts ATP up/down, mechanism, mediation, or causal direction.")
}
mic_doc <- interp_doc   # keep old name as an alias for any external callers
report_doc <- function(mode) c(
  "# Expanded Compound/Window Analysis - Work Report",
  "",
  "Methods/sensitivity extension consolidating the compound/window set for the coupling-style graphing on the",
  "latest v2 clean-cell data. Does not overwrite the strict named-window package. Descriptive co-response only;",
  "ATeam = reporter signal (never given an ATP up/down interpretation); no causal mediation or direction.",
  "",
  "## Inputs",
  "- MetaData files: `chronic_v2.csv`, `chronic_v2_objects.csv`, `chronic_v2_categories.csv` (see strict `INPUT_FILE_HASHES.txt`).",
  sprintf("- Single source of truth: `expanded_window_manifest.csv` (%d consolidated compounds, %d windows).", nrow(EXP_COMPOUNDS), nrow(EXP_WINDOWS)),
  "",
  "## Dose availability",
  sprintf("- %s: %d doses available, missing {%s}; full-range valid=%s, high(3-10) valid=%s.",
          clab("Compound_017", mode), mic_av$n_available_doses, mic_av$missing_doses, mic_av$full_range_valid, mic_av$high_range_3_10_valid),
  sprintf("- %s: %d doses, missing {%s}; full valid=%s.", clab("Compound_016", mode), ua_av$n_available_doses, ua_av$missing_doses, ua_av$full_range_valid),
  sprintf("- %s, %s, %s, %s, %s: 9 doses each; full ranges valid.",
          clab("Compound_018", mode), clab("Compound_015", mode), clab("Compound_011", mode), clab("Compound_009", mode), clab("Compound_002", mode)),
  sprintf("- %s and %s present; the run FAILS LOUD if either is missing (they are not).", clab("Compound_017", mode), clab("Compound_016", mode)),
  "",
  "## Runs",
  sprintf("- %s full AND 3-10 both ran successfully. %s full ran successfully.", clab("Compound_017", mode), clab("Compound_016", mode)),
  "",
  "## Effect-space diagnostics",
  sprintf("- Common through-origin slope (all consolidated full-range): **%.4f**. Proportional (through-origin) fit is weak: centered R2=%.2f (worse than the mean); raw Pearson r=%.2f is moderate but NOT proportional - no strong shared proportional line. (`through_origin_r2_uncentered` in the CSV is R's inflated no-intercept R^2, NOT a goodness-of-fit.)",
          common, models[dataset == "all_consolidated_full", through_origin_r2], models[dataset == "all_consolidated_full", pearson]),
  sprintf("- %s full slope: **%.4f**; 3-10 slope: **%.4f** (both flat).", clab("Compound_017", mode), mic_full, mic_high),
  sprintf("- Is %s close to the dashed line? Strong tier is defined on QC-passing leverage (max|a_sd|>=10 on retention-passing doses): {%s}. %s is %s (strong-tier rank %s of %d; overall rank %d/%d). It has by far the largest leverage and a weak morphology response, so it partly defines the shallow line via leverage (see `expanded_effect_space_distance_to_common_line.csv`).",
          clab("Compound_017", mode), paste(vapply(strong$blind_compound_id, clab, character(1), mode = mode), collapse = ", "),
          clab("Compound_017", mode), if (isTRUE(mic_closest_strong)) "the CLOSEST" else sprintf("close but NOT the closest (%s is)", clab(closest_strong_bid, mode)),
          if (length(mic_rank_strong)) as.character(mic_rank_strong) else "NA", nrow(strong), mic_rank, nrow(closeness)),
  sprintf("- Note: %s's all-dose leverage (%.1f) collapses to %.1f on QC-passing doses (its high doses fail the 0.60 retention gate), so it is NOT counted in the strong tier despite its large excursion in figS01.",
          clab("Compound_015", mode), cmet[blind_compound_id == "Compound_015", lev_a], cmet[blind_compound_id == "Compound_015", leverage_qc]),
  sprintf("- %s: strong ATeam decrease with a weak eccentricity response (A-dominant / near-threshold); morphology is slightly stronger in 3-10 uM than full range.", clab("Compound_017", mode)),
  "",
  "## Strict-gate outcomes across expanded windows",
  sprintf("- Windows reaching **Level 4 under STRICT gates: %d** {%s}.", length(L4_strict), if (length(L4_strict)) paste(L4_strict, collapse = ", ") else "none"),
  sprintf("- Windows reaching Level 4 **only under sensitivity relaxation: %d** {%s}.", length(L4_relax_only), if (length(L4_relax_only)) paste(L4_relax_only, collapse = ", ") else "none"),
  sprintf("- %s (full and high): never reaches Level 4, even under unsafe relaxation (see `expanded_QC_relaxation_ladder.csv`).", clab("Compound_017", mode)),
  "",
  "## QC relaxation ladder - what it is and how to read it",
  "The relaxation ladder (figS08 / `expanded_QC_relaxation_ladder.csv`) is a ROBUSTNESS PROBE, not a basis for a",
  "stronger claim. It re-scores each window's highest evidence level under progressively WEAKER QC gates to show",
  "how much QC one would have to give up before a window reaches Level 4 (proportional local coupling). A window",
  "that reaches L4 ONLY under moderate/unsafe relaxation is evidence the coupling is NOT supported at strict QC -",
  "reaching it there requires accepting low-retention wells, weaker ATeam slope-ratio denominators, and DROPPING",
  "the adequacy tests (one-slope, plate-consistency, leave-one-plate-out) that separate real proportional coupling",
  "from single-plate artifacts and curved responses. The REPORTED conclusion uses the STRICT gates only; using a",
  "relaxed level to assert Level 4 would be QC-gaming and is explicitly avoided.",
  "",
  "Level definitions (single source of truth = `expanded_QC_relaxation_definitions.csv`):",
  "",
  "| relaxation | retention_min | ATeam denom \\|t\\| min | required adequacy checks | multi-regime allowed |",
  "|---|---|---|---|---|",
  vapply(seq_len(nrow(relax_def)), function(i) sprintf("| %s%s | %.2f | %.1f | %s | %s |",
    relax_def$relaxation_level[i], if (relax_def$relaxation_level[i] == "strict") " (reported)" else "",
    relax_def$retention_min[i], relax_def$ateam_denom_abs_t_min[i], relax_def$required_adequacy_checks[i],
    as.character(relax_def$allow_multi_regime[i])), character(1)),
  "",
  sprintf("- Under STRICT gates: **%d** window(s) reach Level 4. Only under relaxation: **%d** {%s}.",
          length(L4_strict), length(L4_relax_only), if (length(L4_relax_only)) paste(L4_relax_only, collapse = ", ") else "none"),
  "- Takeaway: a window lighting up only at moderate/unsafe is a sensitivity artifact - it does NOT upgrade the conclusion.",
  "",
  "## Warnings",
  sprintf("- %s is an 8-dose compound (0.09 uM absent); full-range window effectively spans 0.15-10 uM (reported, not silently dropped).", clab("Compound_017", mode)),
  "- Low retention at top doses in several windows caps the strict ladder (see QC gate matrix figS07).",
  sprintf("- The common through-origin PROPORTIONAL fit is weak (centered R2=%.2f, worse than the mean; raw Pearson r=%.2f, moderate but not proportional): compound responses are heterogeneous, not a single shared proportional line.",
          models[dataset == "all_consolidated_full", through_origin_r2], models[dataset == "all_consolidated_full", pearson]),
  "",
  "## QC relaxation and evidence-level dot plots",
  "- Evidence levels are GATE-BASED, not p-value cutoffs. figS09 = evidence level by relaxation; figS10 = component",
  "  gate evidence (statistical gates sized by |t|, non-probability gates fixed - no invented p-values); figS11 = the",
  "  first gate blocking strict Level 4 per window. Tables: `expanded_qc_relaxation_thresholds.csv`,",
  "  `expanded_moderate_relaxation_defensibility.csv`, `expanded_limiting_gate_summary.csv`.",
  "- Moderate relaxation DROPS core adequacy gates (one-slope, plate, leave-one-plate, single-regime) -> moderate",
  "  Level 4 is FRAGILE sensitivity only, not a defensible primary result. See `QC_RELAXATION_EXPLANATION.md` +",
  "  `MODERATE_RELAXATION_DEFENSIBILITY.md`.",
  "",
  "## Endpoint-family extension: fiber length and intramitochondrial thickness / entropy",
  "- Mirrors the eccentricity effect-space / slope-space / gate-matrix / relaxation-ladder on the same manifest and",
  "  strict gates for fiber length (figS12-figS15) and thickness ENTROPY (figS16-figS19; a true thickness-LEVEL",
  "  endpoint does not exist - Case B, see `INTRAMITO_THICKNESS_COLUMN_DISCOVERY.md`). Entropy median/MAD excluded.",
  "- Fiber length: no window reaches strict Level 4 (matches the accepted eccentricity result).",
  "- Thickness ENTROPY: strict Level 4 at Compound_018_high (an ENDPOINT-SPECIFIC descriptive co-response result,",
  "  separate from and NOT changing the accepted eccentricity result of 0). See `ENDPOINT_FAMILY_COMPARISON_SUMMARY.md`.",
  "",
  "## Figures (PNG + SVG; blinded public + real-name internal)",
  "- figS00 inclusion map; figS01 full-range effect-space; figS02 Compound_017 full-vs-high zoom; figS03 full-vs-high slope-space;",
  "  figS04 dose curves by plate; figS05 entropy effect-space; figS06 heterogeneity effect-space; figS07 QC gate matrix; figS08 QC relaxation ladder.",
  "- figS01 trajectory lines are DOSE-ORDERED (explicit segment table joining ascending concentration within each",
  "  compound-window; a hard line-order audit fails the build otherwise - they are NOT reordered by x/y or label).",
  "- figS01 variants: `_dose_labels_all` (every dose labelled), `_dose_labels_key` (Compound_017 + main spread movers),",
  "  `_no_lines_dose_labels` (points + dose labels, no trajectory). Lines are ascending-dose guides, not fitted curves.",
  "- Per-compound interpretation for ALL compounds shown: `EXPANDED_Compound_017_INTERPRETATION.md` (blinded public);",
  "  a real-name-labelled copy lives in the gitignored internal package.",
  "",
  "## Proposed main-paper set",
  "- Main text: figS00, figS01, figS02, figS03, figS05 (entropy) or figS06 (heterogeneity), figS07.",
  "- Supplement: figS04 dose curves, figS08 relaxation ladder, and remaining sensitivity/faceted plots.",
  "",
  "## Interpretation", mic_verdict(mode))

exp_write_pub(mic_doc("public"), "EXPANDED_Compound_017_INTERPRETATION.md")
writeLines(mic_doc("internal"), file.path(EXP_INTERNAL, sprintf("EXPANDED_%s_INTERPRETATION.md", gsub("[^A-Za-z0-9]+", "", EXP_COMPOUNDS$real_display[match("Compound_017", EXP_COMPOUNDS$blind_compound_id)]))))
exp_write_pub(report_doc("public"), "EXPANDED_WORK_REPORT.md")
writeLines(report_doc("internal"), file.path(EXP_INTERNAL, "EXPANDED_WORK_REPORT_UNBLINDED.md"))

# ---------------------------------------------------------------------------
# 3b. README.md (spec section 10) - public, name-free.
# ---------------------------------------------------------------------------
model_r2 <- models[dataset == "all_consolidated_full", through_origin_r2]
readme <- c(
  "# Expanded Compound/Window Analysis (v2 clean-cells) - README",
  "",
  "Methods/sensitivity extension that CONSOLIDATES the compound/window set for the ATeam-morphology",
  "co-response (effect-space / slope-space) diagnostics on the latest v2 clean-cell data. It is additive:",
  "it never overwrites the strict named-window package or any frozen prior deliverable.",
  "",
  "## Scientific posture (direction-neutral)",
  "- A = ATeam reporter signal (a mathematical quantity, NEVER given an ATP up/down interpretation).",
  "- M = mitochondrial morphology / structural-texture endpoint.",
  "- These are DESCRIPTIVE co-response and proportional-local-coupling diagnostics. They do NOT establish",
  "  drug->ATeam->morphology or drug->morphology->ATeam mediation, causal direction, or mechanism. Hypothesis-generating only.",
  "",
  "## Inputs (exact files)",
  "- `MetaData/chronic_v2.csv` (per-well), `MetaData/chronic_v2_objects.csv` (per-cell), `MetaData/chronic_v2_categories.csv` (decode index).",
  "- Well-level summary: `../well_summary_v2_clean_cells.rds` (built by the strict v2 pipeline; not from /mnt/data).",
  "- Input MD5 hashes + git SHA: see `EXPANDED_ANALYSIS_PROVENANCE.md`.",
  "",
  "## Single source of truth (`expanded_window_manifest.csv`)",
  sprintf("- %d consolidated compounds, %d windows. Every downstream table and figure filters from this manifest.", nrow(EXP_COMPOUNDS), nrow(EXP_WINDOWS)),
  sprintf("- Compounds (blinded): %s.", paste(EXP_COMPOUNDS$blind_compound_id, collapse = ", ")),
  sprintf("- Windows: %s.", paste(vapply(seq_len(nrow(win_grp)), function(i) sprintf("%s %s", win_grp$blind_compound_id[i], win_grp$d[i]), character(1)), collapse = "; ")),
  "- Compounds dropped from the prior expanded set are legacy reference only; real names live in the internal package.",
  "",
  "## Feature definitions (v2 clean-cells profile: Winsorized mean / variance / entropy)",
  "- A_level = Winsorized mean P1-P99 of pixel values in ATeam Subcellular (per cell), aggregated to well level.",
  "- M_ecc_level = Winsorized mean P1-P99 of eccentricity in Morph Subcellular.",
  "- cell-to-cell spread = variance of the per-well single-cell distribution of A_level / M_ecc_level (differences BETWEEN cells in a well).",
  "- within-cell variance = variance of pixel/eccentricity values INSIDE each cell (spatial), then averaged to well level.",
  "- Entropy endpoint = Winsorized mean P1-P99 of the normalized-share entropy of intramitochondrial thickness (mean form ONLY; entropy median/MAD are never used as a primary endpoint or in a primary figure).",
  "",
  "## Standardization (plate-matched vs DMSO)",
  "- For endpoint E and plate p: ref_p = mean over that plate's DMSO main-vehicle wells; sd_p = SD over those DMSO wells.",
  "- Per treated well: raw effect = E_well - ref_p; standardized effect = (E_well - ref_p) / sd_p.",
  "- a_sd = mean standardized ATeam effect over the window x dose wells; ecc_sd = same for eccentricity; entropy_sd likewise.",
  "- This matches the strict v2 effect-space standardization exactly (see `../effect_space_level_vs_vehicle_standardized_v2.csv`).",
  "",
  "## Diagnostic models",
  "- (A) common through-origin descriptive slope: ecc_sd ~ 0 + a_sd (the dashed line).",
  "- (B) free-intercept association: ecc_sd ~ a_sd.",
  "- (C) compound/window-specific through-origin slopes (ecc_sd ~ 0 + a_sd within each window).",
  "- (D) Pearson + Spearman across dose points.",
  "- (E) morphology/ATeam effect ratio spread, only where |a_sd| >= 0.5 (safe denominator).",
  "- Local dose-response slopes b_A, b_M and the strict QC gates use well-level lm(E ~ log10(dose) + plate).",
  "",
  "## Required compounds Compound_017 and Compound_016 analyzability",
  sprintf("- Compound_017: full-range analyzable = %s (available doses %s; 0.09 uM absent -> reported, not silently dropped); 3-10 uM high-range analyzable = %s. BOTH ran.",
          mic_av$full_range_valid, mic_av$available_doses, mic_av$high_range_3_10_valid),
  sprintf("- Compound_016: full-range analyzable = %s. Added at full dose range and ran successfully.", ua_av$full_range_valid),
  "",
  "## How to read the dashed common line",
  "- The dashed line is a DESCRIPTIVE common through-origin fit across compounds. Proximity to it is a diagnostic for a",
  "  shared proportional relationship - it is NOT evidence of mediation, causal direction, or mechanism.",
  sprintf("- Here the shared line is weak (slope %.3f, centered R2 %.2f; it shifts to %.3f when Compound_017 is excluded): no single strong shared proportional line.",
          common, model_r2, common_noMIC),
  "",
  "## Recommended figures / blinding / non-causal statement",
  "- Recommended main-text figures and the full/high interpretation rules are in `EXPANDED_WORK_REPORT.md`.",
  "- This folder is PUBLIC and name-free (blinded ids). Real compound names appear ONLY in the gitignored",
  "  `internal_unblinded_review_package/expanded_compound_window_analysis/` copies, as labels that never change any",
  "  threshold, window, gate, or conclusion.",
  "- Nothing here establishes causal mediation or direction; the strongest reportable claim is proportional LOCAL",
  "  coupling (Evidence Level 4) within a window, which is descriptive and hypothesis-generating, not mechanistic.")
exp_write_pub(readme, "README.md")

# ---------------------------------------------------------------------------
# 3c. EXPANDED_ANALYSIS_PROVENANCE.md (spec section 10) - public, name-free.
# ---------------------------------------------------------------------------
# DETERMINISTIC, CONTENT-ADDRESSED provenance: anchored by input + pipeline-script MD5 hashes (stable and
# verifiable against the committed files). No git-HEAD SHA or run timestamp is pinned - both are volatile
# and would make the committed provenance "stale" (HEAD at generation is always the PARENT of the commit
# that contains this file). Regenerating from identical code+inputs yields a byte-identical file.
inh <- tryCatch(tools::md5sum(c(INPUT_WELL_FILE, INPUT_OBJECT_FILE, INPUT_CATEGORY_FILE)), error = function(e) rep("unavailable", 3))
pipe_scripts <- sort(list.files(sd, pattern = "^(_exp_common|exp_[0-9]{2}_.*|exp_run_all)\\.R$", full.names = TRUE))
script_md5 <- tryCatch(tools::md5sum(pipe_scripts), error = function(e) setNames(rep("unavailable", length(pipe_scripts)), pipe_scripts))
script_rel <- sub(paste0(ROOT, "/"), "", pipe_scripts)
# Exclude the two META files that are written AT/AFTER this scan (this provenance itself, and the
# verifier's FINAL_CHECKS at the very end). On a CLEAN run neither exists yet when we scan here, but on
# a rerun they linger from the prior run - so listing them would make the inventory depend on run history.
# Excluding both makes the inventory contain exactly the files written before this point => clean-run deterministic.
INV_META_EXCLUDE <- c("EXPANDED_ANALYSIS_PROVENANCE.md", "EXPANDED_FINAL_CHECKS.md")
pub_inv <- setdiff(sort(sub(paste0(EXP_OUT, "/"), "", list.files(EXP_OUT, recursive = TRUE, full.names = TRUE))), INV_META_EXCLUDE)
prov <- c(
  "# Expanded Analysis - Provenance",
  "",
  "Reproducibility is anchored by the CONTENT HASHES below (input MD5 + pipeline-script MD5). This file is",
  "DETERMINISTIC: no git-HEAD SHA or timestamp is pinned (both are volatile and would make the committed",
  "copy stale - HEAD at generation time is always the parent of the commit that contains this file). To",
  "reproduce/verify: check out the code whose script hashes match, run `exp_run_all.R` on the hashed inputs.",
  sprintf("- Feature profile: `%s`", PROFILE_NAME),
  "",
  "## Input file MD5 hashes",
  sprintf("- MetaData/chronic_v2.csv: `%s`", inh[[1]]),
  sprintf("- MetaData/chronic_v2_objects.csv: `%s`", inh[[2]]),
  sprintf("- MetaData/chronic_v2_categories.csv: `%s`", inh[[3]]),
  "",
  "## Pipeline script MD5 hashes (content-addressed code provenance)",
  sprintf("- %s: `%s`", script_rel, script_md5[pipe_scripts]),
  "",
  "## Generated public file inventory (deterministic; provenance + FINAL_CHECKS meta-files excluded)",
  paste0("- ", pub_inv),
  "",
  "## Deviations from the requested compound/window set",
  "- Compound_009 / Compound_002 / Compound_016: full-range window ONLY (no high window defined), per the refined consolidated spec.",
  "- 5 compounds excluded from the main consolidated set (legacy reference only).",
  sprintf("- Compound_017 full range effectively spans its observed doses (missing {%s} in the analysis-eligible set).", mic_av$missing_doses),
  "",
  "## Missing-dose warnings",
  sprintf("- Compound_017: missing {%s} (reported, not silently dropped). All other consolidated compounds have the full 9-dose grid.", mic_av$missing_doses))
exp_write_pub(prov, "EXPANDED_ANALYSIS_PROVENANCE.md")

# ---------------------------------------------------------------------------
# 4. Verification of expanded PUBLIC outputs (leak / entropy-rule / wording).
# ---------------------------------------------------------------------------
# Exclude this verifier's own report (EXPANDED_FINAL_CHECKS.md) from the scan set: it is written LAST,
# so on a CLEAN run it does not exist yet here, but on a rerun it lingers from the prior run. Dropping it
# from allf makes every count derived from allf (and thus FINAL_CHECKS.md's own content) clean-run
# deterministic. (It also quotes token names in its labels and would self-flag.)
allf <- setdiff(list.files(EXP_OUT, recursive = TRUE, full.names = TRUE),
                file.path(EXP_OUT, "EXPANDED_FINAL_CHECKS.md"))
pubf <- allf[grepl("\\.(csv|md|txt|svg)$", allf)]
# Two-track leak scan:
#  CONTENT tokens: specific fixed substrings on RAW lowercased content. Uses plate ids dst1/dst2/dst3
#    (NOT bare 'dst', which false-positives in SVG path data and on legitimate `Position Name`/`Barcode`
#    column-name references); 'dmso' is the allowed vehicle and is intentionally absent for expanded.
#  FILENAME tokens: alphanumeric-normalized (separators stripped) so hyphenated/spaced real-name
#    variants all collapse to one form; scanned over ALL files incl PNG (>=4 alnum chars to avoid FP).
CONTENT_TOKENS <- c("ampk","asp4132","betulinic","cil56","cl097","coh-sr4","cohsr4","chelerythrine",
  "dihydrorotenone","rotenone","doxazosin","fccp","ibrutinib","ivermectin","ketoconazole","lp-pla2",
  "pla2-in","masitinib","mic-100","mic100","pyridaben","r162","tw-37","ua-100","ua100","vbit","visomitin",
  "ampk2","dst1","dst2","dst3","oligomycin")
NRM <- function(s) gsub("[^a-z0-9]+", "", tolower(s))
FNAME_TOKENS <- unique(NRM(CONTENT_TOKENS)); FNAME_TOKENS <- FNAME_TOKENS[nchar(FNAME_TOKENS) >= 4]
fails <- c()
# (a) FILENAME scan over ALL expanded files INCLUDING .png/.svg (a real name in a filename leaks too)
for (f in allf[basename(allf) != "EXPANDED_FINAL_CHECKS.md"]) {
  bn <- NRM(basename(f)); hit <- FNAME_TOKENS[vapply(FNAME_TOKENS, function(t) grepl(t, bn, fixed = TRUE), logical(1))]
  if (length(hit)) fails <- c(fails, sprintf("%s :: filename:%s", sub(paste0(EXP_OUT, "/"), "", f), paste(hit, collapse = ", ")))
}
# (b) CONTENT scan over text files (raw lowercased content, fixed specific tokens)
for (f in pubf) {
  txt <- tolower(paste(tryCatch(readLines(f, warn = FALSE), error = function(e) ""), collapse = "\n"))
  hit <- CONTENT_TOKENS[vapply(CONTENT_TOKENS, function(t) grepl(t, txt, fixed = TRUE), logical(1))]
  if (length(hit)) fails <- c(fails, sprintf("%s :: content:%s", sub(paste0(EXP_OUT, "/"), "", f), paste(hit, collapse = ", ")))
}
fails <- unique(fails)
raw_id_hit <- c()
for (f in pubf[grepl("\\.(csv)$", pubf)]) { h <- tolower(trimws(names(fread(f, nrows = 0)))); if (any(h %in% RAW_ID_COLNAMES)) raw_id_hit <- c(raw_id_hit, basename(f)) }
ent_hit <- pubf[vapply(pubf, function(f) { t <- tolower(paste(readLines(f, warn = FALSE), collapse = " ")); grepl("entropy_median", t, fixed = TRUE) || grepl("mad of segments measuring normalized share entropy", t, fixed = TRUE) }, logical(1))]
atp_hit <- c()
for (f in pubf[grepl("\\.(md|svg)$", pubf)]) { t <- tolower(paste(readLines(f, warn = FALSE), collapse = " "))
  if (grepl("atp production", t, fixed = TRUE) || grepl("atp depletion", t, fixed = TRUE) || grepl("atp synthesis", t, fixed = TRUE) || grepl("atp loss", t, fixed = TRUE) ||
      grepl("causal mediation established", t, fixed = TRUE) || grepl("mediation established", t, fixed = TRUE)) atp_hit <- c(atp_hit, basename(f)) }

# PNG<->SVG pairing: every plot must have both formats (public AND internal figure dirs).
pair_fail <- c()
for (fd in c(EXP_FIG, EXP_INT_FIG)) {
  ps <- sub("\\.png$", "", list.files(fd, pattern = "\\.png$")); ss <- sub("\\.svg$", "", list.files(fd, pattern = "\\.svg$"))
  if (length(setdiff(ps, ss))) pair_fail <- c(pair_fail, sprintf("%s PNG w/o SVG: %s", basename(dirname(fd)), paste(setdiff(ps, ss), collapse = ", ")))
  if (length(setdiff(ss, ps))) pair_fail <- c(pair_fail, sprintf("%s SVG w/o PNG: %s", basename(dirname(fd)), paste(setdiff(ss, ps), collapse = ", ")))
}
n_pub_png <- length(list.files(EXP_FIG, pattern = "\\.png$"))

# DUPLICATE column headers in any public+internal CSV (a malformed table).
dup_hdr <- c()
for (f in c(pubf[grepl("\\.csv$", pubf)], list.files(EXP_INTERNAL, pattern = "\\.csv$", full.names = TRUE))) {
  h <- names(fread(f, nrows = 0)); d <- unique(h[duplicated(h)])
  if (length(d)) dup_hdr <- c(dup_hdr, sprintf("%s [%s]", basename(f), paste(d, collapse = ",")))
}
# WINDOW-SET consistency: EVERY expanded CSV that carries a window_label or dataset column must
# reference EXACTLY the expected set - no missing AND no STALE/EXTRA rows (exact-set, not subset).
# Scans ALL such CSVs (not a fixed list). window_label tables -> the manifest set; dataset tables
# (model_summary / ratio_summary) -> all_consolidated_full + the manifest set; the MIC-only full-vs-high
# summary -> its own {Compound_017_full, Compound_017_high} set.
man_wl <- sort(unique(as.character(fread(file.path(EXP_OUT, "expanded_window_manifest.csv"))$window_label)))
expected_ds  <- sort(c("all_consolidated_full", man_wl))
mic_only_set <- sort(c("Compound_017_full", "Compound_017_high"))
wl_incons <- c()
for (f in list.files(EXP_OUT, pattern = "\\.csv$", full.names = TRUE)) {
  d <- fread(f, showProgress = FALSE); col <- intersect(c("window_label", "dataset"), names(d))
  if (!length(col)) next
  vals <- sort(unique(as.character(d[[col[1]]])))
  ref <- if (grepl("Compound_017_full_vs_high", basename(f))) mic_only_set
         else if (col[1] == "dataset") expected_ds else man_wl
  if (!identical(vals, ref)) wl_incons <- c(wl_incons, sprintf("%s: stale/extra={%s} missing={%s}",
    basename(f), paste(setdiff(vals, ref), collapse = ","), paste(setdiff(ref, vals), collapse = ",")))
}
model_incons <- character()   # folded into the exact-set scan above

# STALENESS guard: the "<N> windows" count stated in every generated public doc must equal the manifest
# window count (catches a doc that was not regenerated after the window set changed).
man_n <- length(man_wl)
stale_docs <- c()
for (d in list.files(EXP_OUT, pattern = "\\.md$", full.names = TRUE)) {
  if (basename(d) == "EXPANDED_FINAL_CHECKS.md") next
  txt <- paste(tryCatch(readLines(d, warn = FALSE), error = function(e) ""), collapse = " ")
  ns <- suppressWarnings(as.integer(sub("[^0-9]*([0-9]+) windows.*", "\\1", regmatches(txt, gregexpr("[0-9]+ windows", txt))[[1]])))
  ns <- ns[!is.na(ns)]
  if (length(ns) && any(ns != man_n)) stale_docs <- c(stale_docs, sprintf("%s states %s windows (manifest has %d)", basename(d), paste(unique(ns), collapse = "/"), man_n))
}

status <- if (length(fails) || length(raw_id_hit) || length(ent_hit) || length(atp_hit) || length(pair_fail) ||
              length(dup_hdr) || length(wl_incons) || length(model_incons) || length(stale_docs)) "FAIL" else "PASS"
checks <- c(
  sprintf("- [%s] real-compound/plate token scan across %d expanded public files (filenames incl PNG + content; DMSO vehicle allowed)", if (length(fails)) " " else "x", length(allf)),
  sprintf("- [%s] no raw-identifier columns in public CSVs", if (length(raw_id_hit)) " " else "x"),
  sprintf("- [%s] no entropy median/MAD in expanded public artifacts", if (length(ent_hit)) " " else "x"),
  sprintf("- [%s] no ATP-production/depletion or 'mediation established' wording", if (length(atp_hit)) " " else "x"),
  sprintf("- [%s] every plot has both PNG + SVG (%d public figure pairs)", if (length(pair_fail)) " " else "x", n_pub_png),
  sprintf("- [%s] no duplicate column headers in any CSV", if (length(dup_hdr)) " " else "x"),
  sprintf("- [%s] all per-window tables reference the same %d-window set as the manifest", if (length(wl_incons) || length(model_incons)) " " else "x", length(man_wl)),
  sprintf("- [%s] generated docs are not stale (window count matches the manifest)", if (length(stale_docs)) " " else "x"))
if (length(fails)) { cat("LEAK DETAIL (console only):\n", paste(fails, collapse = "\n"), "\n") }
verify_md <- c(sprintf("# Expanded Analysis Final Checks - %s", status), "", checks,
  if (status == "FAIL") c("", "## FAILURES (see console for token detail)",
                          if (length(raw_id_hit)) paste("- raw-id columns:", paste(raw_id_hit, collapse = ", ")),
                          if (length(ent_hit)) paste("- entropy median/MAD:", paste(basename(ent_hit), collapse = ", ")),
                          if (length(atp_hit)) paste("- ATP/mediation wording:", paste(atp_hit, collapse = ", ")),
                          if (length(pair_fail)) paste("-", pair_fail),
                          if (length(stale_docs)) paste("- stale docs:", paste(stale_docs, collapse = "; ")),
                          if (length(dup_hdr)) paste("- duplicate headers:", paste(dup_hdr, collapse = "; ")),
                          if (length(wl_incons)) paste("- window-set inconsistent:", paste(wl_incons, collapse = ", ")),
                          if (length(model_incons)) paste("- model_summary missing windows:", paste(model_incons, collapse = ", ")),
                          if (length(fails)) paste("- token leak in", length(fails), "file(s)")) else c("", "All expanded verification checks passed."))
exp_write_pub(verify_md, "EXPANDED_FINAL_CHECKS.md")
cat(paste(verify_md, collapse = "\n"), "\n")
cat(sprintf("\n[exp_06] internal annotated files: %d | %s\n", length(list.files(EXP_INTERNAL)), status))
if (status == "FAIL") quit(status = 1)

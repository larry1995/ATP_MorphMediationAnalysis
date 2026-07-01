#!/usr/bin/env Rscript
# v2_03_named_window_analysis.R
# Strict v2 named-window analysis on the clean-cells well summary. Fits every
# endpoint family with the VERBATIM v1 machinery (fit_endpoint / fit_pair /
# Fieller) and the SAME 8 strict gates + the L0-L4 evidence ladder + the
# multi-regime / retention window downgrade. Produces the Decision-10
# all_compound_conclusions table, per-endpoint-family slope ratios, within-well
# single-cell coupling (A-eccentricity and A-entropy), and the blinded summary.
suppressPackageStartupMessages({ library(data.table) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_feature_config_v2_clean_cells.R"))
source(file.path(sd, "_v2_common.R"))
set.seed(SEED)
STOP <- function(...) stop(sprintf(...), call. = FALSE)

ws_all <- readRDS(file.path(PUB, "well_summary_v2_clean_cells.rds")); setDT(ws_all)

# heterogeneity metrics used for the L2 nominal signal (cell-to-cell spread of level)
HET_METRICS <- c("A_level_cell_to_cell_variance", "M_ecc_level_cell_to_cell_variance",
                 "M_thickness_entropy_level_cell_to_cell_variance")

EF <- copy(ENDPOINT_FAMILIES)
EF[, single_cell_driven := endpoint_family != CENTRAL_FAMILY]

# ---------------------------------------------------------------------------
# 1. Window inventory + per-window well subsets.
# ---------------------------------------------------------------------------
inv_rows <- list(); win_wells <- list()
for (i in seq_len(nrow(WINDOWS))) {
  w <- WINDOWS[i]
  cm <- ws_all[blind_compound_id == w$blind_compound_id & eligible_for_dose_axis == TRUE & is.finite(dose_uM)]
  avail <- sort(unique(cm$dose_uM))
  used  <- select_doses(avail, w$selector, w$dose_min, w$dose_max)
  sub   <- cm[dose_uM %in% used]
  included <- nrow(sub) > 0L
  missing_doses <- if (w$selector %in% c("range") && is.finite(w$dose_min) && is.finite(w$dose_max)) {
    setdiff(avail[avail >= w$dose_min & avail <= w$dose_max], used)   # always empty by construction; kept for audit
  } else numeric()
  inv_rows[[i]] <- data.table(
    analysis_id = w$analysis_id, blind_compound_id = w$blind_compound_id,
    window_label_blinded = w$window_label_blinded, regime_tag = w$regime_tag,
    selector = w$selector, role = w$role,
    requested_dose_min_uM = w$dose_min, requested_dose_max_uM = w$dose_max,
    actual_doses_available = collapse_num(avail), actual_doses_used = collapse_num(used),
    n_dose_levels_used = length(used), n_wells_used = uniqueN(sub$well_id), n_plates_used = uniqueN(sub$plate_id),
    included_in_named_window_screen = included,
    not_included_reason = if (!included) "no_actual_doses_in_requested_range" else "",
    doses_missing_from_v1_grid = collapse_num(missing_doses))
  if (included) { s <- copy(sub); s[, `:=`(analysis_id = w$analysis_id, window_label_blinded = w$window_label_blinded,
                                            regime_tag = w$regime_tag, selector = w$selector, role = w$role)]
                  win_wells[[i]] <- s }
}
inventory <- rbindlist(inv_rows, fill = TRUE)
assignments <- rbindlist(win_wells, fill = TRUE)
if (!nrow(assignments)) STOP("No requested window selected any wells")

# ---------------------------------------------------------------------------
# 2. Window-level gate map (multi_regime + retention).
# ---------------------------------------------------------------------------
window_gate_map <- rbindlist(lapply(inventory$analysis_id, function(aid) {
  wdt <- assignments[analysis_id == aid]
  multi_regime <- isTRUE(inventory[analysis_id == aid, selector] == "full") ||
    uniqueN(wdt$solvent_regime) > 1L || uniqueN(wdt$matched_baseline_condition_id) > 1L
  min_ret <- suppressWarnings(min(wdt$retention, na.rm = TRUE))
  data.table(analysis_id = aid, win_multi_regime = isTRUE(multi_regime),
             win_retention_ok = is.finite(min_ret) && min_ret >= RETENTION_MIN,
             win_min_retention = min_ret)
}), fill = TRUE)
setkey(window_gate_map, analysis_id)

# ---------------------------------------------------------------------------
# 3. Per-endpoint-family slope ratios (all families) with window downgrade.
# ---------------------------------------------------------------------------
ratio_rows <- list()
for (aid in inventory$analysis_id) {
  wdt <- assignments[analysis_id == aid]
  for (j in seq_len(nrow(EF))) {
    rr <- fit_pair(wdt, EF[j])
    rr[, `:=`(analysis_id = aid, blind_compound_id = inventory[analysis_id == aid, blind_compound_id],
              window_label_blinded = inventory[analysis_id == aid, window_label_blinded],
              tier = EF$tier[j])]
    ratio_rows[[length(ratio_rows) + 1L]] <- rr
  }
}
ratios <- rbindlist(ratio_rows, fill = TRUE)
ratios <- merge(ratios, window_gate_map[, .(analysis_id, win_multi_regime, win_retention_ok)], by = "analysis_id", all.x = TRUE)
ratios[, win_downgrade := (win_multi_regime %in% TRUE) | !(win_retention_ok %in% TRUE)]
ratios[win_downgrade == TRUE, ratio_reportable := FALSE]
ratios[win_downgrade == TRUE & grepl("^proportional_", interpretation_code),
       interpretation_code := fifelse(win_multi_regime == TRUE, "withheld_multi_regime", "withheld_retention")]
ratios[win_downgrade == TRUE, ratio_withheld_reason := mapply(function(r, m, rf)
  paste_reasons(r, if (isTRUE(m)) "multi_regime_or_regime_crossing" else "", if (!isTRUE(rf)) "retention_qc_failed" else ""),
  ratio_withheld_reason, win_multi_regime, win_retention_ok)]
setcolorder(ratios, c("analysis_id", "blind_compound_id", "window_label_blinded", "endpoint_family", "tier"))
assert_no_entropy_median_mad(ratios, "local_slope_ratios_by_endpoint_family_v2")
safe_fwrite_v2(ratios[, !c("win_multi_regime", "win_retention_ok", "win_downgrade")],
               file.path(PUB, "local_slope_ratios_by_endpoint_family_v2.csv"))

# ---------------------------------------------------------------------------
# 4. Heterogeneity nominal signal + within-well associations (per window).
# ---------------------------------------------------------------------------
het_rows <- list()
for (aid in inventory$analysis_id) {
  wdt <- assignments[analysis_id == aid]
  for (met in HET_METRICS) {
    fit <- fit_endpoint(wdt, met)
    het_rows[[length(het_rows) + 1L]] <- data.table(analysis_id = aid, metric = met, slope = fit$b, slope_t = fit$t,
      pattern = if (!response_flag(fit$t)) "no_nominal_spread_slope" else if (fit$b > 0) "spread_increases_with_dose" else "spread_decreases_with_dose")
  }
}
het <- rbindlist(het_rows, fill = TRUE)
het_by_window <- het[, .(heterogeneity_nominal_count = sum(grepl("^spread_", pattern)),
                         A_het_nominal = sum(grepl("^spread_", pattern) & grepl("^A_", metric)),
                         M_het_nominal = sum(grepl("^spread_", pattern) & !grepl("^A_", metric)),
                         strongest_het_metric = metric[which.max(abs(slope_t))]), by = analysis_id]

within_rows <- lapply(inventory$analysis_id, function(aid) {
  wdt <- assignments[analysis_id == aid]
  med_e <- median(wdt$AM_ecc_spearman, na.rm = TRUE); med_en <- median(wdt$AM_entropy_spearman, na.rm = TRUE)
  cls <- function(m) if (!is.finite(m) || abs(m) < 0.10) "no_within_well_association" else if (abs(m) < 0.25) "weak_within_well_association" else "moderate_within_well_association"
  data.table(analysis_id = aid, blind_compound_id = inventory[analysis_id == aid, blind_compound_id],
             window_label_blinded = inventory[analysis_id == aid, window_label_blinded],
             n_wells = nrow(wdt),
             within_well_A_ecc_median_spearman = med_e, within_well_A_ecc_class = cls(med_e),
             within_well_A_entropy_median_spearman = med_en, within_well_A_entropy_class = cls(med_en),
             conclusion_sentence = sprintf("A-eccentricity within-well association: %s; A-entropy within-well association: %s. Within-well associations are correlations inside fixed wells, not dose-response coupling.", cls(med_e), cls(med_en)))
})
within <- rbindlist(within_rows, fill = TRUE)
safe_fwrite_v2(within, file.path(PUB, "within_well_single_cell_coupling_v2.csv"))

# ---------------------------------------------------------------------------
# 5. Decision-10 all_compound_conclusions (central family drives the ladder).
# ---------------------------------------------------------------------------
central <- ratios[endpoint_family == CENTRAL_FAMILY]
d10_rows <- lapply(inventory$analysis_id, function(aid) {
  inv <- inventory[analysis_id == aid]; ce <- central[analysis_id == aid]
  he <- het_by_window[analysis_id == aid]; wi <- within[analysis_id == aid]
  gm <- window_gate_map[analysis_id == aid]
  included <- isTRUE(inv$included_in_named_window_screen)
  Aresp <- nrow(ce) && response_flag(ce$tA); Mresp <- nrow(ce) && response_flag(ce$tM)
  both <- Aresp && Mresp; same <- both && sign(ce$bA) == sign(ce$bM)
  multi_regime <- nrow(gm) && isTRUE(gm$win_multi_regime); retention_ok <- nrow(gm) && isTRUE(gm$win_retention_ok)
  ratio_gates_ok <- nrow(ce) && isTRUE(ce$ratio_reportable)
  ratio_ok <- ratio_gates_ok && !isTRUE(multi_regime) && isTRUE(retention_ok)
  hetero_nom <- nrow(he) && he$heterogeneity_nominal_count > 0L
  within_assoc <- nrow(wi) && (wi$within_well_A_ecc_class != "no_within_well_association" ||
                                 wi$within_well_A_entropy_class != "no_within_well_association")
  signword <- if (both) (if (same) "same" else "opposite") else "NA"
  lad <- ladder_for_window(included, both, ratio_ok, hetero_nom, within_assoc, Aresp, Mresp, retention_ok, multi_regime)
  withheld <- if (ratio_ok) "" else paste_reasons(inv$not_included_reason,
    if (nrow(ce) && !ce$ratio_reportable) ce$ratio_withheld_reason else "",
    if (isTRUE(multi_regime)) "multi_regime_or_regime_crossing" else "",
    if (!isTRUE(retention_ok)) "retention_qc_failed" else "")
  resp_desc <- if (Aresp && Mresp) "A and M each show a nominal dose response" else
    if (Aresp) "A shows a nominal dose response while M (eccentricity) does not" else
    if (Mresp) "M (eccentricity) shows a nominal dose response while A does not" else
    "neither A nor M shows a clear dose-response slope"
  why <- if (nzchar(withheld)) withheld else "stricter gates were not all met"
  manager <- if (!included) sprintf("%s was retained as a requested blinded row but could not be analyzed.", inv$window_label_blinded) else
    if (lad$hac == "proportional_local_coupling") sprintf("%s / %s shows replicated, approximately proportional local dose-response coupling over the requested blinded window (A and M slopes of %s mathematical sign). Descriptive co-response nomination, not causation or mediation.", inv$window_label_blinded, inv$blind_compound_id, signword) else
    if (lad$hac == "coordinated_dose_associated_co_response") sprintf("%s / %s shows coordinated dose-associated co-response (%s mathematical sign), but the proportional slope ratio is withheld because %s. Descriptive co-response nomination, not causation or mediation.", inv$window_label_blinded, inv$blind_compound_id, signword, why) else
    if (lad$hac == "simple_association") sprintf("%s / %s highest allowed conclusion: simple_association. %s; coordinated co-response and proportional coupling are NOT supported because %s. Does not establish causation, mediation, or direction.", inv$window_label_blinded, inv$blind_compound_id, resp_desc, why) else
    sprintf("%s / %s highest allowed conclusion: %s. Does not establish causation, mediation, or direction.", inv$window_label_blinded, inv$blind_compound_id, lad$hac)
  data.table(
    analysis_id = aid, blind_compound_id = inv$blind_compound_id, blind_window_id = inv$window_label_blinded,
    window_label = inv$regime_tag, role = inv$role, actual_doses_used = inv$actual_doses_used,
    n_dose_levels = inv$n_dose_levels_used, n_wells = inv$n_wells_used, n_plates = inv$n_plates_used,
    A_endpoint = "A_level_well_winsor_mean", M_endpoint = "M_ecc_level_well_winsor_mean",
    A_response_detected = Aresp, M_response_detected = Mresp,
    A_response_summary = if (nrow(ce)) feature_word(ce$bA, ce$tA) else "not estimable",
    M_response_summary = if (nrow(ce)) feature_word(ce$bM, ce$tM) else "not estimable",
    within_well_A_ecc_correlation = if (nrow(wi)) wi$within_well_A_ecc_class else "not_interpretable_due_to_QC",
    within_well_A_entropy_correlation = if (nrow(wi)) wi$within_well_A_entropy_class else "not_interpretable_due_to_QC",
    heterogeneity_result = if (hetero_nom) sprintf("%d nominal cell-to-cell spread endpoint(s); strongest=%s", he$heterogeneity_nominal_count, he$strongest_het_metric) else "no nominal cell-to-cell spread endpoint",
    dose_response_co_movement = both, slope_ratio_reportable = ratio_ok,
    slope_ratio_bM_over_bA = if (nrow(ce)) ce$ratio_bM_over_bA else NA_real_,
    fieller_low = if (nrow(ce)) ce$fieller_low else NA_real_, fieller_high = if (nrow(ce)) ce$fieller_high else NA_real_,
    A_slope = if (nrow(ce)) ce$bA else NA_real_, M_slope = if (nrow(ce)) ce$bM else NA_real_,
    slopes_same_or_opposite_sign = signword, ratio_withheld_reason = withheld,
    plate_consistency = if (nrow(ce)) ce$plate_consistency else FALSE,
    retention_qc = if (nrow(ce)) ce$retention_qc else FALSE, saturation_qc = if (nrow(ce)) ce$saturation_qc else FALSE,
    one_slope_adequacy = if (nrow(ce)) ce$one_slope_adequacy else FALSE, multi_regime_flag = isTRUE(multi_regime),
    evidence_level_0_to_4 = lad$level, highest_allowed_conclusion = lad$hac,
    coupling_class = if (nrow(ce)) ce$interpretation_code else "not_evaluable",
    causation_supported = FALSE, mediation_supported = FALSE, direction_identified = FALSE,
    manager_sentence = manager)
})
all_conclusions <- rbindlist(d10_rows, fill = TRUE)
stopifnot(all(all_conclusions$causation_supported == FALSE), all(all_conclusions$mediation_supported == FALSE),
          all(all_conclusions$direction_identified == FALSE), all(all_conclusions$evidence_level_0_to_4 %in% 0:4))
assert_no_entropy_median_mad(all_conclusions, "all_compound_conclusions_v2")
safe_fwrite_v2(all_conclusions, file.path(PUB, "all_compound_conclusions_v2.csv"))
safe_fwrite_v2(inventory, file.path(PUB, "requested_window_inventory_v2.csv"))
safe_fwrite_v2(het, file.path(PUB, "heterogeneity_nominal_by_metric_v2.csv"))

# entropy-family reportability (per window) for the new entropy endpoint
entropy_fam <- ratios[endpoint_family == "A_winsor_mean_to_thickness_entropy_winsor_mean",
  .(analysis_id, blind_window_id = window_label_blinded, blind_compound_id, tA, tM, bA, bM,
    entropy_co_response = is.finite(tA) & abs(tA) >= 2 & is.finite(tM) & abs(tM) >= 2,   # vectorized response flag
    ratio_reportable, interpretation_code, ratio_withheld_reason)]
safe_fwrite_v2(entropy_fam, file.path(PUB, "entropy_endpoint_co_response_v2.csv"))

# ---------------------------------------------------------------------------
# 6. Blinded summary markdown.
# ---------------------------------------------------------------------------
lvl <- all_conclusions[, .N, by = evidence_level_0_to_4][order(evidence_level_0_to_4)]
n_L4 <- sum(all_conclusions$evidence_level_0_to_4 == 4L); n_L3 <- sum(all_conclusions$evidence_level_0_to_4 == 3L)
n_rep <- sum(all_conclusions$slope_ratio_reportable %in% TRUE)
n_ent <- sum(entropy_fam$entropy_co_response %in% TRUE)
tbl <- all_conclusions[order(blind_window_id), sprintf("| %s | %s | %s | %s | %s | %s | %s |",
  blind_window_id, blind_compound_id, window_label, actual_doses_used,
  ifelse(slope_ratio_reportable, "yes", "no"), evidence_level_0_to_4, highest_allowed_conclusion)]
md <- c(
  "# Blinded Named-Window Single-Cell Summary - v2 CLEAN CELLS",
  "",
  sprintf("Feature profile `%s`; seed `%d`. Built from the v2 clean-cell input freeze (see `V2_INPUT_PROVENANCE.md`).", PROFILE_NAME, SEED),
  "This is a public, blinded, DESCRIPTIVE co-response analysis - NOT causal mediation. It reuses the v1 blinded IDs so",
  "`Compound_NN` labels are comparable to v1, but every threshold, window, gate, and classification is unchanged.",
  "",
  "## Endpoint change vs v1",
  "v1 used per-cell MEDIAN for level and MAD for dispersion. v2 uses per-cell **Winsorized mean P1-P99** for level, well-level",
  "**variance** for dispersion, and adds an **intramitochondrial-thickness normalized-share-entropy** endpoint (Winsorized",
  "mean primary; logit as bounded sensitivity). The ATeam reporter signal sign is treated as a mathematical property only.",
  "",
  "## Conclusion ladder (Levels 0-4)",
  "- **L0** no usable response - **L1** single-endpoint response - **L2** simple association / single-cell distributional signal",
  "- **L3** coordinated dose-associated co-response (slope ratio withheld by QC gates)",
  "- **L4** proportional local coupling (slope ratio reportable, ALL gates pass, not multi-regime, retention OK)",
  "- **Level 5 (causal mediation / direction) is NOT assignable** in this replicated cross-sectional dose-response design.",
  "  For every row, `causation_supported`, `mediation_supported`, `direction_identified` are literally FALSE.",
  "",
  sprintf("**Evidence-level result (v2):** %d window(s) reach L4, %d reach L3, %d reportable slope ratio(s), %d window(s) with an entropy co-response candidate.",
          n_L4, n_L3, n_rep, n_ent),
  "",
  "| Window | Compound | Regime (blinded) | Doses Used | Ratio Reportable | Evidence Level | Highest Allowed Conclusion |",
  "|---|---|---|---|---|---|---|",
  tbl,
  "",
  "## Interpretation boundary",
  "Co-response, nonproportionality, and heterogeneity changes can inform mechanism-of-action hypotheses, but they do not",
  "establish causal direction or mediation, and the ATeam reporter-signal sign is never given a biological up/down (ATP made or depleted) interpretation.")
safe_write_lines_v2(md, file.path(PUB, "BLINDED_NAMED_WINDOW_SUMMARY_v2.md"))

cat("[v2_03] evidence level tally:\n"); print(lvl)
cat(sprintf("[v2_03] L4=%d L3=%d reportable_ratios=%d entropy_co_response=%d\n", n_L4, n_L3, n_rep, n_ent))
cat("[v2_03] central-family conclusions:\n")
print(all_conclusions[, .(blind_window_id, blind_compound_id, A_response_summary, M_response_summary,
                          co_move = dose_response_co_movement, ratio = round(slope_ratio_bM_over_bA, 3),
                          reportable = slope_ratio_reportable, lvl = evidence_level_0_to_4, coupling_class)])
cat("[v2_03] DONE\n")

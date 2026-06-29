#!/usr/bin/env Rscript
# run_morph_anchor.R
# Morphology-anchored structure-function PROOF-OF-PRINCIPLE analysis (Parts A-I).
# SEPARATE from the blinded primary discovery pipeline. Post-unblinded, targeted, predeclared-anchor.
#
# Answers the manager's question:
#   "How badly does a mediation-like structure-function analysis need replicate wells, and -- in
#    screening mode -- can three concentrations WITHOUT replicate wells nominate coupling candidates?"
#
# Direction is anchored ONLY by the predeclared external intervention class (morphology anchors).
# No causal-mediation claim. No biological interpretation of the ATeam (A) reporter sign.
#
# Usage:
#   Rscript scripts/morph_anchor/run_morph_anchor.R \
#     [--root=...] [--output-dir=...] [--private-dir=...] [--anchor-config=...] [--keydir=...]
# Environment equivalents: ATPMM_ROOT, ATPMM_MORPH_OUTPUT_DIR, ATPMM_MORPH_PRIVATE_DIR,
# ATPMM_MORPH_CONFIG, ATPMM_KEYDIR.

t_start <- Sys.time()
source(file.path(dirname(sub("^--file=", "",
       commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1])), "_common_morph_anchor.R"))
set.seed(SEED); RNGkind("L'Ecuyer-CMRG"); set.seed(SEED)
mlog("morph_anchor start | ROOT=", ROOT)

# =====================================================================================================
# PART A — ANCHOR PANEL QC  (validate + lock the predeclared morphology-anchor panel)
# =====================================================================================================
panel <- resolve_anchor_panel()
mlog("Part A: resolved ", nrow(panel), " predeclared anchors from config (trusted mapping step)")

met <- load_well_metrics(); flg <- load_flags(); man <- load_manifest()
wide <- attach_dose_rank(build_well_wide(met, flg), man)
base_sd_tab <- build_base_sd(met, flg)

# local_reference availability from manifest
loc_ref <- unique(man[, .(blind_compound_id, local_reference_condition_id)])

# per-anchor QC over single_compound dose-axis conditions
qc_rows <- list()
for (i in seq_len(nrow(panel))) {
  p <- panel[i]
  bid <- p$blind_compound_id
  found <- !is.na(bid) && nzchar(bid)
  sub <- if (found) wide[blind_compound_id == bid & is_combination == FALSE] else wide[0]
  axis <- sub[eligible_for_dose_axis == TRUE]
  # >=3 ORDERED concentrations within a single solvent regime: count distinct FINITE within_regime_dose_rank
  # values (the ordered dose axis), not just distinct dose_uM, so a non-ordered/missing-rank well cannot qualify.
  per_reg <- axis[is.finite(within_regime_dose_rank), .(n_rank = uniqueN(within_regime_dose_rank)), by = solvent_regime]
  n_dose_axis_conditions <- uniqueN(axis$blind_condition_id)
  has3 <- nrow(per_reg) > 0 && max(per_reg$n_rank) >= 3L
  # matched baseline available = non-empty baseline ids AND a non-NA base_sd for BOTH primary features across
  # each of the anchor's solvent regimes.
  regimes_axis <- unique(axis$solvent_regime)
  # require COMPLETE coverage: for each of the anchor's regimes, BOTH primary features must have a finite
  # base_sd for EVERY plate the anchor uses (so no plate is silently dropped downstream for a missing scale).
  base_ok <- found && nrow(axis) > 0 &&
    all(!is.na(axis$matched_baseline_condition_id) & nzchar(axis$matched_baseline_condition_id)) &&
    all(vapply(regimes_axis, function(rg) {
      plates_rg <- unique(axis[solvent_regime == rg]$plate_id)
      all(vapply(c(PRIMARY_A, PRIMARY_M), function(ft) {
        b <- base_sd_tab[solvent_regime == rg & feature == ft & is.finite(base_sd)]
        length(plates_rg) > 0 && all(plates_rg %in% b$plate_id)
      }, logical(1)))
    }, logical(1)))
  matched_baseline_available <- isTRUE(base_ok)
  lr <- loc_ref[blind_compound_id == bid]
  local_reference_available <- found && nrow(lr) > 0 && any(!is.na(lr$local_reference_condition_id) & nzchar(lr$local_reference_condition_id))
  primary_feature_complete <- found && nrow(axis) > 0 && all(is.finite(axis$A_level_median)) && all(is.finite(axis$M_level_median))

  excl <- character(0)
  if (!found) excl <- c(excl, "anchor_not_found_in_decode_key")
  if (found && n_dose_axis_conditions == 0) excl <- c(excl, "no_dose_axis_conditions")
  if (found && n_dose_axis_conditions > 0 && !has3) excl <- c(excl, "fewer_than_three_ordered_concentrations")
  if (found && nrow(sub) > 0 && nrow(axis) == 0) excl <- c(excl, "combination_or_fixed_point_only")
  if (found && !matched_baseline_available) excl <- c(excl, "missing_matched_baseline")
  if (found && nrow(axis) > 0 && !primary_feature_complete) excl <- c(excl, "missing_primary_feature")
  if (found && nrow(axis) > 0 && min(axis$retention, na.rm = TRUE) < 0.2) excl <- c(excl, "survival_very_low_flagged")  # informational, not disqualifying

  eligible_primary <- p$anchor_class == "morphology_anchor" && isTRUE(p$include_in_primary_anchor_panel) &&
    found && has3 && matched_baseline_available && primary_feature_complete
  # eligibility excludes only the disqualifying reasons (low-survival is flagged, not disqualifying)
  disq <- setdiff(excl, "survival_very_low_flagged")
  eligible_primary <- eligible_primary && length(disq) == 0

  qc_rows[[i]] <- data.table(
    anchor_id = p$anchor_id,
    # firewall: do NOT publish even a hash of the real name (an in-repo unsalted hash is a guess-and-confirm
    # de-anonymization oracle). Real names live only in the git-ignored private/anchor_decode_map.csv.
    compound_identity_status = "private_decode_key",
    public_anchor_label = p$public_anchor_label,
    anchor_class = p$anchor_class,
    include_in_primary_anchor_panel = p$include_in_primary_anchor_panel,
    n_conditions_found = if (found) uniqueN(sub$blind_condition_id) else 0L,
    n_dose_axis_conditions = n_dose_axis_conditions,
    n_wells = nrow(axis),
    n_plates = if (nrow(axis)) uniqueN(axis$plate_id) else 0L,
    eligible_for_primary_analysis = eligible_primary,
    exclusion_reason = if (length(excl)) paste(excl, collapse = ";") else "",
    matched_baseline_available = matched_baseline_available,
    local_reference_available = local_reference_available,
    locked_at = p$locked_at,
    evidence_source = p$evidence_source,
    blind_compound_id = bid %||% NA_character_)
}
anchor_qc <- rbindlist(qc_rows)
safe_fwrite(anchor_qc[, !"blind_compound_id"], out_path("anchor_panel_qc.csv"))
# private decode map (git-ignored) for the trusted appendix
safe_fwrite(panel[, .(anchor_id, public_anchor_label, blind_compound_id, raw_compound, anchor_class,
                      include_in_primary_anchor_panel, include_in_sensitivity_panel, locked_by, locked_at)],
            priv_path("anchor_decode_map.csv"), private = TRUE)
mlog("Part A: wrote anchor_panel_qc.csv | primary-eligible morphology anchors: ",
     anchor_qc[eligible_for_primary_analysis == TRUE, .N])

# anchors to carry downstream: any mapped anchor with dose-axis data (primary + contrast)
proc <- merge(panel, anchor_qc[, .(anchor_id, eligible_for_primary_analysis, n_wells)], by = "anchor_id")
proc <- proc[!is.na(blind_compound_id) & nzchar(blind_compound_id) & n_wells > 0]
aid2class <- setNames(panel$anchor_class, panel$anchor_id)
aid2bid   <- setNames(panel$blind_compound_id, panel$anchor_id)
aid2prim  <- setNames(anchor_qc$eligible_for_primary_analysis, anchor_qc$anchor_id)

# =====================================================================================================
# PART B — DOSE-RESPONSE LANDSCAPE  (per anchor; A_level + M_level; plate-resolved; categorical dose)
# =====================================================================================================
land_rows <- list()
for (aid in proc$anchor_id) {
  bid <- aid2bid[[aid]]
  axis <- wide[blind_compound_id == bid & is_combination == FALSE & eligible_for_dose_axis == TRUE]
  if (!nrow(axis)) next
  axis[, `:=`(
    low_retention_flag = (!is.finite(retention)) | retention < RETENTION_MIN,
    saturation_flag = (flag_ateam_ceiling_accum %||% FALSE) | (frac_A_ceiling %||% 0) > 0.05,
    floor_flag = (flag_ateam_floor_accum %||% FALSE) | (frac_A_floor %||% 0) > 0.05,
    primary_feature_complete = is.finite(A_level_median) & is.finite(M_level_median))]
  land_rows[[aid]] <- axis[, .(
    anchor_id = aid, condition_id = blind_condition_id, dose_uM, dose_rank = within_regime_dose_rank,
    plate_id, surrogate_well_id = well_id, cell_count = n_cells_well, retention,
    baseline_reference_n_wells, baseline_reference_is_singleton,
    A_level_median, A_level_mean, A_level_MAD, A_level_sd,
    M_level_median, M_level_mean, M_level_MAD, M_level_sd,
    low_retention_flag, saturation_flag, floor_flag, primary_feature_complete,
    solvent_regime)]
}
landscape <- rbindlist(land_rows)
setorder(landscape, anchor_id, solvent_regime, dose_rank, plate_id)
safe_fwrite(landscape[, !"solvent_regime"], out_path("morph_anchor_dose_landscape.csv"))
mlog("Part B: wrote morph_anchor_dose_landscape.csv (", nrow(landscape), " anchor x dose x plate rows)")

# helper: per-(anchor,regime) plate-median well series for a feature + per-plate base_sd
get_series <- function(aid, regime, feat_med_col, feat = PRIMARY_M) {
  bid <- aid2bid[[aid]]
  s <- wide[blind_compound_id == bid & is_combination == FALSE & eligible_for_dose_axis == TRUE &
              solvent_regime == regime, .(well_id, plate_id, dose_uM, rank = within_regime_dose_rank,
                                          y = get(feat_med_col), retention, n_cells_well,
                                          sat = (flag_ateam_ceiling_accum %||% FALSE),
                                          flr = (flag_ateam_floor_accum %||% FALSE))]
  bsd <- base_sd_tab[solvent_regime == regime & feature == feat, .(plate_id, base_sd)]
  merge(s, bsd, by = "plate_id", all.x = TRUE)
}

# =====================================================================================================
# PART C — MORPHOLOGY-CENTERED TRANSITION WINDOWS  (nominate local 3-dose windows on M_level)
# =====================================================================================================
# Build, per (anchor, regime), standardized adjacent M changes by plate -> platemed_std, concordance,
# prominence/separation. Nominate transitions; bracket into 3-dose windows. Always emit >=1 fallback window.
win_rows <- list()
window_defs <- list()   # store rank-triples + regime for downstream parts

# window-level plate-resolved standardized stats for a feature series over a 3-rank triple.
# Selection is on the WINDOW end-to-end M change (a robust monotone morphology response is the GOAL here,
# NOT a sharp prominence-vs-flanks transition -- the blinded-pipeline separation gate would wrongly reject
# a smooth strong anchor response). Returns NULL if the triple is not fully present.
win_feat_stats <- function(ser, triple, bid, regime) {
  lo <- triple[1]; mid <- triple[2]; hi <- triple[3]
  w <- ser[rank %in% triple]
  cast <- dcast(w, plate_id ~ rank, value.var = "y")
  rn <- as.character(triple)
  if (!all(rn %in% names(cast))) return(NULL)
  setnames(cast, rn, c("ylo","ymid","yhi"))
  bsd <- w[, .(base_sd = median(base_sd, na.rm = TRUE)), by = plate_id]
  cast <- merge(cast, bsd, by = "plate_id")
  # keep only COMPLETE plates (all three doses + a finite base_sd); incomplete plates must not silently
  # contribute NA changes nor inflate n_plates_window / n_wells_window.
  cast <- cast[is.finite(ylo) & is.finite(ymid) & is.finite(yhi) & is.finite(base_sd)]
  if (!nrow(cast)) return(NULL)
  complete_plates <- cast$plate_id
  w <- w[plate_id %in% complete_plates]
  cast[, `:=`(e2e = (yhi - ylo) / base_sd, lm = (ymid - ylo) / base_sd, mh = (yhi - ymid) / base_sd)]
  signs <- sign(cast$e2e[is.finite(cast$e2e) & abs(cast$e2e) >= DEADBAND_EPS])
  # require >=2 non-deadband plates to AGREE in sign (3 plates are the only replication; a single moving
  # plate must NOT count as "plate sign agreement"). <2 informative plates -> NA (not assertable).
  sign_agree <- if (length(signs) >= CONCORD_MIN_PLATES) uniqueN(signs) == 1 else NA
  ymed <- w[, .(y = median(y, na.rm = TRUE)), by = rank][order(rank)]$y
  bsd_w <- median(w$base_sd, na.rm = TRUE)
  d1 <- (ymed[2] - ymed[1]) / bsd_w; d2 <- (ymed[3] - ymed[2]) / bsd_w
  s1 <- sign_db(d1, 1, DEADBAND_EPS); s2 <- sign_db(d2, 1, DEADBAND_EPS)
  mono <- is.finite(d1) && is.finite(d2) && (s1 == s2 || s1 == 0 || s2 == 0)
  dl <- log10(w[rank == lo]$dose_uM[1]); dm <- log10(w[rank == mid]$dose_uM[1]); dh <- log10(w[rank == hi]$dose_uM[1])
  frac <- (dm - dl) / (dh - dl); interp <- ymed[1] + frac * (ymed[3] - ymed[1])
  curv <- abs((ymed[2] - interp) / bsd_w)
  base_singleton <- any(wide[blind_compound_id == bid & solvent_regime == regime &
                               within_regime_dose_rank %in% triple]$baseline_reference_is_singleton %in% TRUE)
  list(e2e = median(cast$e2e, na.rm = TRUE), lm = median(cast$lm, na.rm = TRUE), mh = median(cast$mh, na.rm = TRUE),
       sign_agree = sign_agree, mono = mono, curv_flag = is.finite(curv) && curv > 0.5,
       min_ret = min(w$retention, na.rm = TRUE), n_wells = nrow(w), n_plates = uniqueN(w$plate_id),
       base_singleton = base_singleton,
       dose_lo = w[rank == lo]$dose_uM[1], dose_mid = w[rank == mid]$dose_uM[1], dose_hi = w[rank == hi]$dose_uM[1])
}

for (aid in proc$anchor_id) {
  bid <- aid2bid[[aid]]
  regs <- sort(unique(wide[blind_compound_id == bid & is_combination == FALSE & eligible_for_dose_axis == TRUE]$solvent_regime))
  for (regime in regs) {
    serM <- get_series(aid, regime, "M_level_median", PRIMARY_M)
    serA <- get_series(aid, regime, "A_level_median", PRIMARY_A)
    ranks <- sort(unique(serM$rank[is.finite(serM$rank)])); if (!length(ranks)) next; R <- max(ranks)
    if (length(ranks) < 3) next
    # enumerate ALL sliding 3-consecutive-rank windows within the regime (no hidden seed dependence)
    triples <- Filter(function(tp) all(tp %in% ranks), lapply(seq_len(R - 2L), function(lo) c(lo, lo + 1L, lo + 2L)))
    cand <- lapply(triples, function(tp) {
      mS <- win_feat_stats(serM, tp, bid, regime); aS <- win_feat_stats(serA, tp, bid, regime)
      if (is.null(mS) || is.null(aS)) return(NULL)
      # SELECTION = a robust, plate-concordant, coherent MORPHOLOGY response (the anchor's job). Per the
      # task's "retain low-survival and FLAG it" philosophy, retention is NOT a selection gate here; it is a
      # downstream QC gate (Part D ratio reportability; Part H caps low-retention windows at Level 2).
      qual <- is.finite(mS$e2e) && abs(mS$e2e) >= EFFECT_FLOOR && isTRUE(mS$sign_agree) &&
              (isTRUE(mS$mono) || !isTRUE(mS$curv_flag))
      list(triple = tp, mS = mS, aS = aS, qual = qual, absM = abs(mS$e2e))
    })
    cand <- Filter(Negate(is.null), cand)
    if (!length(cand)) next
    regime_tag <- sub("SolventRegime_", "SR", regime)
    # Select EVERY qualifying window (robust, plate-concordant, coherent M response) -- NOT only the max-|M|
    # one. This keeps co-response classification transparent: a smaller-M but coordinated window (e.g. a
    # toxic-dose window) is classified on its own merits and capped by its own retention/QC, rather
    # than being silently dropped for "smaller M" and mislabeled as having no usable morphology response.
    for (ci in seq_along(cand)) {
      z <- cand[[ci]]; mS <- z$mS; aS <- z$aS; tp <- z$triple
      sel <- isTRUE(z$qual)
      window_id <- sprintf("%s_%s_w%d", aid, regime_tag, ci)
      lowret_caveat <- is.finite(mS$min_ret) && mS$min_ret < RETENTION_MIN
      sel_reason <- if (sel) sprintf("qualifying M-centered window: |std M e2e|=%.2f concord=TRUE mono=%s minret=%.2f%s",
                                     abs(mS$e2e), mS$mono, mS$min_ret,
                                     if (lowret_caveat) " [LOW-RETENTION QC CAVEAT -> caps at Level 2]" else "") else ""
      excl_reason <- if (sel) "" else {
        rs <- character(0)
        if (!(is.finite(mS$e2e) && abs(mS$e2e) >= EFFECT_FLOOR)) rs <- c(rs, "M_change_below_effect_floor")
        if (!isTRUE(mS$sign_agree)) rs <- c(rs, "M_plate_sign_discordant")
        if (!(isTRUE(mS$mono) || !isTRUE(mS$curv_flag))) rs <- c(rs, "non_monotone_curved")
        paste(rs, collapse = ";")
      }
      window_defs[[length(window_defs) + 1]] <- list(window_id = window_id, anchor_id = aid, regime = regime,
        triple = tp, selected = sel)
      win_rows[[length(win_rows) + 1]] <- data.table(
        anchor_id = aid, window_id = window_id,
        dose_low = mS$dose_lo, dose_mid = mS$dose_mid, dose_high = mS$dose_hi,
        transition_basis_metric = PRIMARY_M,
        M_adjacent_change_low_mid = mS$lm, M_adjacent_change_mid_high = mS$mh, M_end_to_end_change = mS$e2e,
        M_plate_sign_agreement = mS$sign_agree,
        A_adjacent_change_low_mid = aS$lm, A_adjacent_change_mid_high = aS$mh, A_end_to_end_change = aS$e2e,
        A_plate_sign_agreement = aS$sign_agree,
        n_wells_window = mS$n_wells, n_plates_window = mS$n_plates, min_retention_window = mS$min_ret,
        baseline_reference_singleton_any = mS$base_singleton,
        local_monotonicity_M = mS$mono, local_monotonicity_A = aS$mono,
        curvature_flag_M = mS$curv_flag, curvature_flag_A = aS$curv_flag,
        selected_for_primary_analysis = sel, selection_reason = sel_reason, exclusion_reason = excl_reason,
        solvent_regime = regime)
    }
  }
}
windows <- rbindlist(win_rows)
setorder(windows, anchor_id, window_id)
safe_fwrite(windows[, !"solvent_regime"], out_path("morph_anchor_transition_windows.csv"))
mlog("Part C: wrote morph_anchor_transition_windows.csv (", nrow(windows), " windows; ",
     windows[selected_for_primary_analysis == TRUE, .N], " selected)")

# build the per-window 9-well local table once (reused by D/E/F/G/H)
window_well_table <- function(wid) {
  wd <- Filter(function(z) z$window_id == wid, window_defs)[[1]]
  bid <- aid2bid[[wd$anchor_id]]
  d <- wide[blind_compound_id == bid & is_combination == FALSE & solvent_regime == wd$regime &
              within_regime_dose_rank %in% wd$triple]
  # sat/flr derived IDENTICALLY to Part B (accumulation flag OR per-well ceiling/floor fraction > 0.05), so
  # Part D reportability QC cannot miss a fraction-derived saturation/floor that the landscape already flags.
  d <- d[, .(well_id, plate_id, dose_uM, rank = within_regime_dose_rank, condition_id = blind_condition_id,
             A = A_level_median, M = M_level_median, retention, n_cells_well,
             sat = (flag_ateam_ceiling_accum %in% TRUE) | ((frac_A_ceiling %||% 0) > 0.05),
             flr = (flag_ateam_floor_accum %in% TRUE) | ((frac_A_floor %||% 0) > 0.05),
             baseline_reference_is_singleton)]
  d[, logdose := log10(dose_uM)]
  d[]
}

# =====================================================================================================
# PART D — MORPHOLOGY-ANCHORED LOCAL CO-RESPONSE  (M ~ logdose+plate ; A ~ logdose+plate ; ratio bA/bM)
# =====================================================================================================
slope_rows <- list()
for (k in seq_along(window_defs)) {
  wd <- window_defs[[k]]; wid <- wd$window_id; aid <- wd$anchor_id
  d <- window_well_table(wid)
  # fit M and A on the SAME jointly-complete rows so shared_cov pairs aligned residuals (robust to the
  # latent case where A and M have non-identical missingness; here all 9 wells are complete).
  dj <- d[is.finite(A) & is.finite(M) & is.finite(logdose)]
  fM <- fit_lin(dj, "M"); fA <- fit_lin(dj, "A")
  cov_AM <- shared_cov(fA, fM)   # Cov(bA, bM) on the shared design
  ratio <- if (is.finite(fM$b) && fM$b != 0 && is.finite(fA$b)) fA$b / fM$b else NA_real_
  fie <- fieller_ratio(fA$b, fM$b, fA$se, fM$se, cov_AM, min(c(fA$df, fM$df), na.rm = TRUE))
  m_gate <- is.finite(fM$t) && abs(fM$t) > M_ANCHOR_GATE_T
  min_ret <- min(d$retention, na.rm = TRUE); min_cells <- min(d$n_cells_well, na.rm = TRUE)
  low_ret <- !is.finite(min_ret) || min_ret < RETENTION_MIN
  sat_flag <- any(d$sat %in% TRUE); flr_flag <- any(d$flr %in% TRUE)
  lof_M <- lack_of_fit_p(d, "M"); lof_A <- lack_of_fit_p(d, "A")
  # sign-stable adjacent diffs on plate-median series
  pm <- d[, .(M = median(M), A = median(A)), by = rank][order(rank)]
  # SYMMETRIC one-slope sign stability: a deadband (sign 0) in EITHER adjacent interval is compatible with a
  # single slope; otherwise both intervals must share sign. (Matches win_feat_stats monotonicity.)
  sM1 <- if (nrow(pm)==3) sign_db(pm$M[2]-pm$M[1], mad_scale(d$M)) else NA_integer_
  sM2 <- if (nrow(pm)==3) sign_db(pm$M[3]-pm$M[2], mad_scale(d$M)) else NA_integer_
  sA1 <- if (nrow(pm)==3) sign_db(pm$A[2]-pm$A[1], mad_scale(d$A)) else NA_integer_
  sA2 <- if (nrow(pm)==3) sign_db(pm$A[3]-pm$A[2], mad_scale(d$A)) else NA_integer_
  sign_stable_M <- nrow(pm) == 3 && (sM1 == 0L || sM2 == 0L || sM1 == sM2)
  sign_stable_A <- nrow(pm) == 3 && (sA1 == 0L || sA2 == 0L || sA1 == sA2)
  one_slope_M <- (is.na(lof_M) || lof_M > 0.05) && isTRUE(sign_stable_M)
  one_slope_A <- (is.na(lof_A) || lof_A > 0.05) && isTRUE(sign_stable_A)
  # leave-one-plate-out fragility
  lopo_ratios <- c(); lopo_gate <- c()
  for (pl in unique(d$plate_id)) {
    dd <- d[plate_id != pl]
    fmm <- fit_lin(dd, "M"); faa <- fit_lin(dd, "A")
    if (is.finite(fmm$b) && fmm$b != 0 && is.finite(faa$b)) lopo_ratios <- c(lopo_ratios, faa$b / fmm$b)
    lopo_gate <- c(lopo_gate, is.finite(fmm$t) && abs(fmm$t) > M_ANCHOR_GATE_T)
  }
  ratio_sign_stable_lopo <- length(lopo_ratios) >= 2 && all(is.finite(lopo_ratios)) &&
    (all(lopo_ratios > 0) || all(lopo_ratios < 0)) && (is.finite(ratio) && all(sign(lopo_ratios) == sign(ratio)))
  fragility <- !(ratio_sign_stable_lopo && all(lopo_gate))
  ratio_reportable <- isTRUE(wd$selected) && fM$n >= 6 && m_gate && fie$type == "bounded" &&
    !low_ret && is.finite(min_cells) && min_cells >= MIN_CELLS_PER_WELL && !sat_flag && !flr_flag &&
    one_slope_M && one_slope_A && !fragility
  ratio_plate_robust <- ratio_sign_stable_lopo && all(lopo_gate)
  # interpretation_code is kept CONSISTENT with ratio_reportable: a reportable label is emitted ONLY when
  # every reportability gate passes (gate, retention, bounded Fieller, sat/floor, one-slope adequacy, robustness).
  icode <- if (!isTRUE(wd$selected)) "window_not_selected"
           else if (!m_gate) "denominator_weak_no_ratio_reportable"
           else if (low_ret) "low_retention_unreportable"
           else if (fie$type != "bounded") paste0("fieller_", fie$type)   # fieller_unbounded | fieller_empty
           else if (sat_flag || flr_flag) "saturation_or_floor_unreportable"
           else if (!one_slope_M || !one_slope_A) "one_slope_inadequate_unreportable"
           else if (fragility) "fragile_leave_one_plate"
           else if (isTRUE(ratio_reportable) && is.finite(ratio) && ratio > 0) "ratio_reportable_same_slope_sign"
           else if (isTRUE(ratio_reportable) && is.finite(ratio) && ratio < 0) "ratio_reportable_opposite_slope_sign"
           else "ratio_not_reportable"
  slope_rows[[k]] <- data.table(
    anchor_id = aid, window_id = wid,
    dose_low = min(d$dose_uM), dose_mid = sort(unique(d$dose_uM))[2], dose_high = max(d$dose_uM),
    n_wells = fM$n, n_plates = uniqueN(d$plate_id),
    bM = fM$b, se_bM = fM$se, tM = fM$t, bA = fA$b, se_bA = fA$se, tA = fA$t, cov_bM_bA = cov_AM,
    ratio_A_over_M = ratio, fieller_low = fie$lo, fieller_high = fie$hi, fieller_type = fie$type,
    M_anchor_strength_gate = m_gate, ratio_reportable = ratio_reportable, ratio_plate_robust = ratio_plate_robust,
    one_slope_adequate_M = one_slope_M, one_slope_adequate_A = one_slope_A,
    low_retention_flag = low_ret, saturation_flag = sat_flag, floor_flag = flr_flag,
    leave_one_plate_fragility_flag = fragility, interpretation_code = icode,
    lopo_ratio_min = if (length(lopo_ratios)) min(lopo_ratios) else NA_real_,
    lopo_ratio_max = if (length(lopo_ratios)) max(lopo_ratios) else NA_real_)
}
slopes <- rbindlist(slope_rows)
safe_fwrite(slopes[, !c("lopo_ratio_min","lopo_ratio_max")], out_path("morph_anchor_local_slope_ratios.csv"))
mlog("Part D: wrote morph_anchor_local_slope_ratios.csv (", nrow(slopes), " windows; ",
     slopes[ratio_reportable == TRUE, .N], " ratio_reportable)")

# =====================================================================================================
# PART E — DESCRIPTIVE MEDIATION-LIKE ATTENUATION  (A~logdose+plate vs A~logdose+M+plate)
# =====================================================================================================
att_rows <- list()
for (k in seq_along(window_defs)) {
  wd <- window_defs[[k]]; wid <- wd$window_id; aid <- wd$anchor_id
  d <- window_well_table(wid)
  # attenuation compares the SAME sample: total (A~logdose+plate) and anchor (M~logdose+plate) are fit on the
  # SAME jointly A/M/logdose-complete rows used for the adjusted fit, so bA_total vs bA_adjusted is apples-to-apples.
  d2 <- d[is.finite(A) & is.finite(M) & is.finite(logdose)]
  fA_tot <- fit_lin(d2, "A"); fM_anc <- fit_lin(d2, "M")
  # adjusted: A ~ logdose + M + plate
  multiplate <- uniqueN(d2$plate_id) > 1
  form_adj <- if (multiplate) A ~ logdose + M + plate_id else A ~ logdose + M
  fit_adj <- tryCatch(lm(form_adj, d2), error = function(e) NULL)
  bA_adj <- se_adj <- tA_adj <- beta_M <- NA_real_; dfa <- NA_integer_
  if (!is.null(fit_adj)) {
    sa <- coef(summary(fit_adj))
    if ("logdose" %in% rownames(sa)) { bA_adj <- sa["logdose","Estimate"]; se_adj <- sa["logdose","Std. Error"]; tA_adj <- sa["logdose","t value"] }
    if ("M" %in% rownames(sa)) beta_M <- sa["M","Estimate"]
    dfa <- df.residual(fit_adj)
  }
  bA_tot <- fA_tot$b
  atten_abs <- if (is.finite(bA_tot) && is.finite(bA_adj)) bA_tot - bA_adj else NA_real_
  interpretable <- is.finite(fA_tot$t) && abs(fA_tot$t) >= ATTEN_BA_MIN_T && is.finite(bA_tot) && abs(bA_tot) > 1e-9
  atten_frac <- if (interpretable && is.finite(atten_abs)) atten_abs / bA_tot else NA_real_
  vif <- collinearity_dose_M(d, "M")
  collin_flag <- is.finite(vif) && vif >= 10
  # categorical-dose versions
  cat_available <- uniqueN(d$dose_uM) >= 3 && nrow(d2) >= 7
  cat_summary <- NA_character_
  if (cat_available) {
    dc <- copy(d2); dc[, dcat := factor(dose_uM)]
    f_tot_c <- tryCatch(lm(if (multiplate) A ~ dcat + plate_id else A ~ dcat, dc), error = function(e) NULL)
    f_adj_c <- tryCatch(lm(if (multiplate) A ~ dcat + M + plate_id else A ~ dcat + M, dc), error = function(e) NULL)
    if (!is.null(f_tot_c) && !is.null(f_adj_c)) {
      # compare top-vs-bottom dose contrast attenuation
      top <- levels(dc$dcat)[length(levels(dc$dcat))]
      ct <- coef(f_tot_c); ca <- coef(f_adj_c)
      tn <- paste0("dcat", top)
      bt <- if (tn %in% names(ct)) ct[[tn]] else NA_real_
      ba <- if (tn %in% names(ca)) ca[[tn]] else NA_real_
      cat_summary <- if (is.finite(bt) && bt != 0 && is.finite(ba))
        sprintf("cat top-dose A contrast %.3f->%.3f (atten_frac=%.2f)", bt, ba, (bt-ba)/bt) else "categorical_contrast_unstable"
    }
  }
  # leave-one-plate-out attenuation range
  lopo_frac <- c()
  for (pl in unique(d$plate_id)) {
    dd <- d[plate_id != pl]; ddc <- dd[is.finite(A) & is.finite(M) & is.finite(logdose)]
    fT <- fit_lin(ddc, "A")   # same jointly-complete sample as the adjusted fit (apples-to-apples attenuation)
    mp <- uniqueN(ddc$plate_id) > 1
    fAdj <- tryCatch(lm(if (mp) A ~ logdose + M + plate_id else A ~ logdose + M, ddc), error = function(e) NULL)
    if (!is.null(fAdj) && is.finite(fT$b) && abs(fT$b) > 1e-9 && "logdose" %in% rownames(coef(summary(fAdj)))) {
      ba2 <- coef(summary(fAdj))["logdose","Estimate"]; lopo_frac <- c(lopo_frac, (fT$b - ba2) / fT$b)
    }
  }
  lopo_range <- if (length(lopo_frac) >= 2) sprintf("[%.2f, %.2f]", min(lopo_frac), max(lopo_frac)) else "NA"
  # magnitude label honestly handles NEGATIVE attenuation (adding M makes the dose coef larger -> no
  # attenuation / suppression), and appends the collinearity caveat (with only 3 doses dose~M is near-collinear).
  mag <- if (!interpretable) "not_interpretable_weak_bA_total"
         else if (is.finite(atten_frac) && atten_frac > 1) "sign_reversal_after_adjustment"
         else if (is.finite(atten_frac) && atten_frac >= 0.5) "descriptive_attenuation_substantial"
         else if (is.finite(atten_frac) && atten_frac >= 0.2) "descriptive_attenuation_partial"
         else if (is.finite(atten_frac) && atten_frac >= -0.2) "descriptive_attenuation_minimal"
         else "adjustment_amplifies_not_attenuates"
  icode <- if (!interpretable) mag else paste0(mag, if (collin_flag) "_collinear_fragile" else "")
  att_rows[[k]] <- data.table(
    anchor_id = aid, window_id = wid, n_wells = fA_tot$n, n_plates = uniqueN(d$plate_id),
    bA_total = bA_tot, se_bA_total = fA_tot$se, tA_total = fA_tot$t,
    bM_anchor = fM_anc$b, se_bM_anchor = fM_anc$se, tM_anchor = fM_anc$t,
    bA_adjusted_for_M = bA_adj, se_bA_adjusted_for_M = se_adj, tA_adjusted_for_M = tA_adj,
    beta_M_in_A_model = beta_M, attenuation_absolute = atten_abs, attenuation_fraction = atten_frac,
    attenuation_interpretable = interpretable, collinearity_flag = collin_flag,
    model_df_total = fA_tot$df, model_df_adjusted = dfa,
    categorical_model_available = cat_available, categorical_attenuation_summary = cat_summary %||% NA_character_,
    leave_one_plate_attenuation_range = lopo_range, interpretation_code = icode,
    mediation_like_adjustment_possible = !is.null(fit_adj) && is.finite(bA_adj) && is.finite(beta_M),  # estimable only if the adjusted fit succeeded
    co_response_nomination_possible = isTRUE(wd$selected),  # only a selected (real local M response) window can nominate a co-response
    collinearity_vif = vif)
}
attenuation <- rbindlist(att_rows)
safe_fwrite(attenuation[, !"collinearity_vif"], out_path("morph_anchor_mediation_like_attenuation.csv"))
mlog("Part E: wrote morph_anchor_mediation_like_attenuation.csv (", nrow(attenuation), " windows)")

# =====================================================================================================
# PART F — SINGLE-PLATE / NO-REPLICATE PSEUDO-SCREEN  (1 well per dose per plate)
# =====================================================================================================
classify_window <- function(M_e2e, A_e2e, M_lm, M_mh, A_lm, A_mh) {
  Mr <- is.finite(M_e2e) && abs(M_e2e) >= DESC_CHANGE_MIN
  Ar <- is.finite(A_e2e) && abs(A_e2e) >= DESC_CHANGE_MIN
  if (!Mr && !Ar) return("indeterminate")
  if (Mr && !Ar) return("M_only")
  if (!Mr && Ar) return("A_only")
  # both respond: check within-window proportionality (sign stability of sub-interval changes)
  m_stable <- is.finite(M_lm) && is.finite(M_mh) &&
    (sign_db(M_lm,1,DEADBAND_EPS)==0 || sign_db(M_mh,1,DEADBAND_EPS)==0 || sign_db(M_lm,1,DEADBAND_EPS)==sign_db(M_mh,1,DEADBAND_EPS))
  a_stable <- is.finite(A_lm) && is.finite(A_mh) &&
    (sign_db(A_lm,1,DEADBAND_EPS)==0 || sign_db(A_mh,1,DEADBAND_EPS)==0 || sign_db(A_lm,1,DEADBAND_EPS)==sign_db(A_mh,1,DEADBAND_EPS))
  if (!m_stable || !a_stable) return("nonproportional")
  if (sign(M_e2e) == sign(A_e2e)) "coordinated_same_direction" else "coordinated_opposite_direction"
}
is_coupled <- function(cls) cls %in% c("coordinated_same_direction","coordinated_opposite_direction")

ps_rows <- list(); rec_rows <- list()
for (k in seq_along(window_defs)) {
  wd <- window_defs[[k]]; wid <- wd$window_id; aid <- wd$anchor_id; regime <- wd$regime
  d <- window_well_table(wid)
  triple <- sort(unique(d$rank))
  if (length(triple) < 3) next
  lo <- triple[1]; mid <- triple[2]; hi <- triple[3]
  bsdM <- base_sd_tab[solvent_regime == regime & feature == PRIMARY_M, .(plate_id, bsdM = base_sd)]
  bsdA <- base_sd_tab[solvent_regime == regime & feature == PRIMARY_A, .(plate_id, bsdA = base_sd)]
  per_plate_class <- c()
  for (pl in sort(unique(d$plate_id))) {
    dp <- d[plate_id == pl]
    Mlo <- dp[rank==lo]$M[1]; Mmid <- dp[rank==mid]$M[1]; Mhi <- dp[rank==hi]$M[1]
    Alo <- dp[rank==lo]$A[1]; Amid <- dp[rank==mid]$A[1]; Ahi <- dp[rank==hi]$A[1]
    bM <- bsdM[plate_id==pl]$bsdM[1]; bA <- bsdA[plate_id==pl]$bsdA[1]
    M_lm <- (Mmid-Mlo)/bM; M_mh <- (Mhi-Mmid)/bM; M_e2e <- (Mhi-Mlo)/bM
    A_lm <- (Amid-Alo)/bA; A_mh <- (Ahi-Amid)/bA; A_e2e <- (Ahi-Alo)/bA
    Mdet <- is.finite(M_e2e) && abs(M_e2e) >= DESC_CHANGE_MIN
    Adet <- is.finite(A_e2e) && abs(A_e2e) >= DESC_CHANGE_MIN
    cls <- classify_window(M_e2e, A_e2e, M_lm, M_mh, A_lm, A_mh)
    nom <- is_coupled(cls)
    desc_ratio <- if (is.finite(M_e2e) && abs(M_e2e) >= DEADBAND_EPS) A_e2e / M_e2e else NA_real_
    per_plate_class <- c(per_plate_class, cls)
    ps_rows[[length(ps_rows)+1]] <- data.table(
      anchor_id = aid, window_id = wid, plate_id = pl,
      dose_low = dp[rank==lo]$dose_uM[1], dose_mid = dp[rank==mid]$dose_uM[1], dose_high = dp[rank==hi]$dose_uM[1],
      M_low = Mlo, M_mid = Mmid, M_high = Mhi, A_low = Alo, A_mid = Amid, A_high = Ahi,
      M_change_low_mid = M_lm, M_change_mid_high = M_mh, M_change_end_to_end = M_e2e,
      A_change_low_mid = A_lm, A_change_mid_high = A_mh, A_change_end_to_end = A_e2e,
      M_response_detected_descriptive = Mdet, A_response_detected_descriptive = Adet,
      A_over_M_descriptive_ratio = desc_ratio, pseudo_screen_class = cls, pseudo_screen_nomination = nom,
      reason = sprintf("|Mstd|=%.2f |Astd|=%.2f -> %s", abs(M_e2e), abs(A_e2e), cls))
  }
  # full three-plate class from plate-median window stats (reuse Part C window row)
  wr <- windows[window_id == wid]
  full_cls <- classify_window(wr$M_end_to_end_change, wr$A_end_to_end_change,
                              wr$M_adjacent_change_low_mid, wr$M_adjacent_change_mid_high,
                              wr$A_adjacent_change_low_mid, wr$A_adjacent_change_mid_high)
  n_sp <- length(per_plate_class)
  n_couple <- sum(vapply(per_plate_class, is_coupled, logical(1)))
  n_same <- sum(per_plate_class == full_cls)
  rec_frac <- if (n_sp > 0) n_same / n_sp else NA_real_
  # COUNT-based ">=2 of 3" semantics (avoid the 2/3 >= 0.67 IEEE pitfall that makes the moderate band
  # unreachable). The 'candidate' wording is gated on the full-data class actually being a COUPLING class:
  # recovering a null/indeterminate class is class-stability, NOT a coupling candidate.
  full_coupled <- is_coupled(full_cls)
  concl <- if (n_sp < 3) "not_evaluable"
           else if (!full_coupled) "non_coupling_full_class_no_candidate"
           else if (n_same >= n_sp) "strong_no_replicate_screen_candidate"
           else if (n_same >= 2L)   "moderate_no_replicate_screen_candidate"
           else "fragile_without_replicates"
  claim <- if (!full_coupled) "No coupling co-response at full-data level; nothing to recover (class stability only)."
           else if (n_same >= 2L) "Descriptive co-response nomination recoverable from a 3-concentration unreplicated single-plate screen (>=2 of 3 plates same-class)."
           else "Coupling seen with 3 plates but NOT reliably recovered single-plate (<2 of 3); replicate plates needed even to nominate."
  rec_rows[[length(rec_rows)+1]] <- data.table(
    anchor_id = aid, window_id = wid, full_three_plate_class = full_cls,
    n_single_plate_pseudoscreens = n_sp, n_single_plate_nominate_coupled = n_couple,
    n_single_plate_same_class_as_full = n_same, recovery_fraction = rec_frac,
    conclusion_for_no_replicate_screen = concl, claim_allowed = claim)
}
pseudoscreen <- rbindlist(ps_rows); recovery <- rbindlist(rec_rows)
safe_fwrite(pseudoscreen, out_path("morph_anchor_single_plate_pseudoscreen.csv"))
safe_fwrite(recovery, out_path("morph_anchor_no_replicate_recovery_summary.csv"))
mlog("Part F: wrote pseudoscreen (", nrow(pseudoscreen), " plate-rows) + recovery summary (", nrow(recovery), " windows)")

# =====================================================================================================
# PART G — WITHIN-WELL CELL-LEVEL ASSOCIATION  (secondary; cannot establish treatment-level direction)
# =====================================================================================================
assert_file(PUB_CELLS, "cell table (results/blinded/02_cell_table.rds)")
cells <- readRDS(PUB_CELLS); setDT(cells)
assoc_rows <- list()
for (k in seq_along(window_defs)) {
  wd <- window_defs[[k]]; wid <- wd$window_id; aid <- wd$anchor_id
  if (!isTRUE(wd$selected)) next   # secondary: only for selected windows
  d <- window_well_table(wid)
  triple <- sort(unique(d$rank)); names_pos <- c("low","mid","high")
  for (r in seq_along(triple)) {
    wells <- d[rank == triple[r]]
    for (wi in seq_len(nrow(wells))) {
      wll <- wells[wi]
      cc <- cells[well_id == wll$well_id & is.finite(A_level) & is.finite(M_level)]
      n_complete <- nrow(cc)
      pr <- sr <- NA_real_
      if (n_complete >= 10) {
        pr <- suppressWarnings(cor(cc$A_level, cc$M_level, method = "pearson"))
        sr <- suppressWarnings(cor(cc$A_level, cc$M_level, method = "spearman"))
      }
      assoc_rows[[length(assoc_rows)+1]] <- data.table(
        anchor_id = aid, window_id = wid, condition_id = wll$condition_id, dose_uM = wll$dose_uM,
        plate_id = wll$plate_id, surrogate_well_id = wll$well_id, n_cells_complete = n_complete,
        pearson_A_M = pr, spearman_A_M = sr, A_metric = PRIMARY_A, M_metric = PRIMARY_M,
        area_adjusted_sensitivity_available = ("cell_area" %in% names(cells)),
        dose_pos = names_pos[r],
        notes = if (n_complete < 10) "too_few_complete_cells_for_correlation" else "within_well_no_treatment_direction")
    }
  }
}
within_assoc <- if (length(assoc_rows)) rbindlist(assoc_rows) else
  data.table(anchor_id=character(),window_id=character(),condition_id=character(),dose_uM=numeric(),
             plate_id=character(),surrogate_well_id=character(),n_cells_complete=integer(),
             pearson_A_M=numeric(),spearman_A_M=numeric(),A_metric=character(),M_metric=character(),
             area_adjusted_sensitivity_available=logical(),dose_pos=character(),notes=character())
safe_fwrite(within_assoc[, !"dose_pos"], out_path("morph_anchor_within_well_cell_association.csv"))

# within-well summary by window
wa_sum_rows <- list()
for (wid in unique(within_assoc$window_id)) {
  a <- within_assoc[window_id == wid]
  med_at <- function(pos, col) { v <- a[dose_pos == pos][[col]]; if (length(v) && any(is.finite(v))) median(v, na.rm = TRUE) else NA_real_ }
  rng_at <- function(pos, col) { v <- a[dose_pos == pos][[col]]; v <- v[is.finite(v)]; if (length(v)) diff(range(v)) else NA_real_ }
  mp_lo <- med_at("low","pearson_A_M"); mp_mid <- med_at("mid","pearson_A_M"); mp_hi <- med_at("high","pearson_A_M")
  pattern <- {
    vals <- c(mp_lo, mp_mid, mp_hi)
    # require ALL THREE dose-position medians to be estimable; otherwise the pattern (consistent/weak) would
    # be asserted from only one or two positions.
    if (!all(is.finite(vals))) "insufficient_complete_positions"
    else if (all(abs(vals) < 0.1)) "weak_within_well_association"
    else if (all(vals > 0.1)) "consistent_positive_within_well"
    else if (all(vals < -0.1)) "consistent_negative_within_well"
    else "heterogeneous_within_well"
  }
  wa_sum_rows[[length(wa_sum_rows)+1]] <- data.table(
    anchor_id = a$anchor_id[1], window_id = wid,
    median_pearson_low = mp_lo, median_pearson_mid = mp_mid, median_pearson_high = mp_hi,
    median_spearman_low = med_at("low","spearman_A_M"), median_spearman_mid = med_at("mid","spearman_A_M"),
    median_spearman_high = med_at("high","spearman_A_M"),
    range_pearson_low = rng_at("low","pearson_A_M"), range_pearson_mid = rng_at("mid","pearson_A_M"),
    range_pearson_high = rng_at("high","pearson_A_M"),
    association_strength_pattern = pattern,
    interpretation_code = paste0("within_well_only_no_treatment_direction;", pattern))
}
within_summary <- if (length(wa_sum_rows)) rbindlist(wa_sum_rows) else
  data.table(anchor_id=character(),window_id=character(),median_pearson_low=numeric(),median_pearson_mid=numeric(),
             median_pearson_high=numeric(),median_spearman_low=numeric(),median_spearman_mid=numeric(),
             median_spearman_high=numeric(),range_pearson_low=numeric(),range_pearson_mid=numeric(),
             range_pearson_high=numeric(),association_strength_pattern=character(),interpretation_code=character())
safe_fwrite(within_summary, out_path("morph_anchor_within_well_summary.csv"))
mlog("Part G (SECONDARY; SELECTED windows only = ", length(Filter(function(z) isTRUE(z$selected), window_defs)),
     " of ", length(window_defs), " candidate windows): wrote within-well association (", nrow(within_assoc),
     " wells) + summary (", nrow(within_summary), " windows)")

# =====================================================================================================
# PART H — FINAL CLASSIFICATION  (one row per morphology-anchor window)
# =====================================================================================================
cls_rows <- list()
for (k in seq_along(window_defs)) {
  wd <- window_defs[[k]]; wid <- wd$window_id; aid <- wd$anchor_id
  wr <- windows[window_id == wid]; sr <- slopes[window_id == wid]; ar <- attenuation[window_id == wid]
  rc <- recovery[window_id == wid]
  morph_valid <- aid2class[[aid]] == "morphology_anchor" && isTRUE(aid2prim[[aid]])
  M_resp <- is.finite(wr$M_end_to_end_change) && abs(wr$M_end_to_end_change) >= DESC_CHANGE_MIN &&
    isTRUE(wr$M_plate_sign_agreement) && isTRUE(wr$selected_for_primary_analysis)
  A_resp <- is.finite(wr$A_end_to_end_change) && abs(wr$A_end_to_end_change) >= DESC_CHANGE_MIN
  # dose-order: where does the larger change sit (low_mid vs mid_high) for M vs A
  M_locus <- if (abs(wr$M_adjacent_change_mid_high) >= abs(wr$M_adjacent_change_low_mid)) "mid_high" else "low_mid"
  A_locus <- if (abs(wr$A_adjacent_change_mid_high) >= abs(wr$A_adjacent_change_low_mid)) "mid_high" else "low_mid"
  selected <- isTRUE(wr$selected_for_primary_analysis)
  dose_order_class <- if (!selected) "window_not_selected"
    else if (!M_resp) "no_morphology_response"
    else if (!A_resp) "morphology_only"
    else if (M_locus == "low_mid" && A_locus == "mid_high") "morphology_first"
    else if (M_locus == A_locus) "morphology_coincident"
    else if (M_locus == "mid_high" && A_locus == "low_mid") "ATeam_at_lower_dose"
    else "morphology_coincident"
  # distinguish "window not selected" from "anchor genuinely shows no usable morphology response"
  co_response_class <- if (!selected) "window_not_selected_for_primary"
    else if (!M_resp) "no_usable_morphology_anchor"
    else if (!A_resp) "morphology_response_no_ATeam_coresponse"
    else if (dose_order_class == "ATeam_at_lower_dose") "ATeam_at_lower_dose_not_morphology_anchored"
    else if (dose_order_class == "morphology_first") "morphology_first_ATeam_coresponse"
    else "morphology_coincident_ATeam_coresponse"
  recov <- rc$recovery_fraction %||% NA_real_
  n_same_pl <- rc$n_single_plate_same_class_as_full %||% NA_integer_   # count-based ">=2 of 3" (avoids 2/3>=0.67 pitfall)
  recovered2of3 <- is.finite(n_same_pl) && n_same_pl >= 2L
  plate_agree_good <- isTRUE(wr$M_plate_sign_agreement) && isTRUE(wr$A_plate_sign_agreement)
  qc_clean <- !isTRUE(sr$low_retention_flag) && !isTRUE(sr$saturation_flag) && !isTRUE(sr$floor_flag)
  # evidence level cascade
  level <- 0L
  if (morph_valid && M_resp) {
    if (!A_resp) level <- 1L
    else {
      coresp_ok <- co_response_class %in% c("morphology_first_ATeam_coresponse","morphology_coincident_ATeam_coresponse")
      if (!coresp_ok) level <- 1L
      else if (!(plate_agree_good && qc_clean)) level <- 2L   # low retention / sat / floor / weak plate agreement -> cap at 2
      else if (recovered2of3) {
        robust4 <- isTRUE(sr$ratio_reportable) && isTRUE(sr$ratio_plate_robust) &&
          isTRUE(sr$one_slope_adequate_M) && isTRUE(sr$one_slope_adequate_A) && !isTRUE(sr$leave_one_plate_fragility_flag)
        level <- if (robust4) 4L else 3L
      } else level <- 2L
    }
  }
  no_rep_use <- rc$conclusion_for_no_replicate_screen %||% "not_evaluable"
  # replicate-well dependence is only meaningful when the full-data class is actually a COUPLING class;
  # for a null/non-coupling full class, plate agreement is class-stability of "nothing", not recovery.
  full_coupled_h <- grepl("coordinated", rc$full_three_plate_class %||% "")
  rep_dep <- if (!isTRUE(full_coupled_h)) "non_coupling_class_stability_only"
             else if (!is.finite(n_same_pl)) "unknown"
             else if (n_same_pl >= 3L) "low_dependence_recovers_single_plate"
             else if (n_same_pl >= 2L) "moderate_dependence"
             else "high_dependence_needs_replicate_plates"
  claim_l1 <- if (co_response_class == "ATeam_at_lower_dose_not_morphology_anchored")
                "Morphology and ATeam reporter both change, but the ATeam change is at a lower dose than morphology: NOT a morphology-anchored co-response."
              else "Morphology response detected; ATeam reporter does not co-respond in this window."
  claim <- switch(as.character(level),
    "0" = "No usable morphology-anchor response.",
    "1" = claim_l1,
    "2" = "Descriptive morphology-anchored co-response candidate (plate agreement or QC weak).",
    "3" = "Screening-level structure-function nomination; likely recoverable from a three-concentration unreplicated screen.",
    "4" = "Strong proof-of-principle candidate for morphology-anchored structure-function coupling; not definitive mediation.")
  key_lim <- if (level >= 3) "Cross-sectional; direction anchored by predeclared class only; no within-plate replicate wells; follow-up (replication, time ordering, selective morphology perturbation/rescue, orthogonal readouts) needed before ANY causal interpretation."
             else if (level == 2) "Weak plate agreement / QC; co-response is descriptive only."
             else if (co_response_class == "ATeam_at_lower_dose_not_morphology_anchored") "ATeam and morphology both change, but the ATeam change is at a lower dose than morphology (not morphology-anchored); QC-weak/toxic local window."
             else if (level == 1) "Morphology moves without ATeam co-response in this local window."
             else if (!selected) "Window not selected: M-response selection gates not met (see transition_windows.exclusion_reason)."
             else "No robust local morphology response to anchor on."
  cls_rows[[k]] <- data.table(
    anchor_id = aid, window_id = wid, dose_low = wr$dose_low, dose_mid = wr$dose_mid, dose_high = wr$dose_high,
    morphology_anchor_valid = morph_valid, ATeam_coresponse_detected = A_resp && M_resp,
    dose_order_class = dose_order_class, co_response_class = co_response_class,
    ratio_reportable = sr$ratio_reportable %||% FALSE, ratio_A_over_M = sr$ratio_A_over_M %||% NA_real_,
    fieller_low = sr$fieller_low %||% NA_real_, fieller_high = sr$fieller_high %||% NA_real_,
    attenuation_interpretable = ar$attenuation_interpretable %||% FALSE,
    attenuation_fraction = ar$attenuation_fraction %||% NA_real_,
    single_plate_recovery_fraction = recov,
    no_replicate_screen_usefulness = no_rep_use, replicate_well_dependence = rep_dep,
    structure_function_evidence_level = level, claim_allowed = claim, key_limitation = key_lim,
    anchor_class = aid2class[[aid]])
}
classification <- rbindlist(cls_rows)
setorder(classification, -structure_function_evidence_level, anchor_id, window_id)
safe_fwrite(classification[, !"anchor_class"], out_path("morph_anchor_structure_function_classification.csv"))
mlog("Part H: wrote classification (", nrow(classification), " windows; max level = ",
     max(classification$structure_function_evidence_level), ")")

# carry objects for figures/summary
safe_saveRDS(list(panel=panel, anchor_qc=anchor_qc, landscape=landscape, windows=windows, slopes=slopes,
                  attenuation=attenuation, pseudoscreen=pseudoscreen, recovery=recovery,
                  within_summary=within_summary, classification=classification, window_defs=window_defs,
                  base_sd=base_sd_tab, aid2class=aid2class, aid2prim=aid2prim),
             priv_path("morph_anchor_objects.rds"))

# =====================================================================================================
# FIGURES
# =====================================================================================================
source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1])),
                 "make_morph_anchor_figures.R"))
make_all_figures(landscape, windows, slopes, recovery, classification, pseudoscreen, window_defs,
                 wide, aid2bid, aid2class, FIGDIR)
mlog("Figures: wrote 7 figures to ", FIGDIR)

# =====================================================================================================
# PART I — MANAGER-READY SUMMARY + REPRODUCIBILITY
# =====================================================================================================
source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1])),
                 "write_summary_and_repro.R"))
write_summary(anchor_qc, windows, slopes, attenuation, recovery, classification, OUTDIR)
write_repro(OUTDIR, ROOT, t_start, log_lines$v)
mlog("Part I: wrote MORPH_ANCHOR_SUMMARY.md + RUN_LOG.txt + sessionInfo.txt + output_hashes.csv")
mlog("morph_anchor DONE in ", round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1), "s")

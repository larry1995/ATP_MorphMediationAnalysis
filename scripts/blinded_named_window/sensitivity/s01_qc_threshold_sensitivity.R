#!/usr/bin/env Rscript
# s01_qc_threshold_sensitivity.R
#
# §3 QC-THRESHOLD SENSITIVITY (descriptive). Re-evaluates, for each requested
# named window, how close it is to a stronger conclusion when the strict QC gates
# are relaxed incrementally. The PRIMARY strict-gate result is the reference and
# is NEVER promoted: this layer only measures proximity.
#
# Method: the gates are post-hoc booleans on a single per-window shared-design
# fit (retention is a pass/fail gate, NOT a well filter, so no threshold changes
# the fitted slopes). We therefore re-fit each window's primary level_to_level
# pair (A_level_median ~ log10 dose + plate ; M_level_median ~ ...) ONCE from the
# frozen public well-level summaries, capture the CONTINUOUS underlying
# statistics (lack-of-fit p, plate sign agreement, min retention, ceiling/floor
# fractions), and evaluate the full gate grid from those. The primary
# configuration is anchored to reproduce local_slope_ratios_by_endpoint_family.csv.
#
# No expected-sign / wrong-sign rule is used anywhere. Fieller intervals are kept
# explicit and are NEVER converted from unbounded to finite.
#
# Inputs  (READ-ONLY): 04_well_distribution_summaries.csv, all_compound_conclusions.csv,
#                      local_slope_ratios_by_endpoint_family.csv
# Outputs (sensitivity/): qc_threshold_sensitivity.csv, gate_proximity_to_Level4.csv,
#                         qc_threshold_sensitivity_anchor_log.txt

suppressPackageStartupMessages(library(data.table))

args0 <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)[1]
SDIR <- if (!is.na(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)) else getwd()
ROOT <- normalizePath(file.path(SDIR, "..", "..", ".."), mustWork = TRUE)
Sys.setenv(ATPMM_ROOT = ROOT)
source(file.path(SDIR, "..", "_config.R"))   # constants (RETENTION_MIN, DENOM_GATE_T, ALPHA, ...), WINDOWS, deny_scan_named, PUB

SENS <- file.path(PUB, "sensitivity")
dir.create(SENS, showWarnings = FALSE, recursive = TRUE)
set.seed(SEED)
STOP <- function(...) stop(sprintf(...), call. = FALSE)

A_EP <- "A_level_median"; M_EP <- "M_level_median"   # primary level_to_level pair
ALPHA_RELAXED <- 0.01                                 # relaxed one-slope curvature threshold

# ---- inputs ----------------------------------------------------------------
need <- file.path(PUB, c("04_well_distribution_summaries.csv",
                         "all_compound_conclusions.csv",
                         "local_slope_ratios_by_endpoint_family.csv"))
miss <- need[!file.exists(need)]
if (length(miss)) STOP("Missing required input(s): %s", paste(miss, collapse = ", "))
well   <- fread(need[1])
concl  <- fread(need[2])
ratios <- fread(need[3])

# ---- faithful fit (copied from 01_analyze fit_endpoint / fieller_ratio, extended to expose continuous stats) ----
fit_one <- function(d, ycol) {
  d <- copy(d[is.finite(get(ycol)) & is.finite(dose_uM) & dose_uM > 0])
  nd <- uniqueN(d$dose_uM); np <- uniqueN(d$plate_id)
  out <- list(n_wells = nrow(d), n_dose = nd, n_plates = np,
              b = NA_real_, se = NA_real_, t = NA_real_,
              lack_of_fit_p = NA_real_, plate_sign_agreement = NA_real_,
              n_plate_slopes = 0L, lopo_stable = FALSE)
  if (!nrow(d) || nd < 2L || np < 2L) return(out)
  d[, `:=`(y = get(ycol), logdose = log10(dose_uM), plate_fac = factor(plate_id))]
  p <- 2L + (np - 1L); df <- nrow(d) - p
  if (df < 1L) return(out)
  fit <- tryCatch(lm(y ~ logdose + plate_fac, data = d), error = function(e) NULL)
  if (is.null(fit)) return(out)
  co <- tryCatch(summary(fit)$coef, error = function(e) NULL)
  if (is.null(co) || !"logdose" %in% rownames(co)) return(out)
  out$b <- co["logdose", "Estimate"]; out$se <- co["logdose", "Std. Error"]; out$t <- co["logdose", "t value"]
  if (nd >= 3L) {
    out$lack_of_fit_p <- tryCatch({
      fit_cat <- lm(y ~ factor(dose_uM) + plate_fac, data = d)
      as.numeric(anova(fit, fit_cat)[2, "Pr(>F)"])
    }, error = function(e) NA_real_)
  }
  ps <- d[, {
    if (.N >= 2L && uniqueN(dose_uM) >= 2L) .(plate_slope = as.numeric(tryCatch(coef(lm(y ~ logdose))[2], error = function(e) NA_real_)))
    else .(plate_slope = NA_real_)
  }, by = plate_id]
  ps <- ps[is.finite(plate_slope)]
  out$n_plate_slopes <- nrow(ps)
  if (is.finite(out$b) && nrow(ps)) out$plate_sign_agreement <- mean(sign(ps$plate_slope) == sign(out$b))
  lopo <- d[, {
    dd <- d[plate_id != .BY$plate_id]
    if (uniqueN(dd$plate_id) < 2L || uniqueN(dd$dose_uM) < 2L) .(b = NA_real_, t = NA_real_)
    else {
      ff <- tryCatch(lm(y ~ logdose + factor(plate_id), data = dd), error = function(e) NULL)
      cc <- if (is.null(ff)) NULL else tryCatch(summary(ff)$coef, error = function(e) NULL)
      if (is.null(cc) || !"logdose" %in% rownames(cc)) .(b = NA_real_, t = NA_real_)
      else .(b = cc["logdose", "Estimate"], t = cc["logdose", "t value"])
    }
  }, by = plate_id]
  lopo <- lopo[is.finite(b) & is.finite(t)]
  out$lopo_stable <- nrow(lopo) >= 1L && all(sign(lopo$b) == sign(out$b)) && all(abs(lopo$t) >= 2)
  out
}

fieller_ratio <- function(num, den, var_num, var_den, cov_num_den, df) {
  out <- list(ratio = NA_real_, low = NA_real_, high = NA_real_, type = "not_available")
  if (!all(is.finite(c(num, den, var_num, var_den, cov_num_den, df))) || df < 1L || den == 0) return(out)
  out$ratio <- num / den
  tc <- qt(0.975, df)
  a <- den^2 - tc^2 * var_den
  b <- -2 * den * num + 2 * tc^2 * cov_num_den
  cc <- num^2 - tc^2 * var_num
  disc <- b^2 - 4 * a * cc
  if (a <= 0 || disc < 0) { out$type <- "unbounded_or_disjoint"; return(out) }
  roots <- c((-b - sqrt(disc)) / (2 * a), (-b + sqrt(disc)) / (2 * a))
  out$low <- min(roots); out$high <- max(roots); out$type <- "bounded"; out
}

# ---- per-window single fit capturing all continuous gate statistics ----
fit_window <- function(w) {
  d <- copy(w[is.finite(get(A_EP)) & is.finite(get(M_EP)) & is.finite(dose_uM) & dose_uM > 0])
  res <- list(n_wells = nrow(d), n_dose = uniqueN(d$dose_uM), n_plates = uniqueN(d$plate_id),
              bA = NA_real_, seA = NA_real_, tA = NA_real_, lofA = NA_real_, sgA = NA_real_, npA = 0L, lopoA = FALSE,
              bM = NA_real_, seM = NA_real_, tM = NA_real_, lofM = NA_real_, sgM = NA_real_, npM = 0L, lopoM = FALSE,
              cov = NA_real_, ratio = NA_real_, fieller_low = NA_real_, fieller_high = NA_real_, fieller_type = "not_available",
              min_retention = NA_real_, any_sat_flag = NA, max_ceiling_frac = NA_real_, max_floor_frac = NA_real_)
  if (res$n_dose < 2L || res$n_plates < 2L) return(res)
  fA <- fit_one(d, A_EP); fM <- fit_one(d, M_EP)
  res$bA <- fA$b; res$seA <- fA$se; res$tA <- fA$t; res$lofA <- fA$lack_of_fit_p; res$sgA <- fA$plate_sign_agreement; res$npA <- fA$n_plate_slopes; res$lopoA <- fA$lopo_stable
  res$bM <- fM$b; res$seM <- fM$se; res$tM <- fM$t; res$lofM <- fM$lack_of_fit_p; res$sgM <- fM$plate_sign_agreement; res$npM <- fM$n_plate_slopes; res$lopoM <- fM$lopo_stable
  res$min_retention   <- suppressWarnings(min(d$retention, na.rm = TRUE))
  res$any_sat_flag    <- any(d$flag_ateam_ceiling_accum %in% TRUE | d$flag_ateam_floor_accum %in% TRUE, na.rm = TRUE)
  res$max_ceiling_frac <- suppressWarnings(max(d$A_ceiling_fraction, na.rm = TRUE))
  res$max_floor_frac   <- suppressWarnings(max(d$A_floor_fraction, na.rm = TRUE))
  if (all(is.finite(c(res$bA, res$bM, res$seA, res$seM)))) {
    d[, `:=`(A_y = get(A_EP), M_y = get(M_EP), logdose = log10(dose_uM), plate_fac = factor(plate_id))]
    p <- 2L + (uniqueN(d$plate_id) - 1L); df <- nrow(d) - p
    if (df >= 1L) {
      fAm <- lm(A_y ~ logdose + plate_fac, data = d); fMm <- lm(M_y ~ logdose + plate_fac, data = d)
      sigma_am <- sum(residuals(fAm) * residuals(fMm)) / df
      X <- model.matrix(fAm); xinv <- solve(crossprod(X))
      res$cov <- sigma_am * xinv["logdose", "logdose"]
      ff <- fieller_ratio(res$bM, res$bA, res$seM^2, res$seA^2, res$cov, df)
      res$ratio <- ff$ratio; res$fieller_low <- ff$low; res$fieller_high <- ff$high; res$fieller_type <- ff$type
    }
  }
  res
}

# ---- post-hoc gate evaluators (parameterised by threshold/rule) ----
g_retention <- function(min_ret, thr) is.na(thr) || (is.finite(min_ret) && min_ret >= thr)        # thr = NA -> "none"
g_denom     <- function(tA, thr)      is.na(thr) || (is.finite(tA) && abs(tA) >= thr)
g_oneslope  <- function(lofA, lofM, rule) {
  if (rule %in% c("ignored", "warn_only")) return(TRUE)
  al <- if (rule == "relaxed") ALPHA_RELAXED else ALPHA
  (is.na(lofA) || lofA >= al) && (is.na(lofM) || lofM >= al)
}
g_plate     <- function(sgA, sgM, npA, npM, rule) {
  if (rule == "none") return(TRUE)
  thr <- if (rule == "strict") 1.0 else 2/3            # two_thirds = primary
  (is.finite(sgA) && npA >= 2L && sgA >= thr) && (is.finite(sgM) && npM >= 2L && sgM >= thr)
}
g_sat       <- function(any_flag, max_ceil, max_floor, rule) {
  if (rule == "ignored") return(TRUE)
  if (rule == "relaxed") return(suppressWarnings(max(c(max_ceil, max_floor), na.rm = TRUE)) < 0.5)
  !isTRUE(any_flag)                                    # primary
}

# refined Fieller vocabulary (explicit; never converted to a finite CI).
fieller_label <- function(type, ratio, low, high, tA) {
  if (type == "not_available") return(if (is.finite(tA) && abs(tA) < 1) "denominator_near_zero" else "not_computed")
  if (type == "bounded" && is.finite(low) && is.finite(high)) {
    rel <- (high - low) / max(abs(ratio), 1e-6)
    return(if (rel <= 2) "finite_informative" else "finite_but_wide")
  }
  if (is.finite(tA) && abs(tA) < 1) "denominator_near_zero" else "unbounded"
}

# ---- threshold grids -------------------------------------------------------
ret_grid   <- data.table(retention_threshold = c("primary(0.60)", "0.50", "0.40", "0.30", "none"), thr = c(0.60, 0.50, 0.40, 0.30, NA))
denom_grid <- data.table(denominator_gate    = c("primary(|t|>=3.2)", "|t|>=2.5", "|t|>=2.0", "|t|>=1.5", "none"), thr = c(3.2, 2.5, 2.0, 1.5, NA))
os_grid    <- c("strict", "relaxed", "warn_only", "ignored")
pc_grid    <- c("strict", "two_thirds", "none")
sat_grid   <- c("primary", "relaxed", "ignored")

PRIM <- list(retention = "primary(0.60)", denom = "primary(|t|>=3.2)", oneslope = "strict", plate = "two_thirds", sat = "primary")
is_extreme  <- function(ret, den, os, pc, sat) ret == "none" || den == "none" || os == "ignored" || pc == "none" || sat == "ignored"
n_relaxed   <- function(ret, den, os, pc, sat) {
  (ret != PRIM$retention) + (den != PRIM$denom) + (os != "strict") + (pc == "none") + (sat != "primary")
}

windows <- WINDOWS$analysis_id
all_runs <- vector("list", length(windows))
prox_rows <- vector("list", length(windows))
anchor_lines <- c(sprintf("QC-threshold sensitivity anchor log  (primary RETENTION_MIN=%.2f, DENOM_GATE_T=%.2f, ALPHA=%.3f)",
                          RETENTION_MIN, DENOM_GATE_T, ALPHA),
                  "primary configuration must reproduce local_slope_ratios_by_endpoint_family.csv (level_to_level, median pair)",
                  "")

for (k in seq_along(windows)) {
  aid <- windows[k]
  w   <- well[analysis_id == aid]
  cc  <- concl[analysis_id == aid]
  bw  <- WINDOWS[analysis_id == aid, window_label_blinded]
  bc  <- WINDOWS[analysis_id == aid, blind_compound_id]
  fitw <- fit_window(w)

  A_resp <- isTRUE(as.logical(cc$A_response_detected))
  M_resp <- isTRUE(as.logical(cc$M_response_detected))
  both   <- A_resp && M_resp
  multi_regime <- isTRUE(as.logical(cc$multi_regime_flag))
  prim_level   <- suppressWarnings(as.integer(cc$evidence_level_0_to_4)); if (length(prim_level) != 1 || is.na(prim_level)) prim_level <- 2L
  lopo_fragility <- !(isTRUE(fitw$lopoA) && isTRUE(fitw$lopoM))
  fl <- fieller_label(fitw$fieller_type, fitw$ratio, fitw$fieller_low, fitw$fieller_high, fitw$tA)
  fieller_bounded <- fitw$fieller_type == "bounded"

  # AUTHORITATIVE reportability = QC slope-gates pass AND the window is not a
  # multi_regime / regime-crossing window. The multi_regime fold mirrors the
  # 02_finalize reconciliation downgrade (a STRUCTURAL design property, NOT a
  # relaxable QC threshold), so the primary row matches the published package and
  # multi_regime windows stay non-reportable under every relaxation.
  reportable <- function(ret, den, os, pc, sat) {
    fitw$n_dose >= 3L &&
      g_denom(fitw$tA, denom_grid[denominator_gate == den, thr]) &&
      fieller_bounded &&
      g_oneslope(fitw$lofA, fitw$lofM, os) &&
      g_plate(fitw$sgA, fitw$sgM, fitw$npA, fitw$npM, pc) &&
      !lopo_fragility &&
      g_retention(fitw$min_retention, ret_grid[retention_threshold == ret, thr]) &&
      g_sat(fitw$any_sat_flag, fitw$max_ceiling_frac, fitw$max_floor_frac, sat) &&
      !multi_regime
  }
  level_for <- function(ret, rep_ok) {
    ret_ok <- g_retention(fitw$min_retention, ret_grid[retention_threshold == ret, thr])
    if (ret_ok && rep_ok) return(4L)        # rep_ok already requires !multi_regime
    if (ret_ok && both) return(3L)
    prim_level
  }
  gates_failed_for <- function(ret, den, os, pc, sat) {
    f <- c(
      if (fitw$n_dose < 3L) "n_dose<3" else "",
      if (!g_denom(fitw$tA, denom_grid[denominator_gate == den, thr])) "denominator" else "",
      if (!fieller_bounded) "fieller_unbounded" else "",
      if (!g_oneslope(fitw$lofA, fitw$lofM, os)) "one_slope" else "",
      if (!g_plate(fitw$sgA, fitw$sgM, fitw$npA, fitw$npM, pc)) "plate_consistency" else "",
      if (lopo_fragility) "leave_one_plate" else "",
      if (!g_retention(fitw$min_retention, ret_grid[retention_threshold == ret, thr])) "retention" else "",
      if (!g_sat(fitw$any_sat_flag, fitw$max_ceiling_frac, fitw$max_floor_frac, sat)) "saturation" else "",
      if (multi_regime) "multi_regime_structural" else ""
    )
    paste(f[nzchar(f)], collapse = ";")
  }

  # anchor check: primary configuration vs published median-pair gate booleans
  prim_rep <- reportable(PRIM$retention, PRIM$denom, PRIM$oneslope, PRIM$plate, PRIM$sat)
  pub <- ratios[analysis_id == aid & endpoint_family == "level_to_level" & A_endpoint == A_EP]
  if (nrow(pub) == 1L) {
    chk <- c(
      sprintf("denom: recomputed=%s published=%s", g_denom(fitw$tA, 3.2), isTRUE(as.logical(pub$denominator_gate_pass))),
      sprintf("oneslope: recomputed=%s published=%s", g_oneslope(fitw$lofA, fitw$lofM, "strict"), isTRUE(as.logical(pub$one_slope_adequacy))),
      sprintf("plate: recomputed=%s published=%s", g_plate(fitw$sgA, fitw$sgM, fitw$npA, fitw$npM, "two_thirds"), isTRUE(as.logical(pub$plate_consistency))),
      sprintf("retention: recomputed=%s published=%s", g_retention(fitw$min_retention, 0.60), isTRUE(as.logical(pub$retention_qc))),
      sprintf("saturation: recomputed=%s published=%s", g_sat(fitw$any_sat_flag, fitw$max_ceiling_frac, fitw$max_floor_frac, "primary"), isTRUE(as.logical(pub$saturation_qc))),
      sprintf("fieller_type: recomputed=%s published=%s", fitw$fieller_type, pub$fieller_type),
      sprintf("ratio_reportable: recomputed=%s published=%s", prim_rep, isTRUE(as.logical(pub$ratio_reportable)))
    )
    anchor_lines <<- c(anchor_lines, sprintf("[%s / %s]", aid, bw), paste0("  ", chk), "")
  } else {
    anchor_lines <<- c(anchor_lines, sprintf("[%s / %s]  WARNING: no published median-pair row to anchor", aid, bw), "")
  }

  # full factorial grid
  grid <- CJ(retention_threshold = ret_grid$retention_threshold,
             denominator_gate    = denom_grid$denominator_gate,
             one_slope_rule      = os_grid,
             plate_consistency_rule = pc_grid,
             saturation_floor_rule  = sat_grid, sorted = FALSE)
  grid[, `:=`(blind_window_id = bw, blind_compound_id = bc,
              A_response_detected = A_resp, M_response_detected = M_resp,
              fieller_type = fl,
              slope_ratio = if (is.finite(fitw$ratio)) round(fitw$ratio, 4) else NA_real_,
              fieller_low = if (fieller_bounded) round(fitw$fieller_low, 4) else NA_real_,
              fieller_high = if (fieller_bounded) round(fitw$fieller_high, 4) else NA_real_)]
  grid[, slope_ratio_reportable := mapply(reportable, retention_threshold, denominator_gate,
                                          one_slope_rule, plate_consistency_rule, saturation_floor_rule)]
  grid[, evidence_level := mapply(function(ret, rep_ok) level_for(ret, rep_ok),
                                  retention_threshold, slope_ratio_reportable)]
  HAC <- c("0" = "no_usable_response", "1" = "single_endpoint_response", "2" = "simple_association",
           "3" = "coordinated_dose_associated_co_response", "4" = "proportional_local_coupling")
  grid[, highest_allowed_conclusion := HAC[as.character(evidence_level)]]
  grid[, gates_failed := mapply(gates_failed_for, retention_threshold, denominator_gate,
                                one_slope_rule, plate_consistency_rule, saturation_floor_rule)]
  grid[, is_primary := retention_threshold == PRIM$retention & denominator_gate == PRIM$denom &
         one_slope_rule == PRIM$oneslope & plate_consistency_rule == PRIM$plate & saturation_floor_rule == PRIM$sat]
  grid[, extreme := mapply(is_extreme, retention_threshold, denominator_gate, one_slope_rule, plate_consistency_rule, saturation_floor_rule)]
  grid[, changed_from_primary := (evidence_level != prim_level) | (slope_ratio_reportable != prim_rep)]
  grid[, interpretation_note := fifelse(is_primary, "primary strict-gate configuration (reference)",
    fifelse(slope_ratio_reportable & !prim_rep & extreme, "reaches reportable slope ratio only under EXTREME relaxation (sensitivity-only)",
    fifelse(slope_ratio_reportable & !prim_rep, "reaches reportable slope ratio under moderate relaxation (sensitivity-only; not primary)",
    fifelse(evidence_level > prim_level, "evidence level increases under relaxation (sensitivity-only)",
    fifelse(evidence_level < prim_level, "evidence level decreases under stricter gate", "no change from primary")))))]
  grid[, sensitivity_run_id := sprintf("%s_R%04d", aid, seq_len(.N))]

  setcolorder(grid, c("blind_window_id", "blind_compound_id", "sensitivity_run_id",
                      "retention_threshold", "denominator_gate", "one_slope_rule",
                      "plate_consistency_rule", "saturation_floor_rule", "fieller_type",
                      "A_response_detected", "M_response_detected", "slope_ratio_reportable",
                      "slope_ratio", "fieller_low", "fieller_high", "evidence_level",
                      "highest_allowed_conclusion", "gates_failed", "changed_from_primary",
                      "interpretation_note"))
  all_runs[[k]] <- grid[, .(blind_window_id, blind_compound_id, sensitivity_run_id,
                            retention_threshold, denominator_gate, one_slope_rule,
                            plate_consistency_rule, saturation_floor_rule, fieller_type,
                            A_response_detected, M_response_detected, slope_ratio_reportable,
                            slope_ratio, fieller_low, fieller_high, evidence_level,
                            highest_allowed_conclusion, gates_failed, changed_from_primary,
                            interpretation_note)]

  # ---- gate proximity to Level 4 ----
  l4 <- grid[evidence_level == 4L]
  reasonable <- grid[extreme == FALSE]
  closest_reasonable <- max(reasonable$evidence_level)
  if (!nrow(l4)) {
    prox_rows[[k]] <- data.table(blind_window_id = bw, current_level = prim_level,
      closest_possible_level_under_reasonable_relaxation = closest_reasonable,
      first_gate_to_relax_that_changes_result = {
        # mildest single-gate relaxation (others primary) that changes the result, if any
        singles <- rbind(
          data.table(gate = "retention",   lab = ret_grid$retention_threshold[-1]),
          data.table(gate = "denominator", lab = denom_grid$denominator_gate[-1]),
          data.table(gate = "one_slope",   lab = c("relaxed", "warn_only", "ignored")),
          data.table(gate = "plate_consistency", lab = "none"),
          data.table(gate = "saturation",  lab = c("relaxed", "ignored")))
        changed <- singles[, {
          rep_ok <- reportable(
            if (gate == "retention") lab else PRIM$retention,
            if (gate == "denominator") lab else PRIM$denom,
            if (gate == "one_slope") lab else PRIM$oneslope,
            if (gate == "plate_consistency") lab else PRIM$plate,
            if (gate == "saturation") lab else PRIM$sat)
          .(flips = rep_ok != prim_rep)
        }, by = .(gate, lab)]
        chg <- changed[flips == TRUE]
        if (nrow(chg)) chg$gate[1] else paste0("multiple_gates_required[", gates_failed_for(PRIM$retention, PRIM$denom, PRIM$oneslope, PRIM$plate, PRIM$sat), "]")
      },
      number_of_gates_needing_relaxation = NA_integer_,
      extreme_relaxation_required = NA,
      conclusion = "not close under tested sensitivity grid")
  } else {
    l4[, nrel := mapply(n_relaxed, retention_threshold, denominator_gate, one_slope_rule, plate_consistency_rule, saturation_floor_rule)]
    min_rel <- min(l4$nrel)
    l4min <- l4[nrel == min_rel]
    extreme_required <- all(l4min$extreme)            # every minimal L4 path needs an extreme level
    any_reasonable_l4 <- any(grid[evidence_level == 4L]$extreme == FALSE)
    first_gate <- {
      singles <- rbind(
        data.table(gate = "retention",   lab = ret_grid$retention_threshold[-1]),
        data.table(gate = "denominator", lab = denom_grid$denominator_gate[-1]),
        data.table(gate = "one_slope",   lab = c("relaxed", "warn_only", "ignored")),
        data.table(gate = "plate_consistency", lab = "none"),
        data.table(gate = "saturation",  lab = c("relaxed", "ignored")))
      changed <- singles[, {
        rep_ok <- reportable(
          if (gate == "retention") lab else PRIM$retention,
          if (gate == "denominator") lab else PRIM$denom,
          if (gate == "one_slope") lab else PRIM$oneslope,
          if (gate == "plate_consistency") lab else PRIM$plate,
          if (gate == "saturation") lab else PRIM$sat)
        .(flips = rep_ok != prim_rep)
      }, by = .(gate, lab)]
      chg <- changed[flips == TRUE]
      if (nrow(chg)) chg$gate[1] else "multiple_gates_required"
    }
    concl_txt <- if (any_reasonable_l4 && min_rel <= 1L && !extreme_required)
      "near-threshold sensitivity candidate" else "no robust proportional coupling"
    prox_rows[[k]] <- data.table(blind_window_id = bw, current_level = prim_level,
      closest_possible_level_under_reasonable_relaxation = closest_reasonable,
      first_gate_to_relax_that_changes_result = first_gate,
      number_of_gates_needing_relaxation = min_rel,
      extreme_relaxation_required = extreme_required,
      conclusion = concl_txt)
  }
}

sens <- rbindlist(all_runs)
prox <- rbindlist(prox_rows)

# firewall: blinded public outputs only
deny_scan_named(sens, "qc_threshold_sensitivity.csv")
deny_scan_named(prox, "gate_proximity_to_Level4.csv")

fwrite(sens, file.path(SENS, "qc_threshold_sensitivity.csv"))
fwrite(prox, file.path(SENS, "gate_proximity_to_Level4.csv"))
writeLines(anchor_lines, file.path(SENS, "qc_threshold_sensitivity_anchor_log.txt"))

cat(sprintf("s01: %d windows x %d runs = %d rows -> qc_threshold_sensitivity.csv\n",
            length(windows), nrow(sens) / length(windows), nrow(sens)))
cat("s01: proximity conclusions:\n"); print(prox[, .(blind_window_id, current_level, closest_possible_level_under_reasonable_relaxation, number_of_gates_needing_relaxation, extreme_relaxation_required, conclusion)])

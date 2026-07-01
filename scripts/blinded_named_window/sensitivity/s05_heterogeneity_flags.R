#!/usr/bin/env Rscript
# s05_heterogeneity_flags.R  (sensitivity / presentation layer; BLINDED, key-free)
#
# TASK 3 -- HETEROGENEITY-TRANSITION FLAGS.
# Per named window, summarise (a) whether the per-well LOCATION of each per-cell
# LEVEL feature trends with dose, and (b) whether the per-well cell-to-cell SPREAD
# (distribution shape) of that feature trends with dose -- and flag the windows
# where a dose-modulated cell-to-cell heterogeneity transition occurs WITHOUT a
# concurrent shift in the per-well median (location). This is purely descriptive:
# no causal, mediation, or directional language is produced anywhere.
#
# Reporter wording (locked allowed vocabulary): "ATeam reporter signal",
# "morphology", "dose-modulated cell-to-cell heterogeneity", "heterogeneity
# transition", "decoupled A-M response", "QC-limited". We never say ATP
# production/turnover, "correct/wrong sign", causation, mediation, or direction.
#
# ---------------------------------------------------------------------------
# METHOD (one documented test, applied uniformly to LOCATION and SPREAD metrics)
# ---------------------------------------------------------------------------
# For each window we take the per-well distribution summaries in
# 04_well_distribution_summaries.csv (one row per surviving well; each metric is
# already a within-cell summary computed across that well's cells) and fit the
# SAME plate-aware dose trend used by the frozen pipeline's fit_endpoint():
#
#     lm( metric ~ log10(dose_uM) + factor(plate_id) )
#
# restricted to wells with finite metric, finite dose, dose_uM > 0, and requiring
# >= 2 dose levels and >= 2 plates (else "none"/not-estimable). The t-statistic of
# the log10(dose) coefficient drives a 3-level call via thresholds read from
# _config.R:
#     |t| >= DENOM_GATE_T (3.2)      -> "strong"
#     2 <= |t| <  DENOM_GATE_T       -> "nominal"     (mirrors response_flag, |t|>=2)
#     |t| <  2  or not estimable     -> "none"
# This is the identical rule the pipeline uses for feature_word()/response_flag(),
# so the LOCATION (median) calls reproduce all_compound_conclusions exactly:
# {strong,nominal} -> detected, {none} -> not detected, and the strong/nominal
# split matches A/M_response_summary. It is cross-checked (script errors on drift).
#
# LOCATION metric:  A_level_median ; M_level_median.
# SPREAD metrics  -- A primary: A_level_q90_minus_q10 ; A secondary: A_level_MAD,
#   A_level_IQR.  M primary: M_level_q90_minus_q10, M_level_logit_q90_minus_q10
#   (logit spread is the bounded-morphology-appropriate scale); M secondary:
#   M_level_MAD, M_level_IQR.
# Per-side SPREAD ("heterogeneity") response (sign-consistent, |t|-based; the
# count of |t|>=2 spread endpoints mirrors the pipeline's "N nominal spread
# endpoint(s)" tally):
#     "none"    if no side spread metric reaches |t|>=2;
#     "strong"  if any PRIMARY spread metric reaches |t|>=3.2, OR >=2 side spread
#               metrics reach |t|>=3.2 (multiple endpoints strongly trend);
#     "nominal" otherwise (>=1 spread endpoint with |t|>=2 but not the strong bar).
# Each per-metric spread t is cross-checked against
# heterogeneity_transition_conclusions.csv (script errors on drift).
#
# heterogeneity_without_mean_shift_{A,M} = TRUE iff that channel's LOCATION
# response is "none" (no per-well median dose trend; equivalently
# A/M_response_detected == FALSE) AND its SPREAD response is present
# ("nominal" or "strong") -- i.e. the distribution shape moves while the median
# stays flat.
#
# INPUTS  (READ-ONLY; canonical outputs are never modified):
#   results/blinded_named_window_single_cell/04_well_distribution_summaries.csv
#   results/blinded_named_window_single_cell/heterogeneity_transition_conclusions.csv
#   results/blinded_named_window_single_cell/all_compound_conclusions.csv
# OUTPUT:
#   results/blinded_named_window_single_cell/sensitivity/heterogeneity_transition_flags.csv
#   (one BLINDED row per named window NW001..NW010)

suppressPackageStartupMessages(library(data.table))

# ---- locate root + load central blinded config (PUB, thresholds, WINDOWS, deny_scan_named) ----
args0    <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)[1]
SDIR <- if (!is.na(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)) else getwd()
ROOT <- normalizePath(file.path(SDIR, "..", "..", ".."), mustWork = TRUE)
Sys.setenv(ATPMM_ROOT = ROOT)
source(file.path(SDIR, "..", "_config.R"))
SENS <- file.path(PUB, "sensitivity"); dir.create(SENS, showWarnings = FALSE, recursive = TRUE)
STOP <- function(...) stop(sprintf(...), call. = FALSE)

# ---- |t| thresholds (from _config.R; nominal cut mirrors pipeline response_flag, |t|>=2) ----
T_STRONG  <- DENOM_GATE_T   # 3.2
T_NOMINAL <- 2.0

# ---- inputs ----
need <- function(p) { if (!file.exists(p)) STOP("missing required input: %s", p); p }
well   <- fread(need(file.path(PUB, "04_well_distribution_summaries.csv")))
hetero <- fread(need(file.path(PUB, "heterogeneity_transition_conclusions.csv")))
conc   <- fread(need(file.path(PUB, "all_compound_conclusions.csv")))

LOC_A <- "A_level_median"; LOC_M <- "M_level_median"
A_SPREAD_PRIMARY <- "A_level_q90_minus_q10"
A_SPREAD_SECOND  <- c("A_level_MAD", "A_level_IQR")
M_SPREAD_PRIMARY <- c("M_level_q90_minus_q10", "M_level_logit_q90_minus_q10")
M_SPREAD_SECOND  <- c("M_level_MAD", "M_level_IQR")
ALL_METRICS <- c(LOC_A, LOC_M, A_SPREAD_PRIMARY, A_SPREAD_SECOND, M_SPREAD_PRIMARY, M_SPREAD_SECOND)
miss_cols <- setdiff(ALL_METRICS, names(well))
if (length(miss_cols)) STOP("04 well summaries missing metric columns: %s", paste(miss_cols, collapse = ", "))

# ---- plate-aware dose-trend fit (VERBATIM core of pipeline fit_endpoint) ----
trend_fit <- function(w, ycol) {
  d  <- w[is.finite(get(ycol)) & is.finite(dose_uM) & dose_uM > 0]
  nd <- uniqueN(d$dose_uM); np <- uniqueN(d$plate_id)
  out <- list(b = NA_real_, t = NA_real_, n_wells = nrow(d), n_dose = nd, n_plate = np)
  if (nd < 2L || np < 2L) return(out)
  d[, `:=`(y = get(ycol), logdose = log10(dose_uM), plate_fac = factor(plate_id))]
  if (nrow(d) - (2L + (np - 1L)) < 1L) return(out)            # df guard (matches fit_endpoint)
  fit <- tryCatch(lm(y ~ logdose + plate_fac, data = d), error = function(e) NULL)
  if (is.null(fit)) return(out)
  co <- tryCatch(summary(fit)$coef, error = function(e) NULL)
  if (is.null(co) || !"logdose" %in% rownames(co)) return(out)
  out$b <- co["logdose", "Estimate"]; out$t <- co["logdose", "t value"]; out
}

strength3 <- function(t) {                                    # |t|-based 3-level call
  if (!is.finite(t)) return("none")
  a <- abs(t); if (a >= T_STRONG) "strong" else if (a >= T_NOMINAL) "nominal" else "none"
}
safe_argmax <- function(v) { v[!is.finite(v)] <- -Inf; if (all(v == -Inf)) NA_integer_ else which.max(v) }

# per-side spread ("heterogeneity") response from a window's per-metric (b,t) table
het_call <- function(tr, primary, secondary) {
  mets <- c(primary, secondary)
  sub  <- tr[match(mets, metric)]
  abst <- abs(sub$t)
  n_nom <- sum(abst >= T_NOMINAL, na.rm = TRUE)
  n_str <- sum(abst >= T_STRONG,  na.rm = TRUE)
  prim_abst   <- abst[seq_along(primary)]                     # primary metrics are first
  prim_strong <- any(prim_abst >= T_STRONG, na.rm = TRUE)
  call <- if (n_nom == 0L) "none" else if (isTRUE(prim_strong) || n_str >= 2L) "strong" else "nominal"
  ip <- safe_argmax(prim_abst)                                # headline primary metric (max |t|)
  is_ <- safe_argmax(abst)                                    # strongest side metric (drives direction)
  ph_metric <- if (is.na(ip)) primary[1] else primary[ip]
  ph_t      <- if (is.na(ip)) NA_real_   else sub$t[ip]
  sm_metric <- if (is.na(is_)) NA_character_ else mets[is_]
  sm_t      <- if (is.na(is_)) NA_real_      else sub$t[is_]
  sm_b      <- if (is.na(is_)) NA_real_      else sub$b[is_]
  direction <- if (call == "none" || !is.finite(sm_b)) "none" else if (sm_b >= 0) "increase" else "decrease"
  list(call = call, n_nominal = n_nom, n_strong = n_str,
       primary_metric = ph_metric, primary_t = ph_t,
       strongest_metric = sm_metric, strongest_t = sm_t, direction = direction)
}

# parse the canonical strength word from all_compound_conclusions response_summary
parse_strength <- function(summ, detected) {
  if (!isTRUE(detected)) return("none")
  if (grepl("\\(strong\\)",  summ)) "strong"
  else if (grepl("\\(nominal\\)", summ)) "nominal" else "none"
}

# ---- blinded interpretation sentence (allowed vocabulary only) ----
loc_phrase <- function(x) switch(x, strong = "a strong", nominal = "a nominal", none = "no")
het_phrase <- function(x) switch(x, strong = "a strong", nominal = "a nominal", none = "no")
build_interp <- function(bw, am, ah, mm, mh, flagA, flagM, qc) {
  s <- sprintf(paste0(
    "%s: ATeam reporter signal shows %s dose trend in its per-well median (location) and %s ",
    "dose-modulated cell-to-cell heterogeneity (q90-q10 spread); morphology shows %s dose trend ",
    "in its per-well median (location) and %s dose-modulated cell-to-cell heterogeneity."),
    bw, loc_phrase(am), het_phrase(ah), loc_phrase(mm), het_phrase(mh))
  if (flagA && flagM) {
    s <- paste0(s, " A dose-modulated heterogeneity transition without a concurrent per-well median ",
                "shift is flagged for both ATeam reporter signal and morphology.")
  } else if (flagA) {
    s <- paste0(s, " A dose-modulated heterogeneity transition without a concurrent per-well median ",
                "shift is flagged for ATeam reporter signal (decoupled A-M response at the location level).")
  } else if (flagM) {
    s <- paste0(s, " A dose-modulated heterogeneity transition without a concurrent per-well median ",
                "shift is flagged for morphology (decoupled A-M response at the location level).")
  } else if (ah != "none" || mh != "none") {
    s <- paste0(s, " Where cell-to-cell heterogeneity changes with dose it accompanies a concurrent ",
                "per-well median shift; no heterogeneity-without-location-shift transition is flagged.")
  } else {
    s <- paste0(s, " No dose-modulated cell-to-cell heterogeneity transition is detected for ",
                "ATeam reporter signal or morphology.")
  }
  if (qc) s <- paste0(s, " QC-limited window (minimum well retention below RETENTION_MIN).")
  s
}

# ===========================================================================
# Per-window assembly
# ===========================================================================
rows <- vector("list", nrow(WINDOWS))
chk_loc <- list(); chk_spr <- list()                          # reproduction cross-checks

for (i in seq_len(nrow(WINDOWS))) {
  aid <- WINDOWS$analysis_id[i]
  bw  <- WINDOWS$window_label_blinded[i]
  d   <- well[analysis_id == aid]
  if (!nrow(d)) STOP("no wells found in 04 summaries for %s", aid)

  cc <- conc[analysis_id == aid]
  if (nrow(cc) != 1L) STOP("expected exactly one all_compound_conclusions row for %s (got %d)", aid, nrow(cc))

  # per-metric plate-aware trends (single fit per metric)
  tr <- rbindlist(lapply(ALL_METRICS, function(m) {
    f <- trend_fit(d, m); data.table(metric = m, b = f$b, t = f$t)
  }))

  # ---- LOCATION (median) responses ----
  t_locA <- tr[metric == LOC_A, t]; t_locM <- tr[metric == LOC_M, t]
  A_median_response <- strength3(t_locA)
  M_median_response <- strength3(t_locM)

  # ---- SPREAD (heterogeneity) responses ----
  hA <- het_call(tr, A_SPREAD_PRIMARY, A_SPREAD_SECOND)
  hM <- het_call(tr, M_SPREAD_PRIMARY, M_SPREAD_SECOND)

  # ---- heterogeneity-without-mean-shift flags ----
  flagA <- (A_median_response == "none") && (hA$call %in% c("nominal", "strong"))
  flagM <- (M_median_response == "none") && (hM$call %in% c("nominal", "strong"))

  # ---- window descriptors / QC ----
  dpos    <- d[is.finite(dose_uM) & dose_uM > 0]
  min_ret <- suppressWarnings(min(d$retention, na.rm = TRUE)); if (!is.finite(min_ret)) min_ret <- NA_real_
  qc_lim  <- is.finite(min_ret) && (min_ret < RETENTION_MIN)

  rows[[i]] <- data.table(
    analysis_id = aid,
    blind_window_id = bw,
    blind_compound_id = WINDOWS$blind_compound_id[i],
    regime_tag = WINDOWS$regime_tag[i],
    role = WINDOWS$role[i],
    n_dose_levels = uniqueN(dpos$dose_uM),
    n_wells = nrow(d),
    n_plates = uniqueN(d$plate_id),
    dose_min_uM = if (nrow(dpos)) min(dpos$dose_uM) else NA_real_,
    dose_max_uM = if (nrow(dpos)) max(dpos$dose_uM) else NA_real_,
    # --- ATeam reporter signal (A) ---
    A_median_response = A_median_response,
    A_median_slope_t = round(t_locA, 3),
    A_heterogeneity_response = hA$call,
    A_spread_primary_metric = hA$primary_metric,
    A_spread_primary_slope_t = round(hA$primary_t, 3),
    A_spread_strongest_metric = hA$strongest_metric,
    A_spread_strongest_slope_t = round(hA$strongest_t, 3),
    A_spread_direction = hA$direction,
    A_n_spread_endpoints_nominal = hA$n_nominal,
    A_n_spread_endpoints_strong = hA$n_strong,
    # --- morphology (M) ---
    M_median_response = M_median_response,
    M_median_slope_t = round(t_locM, 3),
    M_heterogeneity_response = hM$call,
    M_spread_primary_metric = hM$primary_metric,
    M_spread_primary_slope_t = round(hM$primary_t, 3),
    M_spread_strongest_metric = hM$strongest_metric,
    M_spread_strongest_slope_t = round(hM$strongest_t, 3),
    M_spread_direction = hM$direction,
    M_n_spread_endpoints_nominal = hM$n_nominal,
    M_n_spread_endpoints_strong = hM$n_strong,
    # --- flags + QC ---
    heterogeneity_without_mean_shift_A = flagA,
    heterogeneity_without_mean_shift_M = flagM,
    min_retention = round(min_ret, 4),
    qc_limited = qc_lim,
    heterogeneity_transition_interpretation =
      build_interp(bw, A_median_response, hA$call, M_median_response, hM$call, flagA, flagM, qc_lim)
  )

  # ---- reproduction cross-checks (LOCATION vs all_compound_conclusions) ----
  A_det <- isTRUE(cc$A_response_detected); M_det <- isTRUE(cc$M_response_detected)
  chk_loc[[length(chk_loc) + 1L]] <- data.table(
    analysis_id = aid,
    A_median_response = A_median_response, A_detected_recomp = A_median_response != "none",
    A_detected_file = A_det, A_strength_file = parse_strength(cc$A_response_summary, A_det),
    M_median_response = M_median_response, M_detected_recomp = M_median_response != "none",
    M_detected_file = M_det, M_strength_file = parse_strength(cc$M_response_summary, M_det))

  # ---- reproduction cross-checks (SPREAD t vs heterogeneity_transition_conclusions) ----
  hf <- hetero[analysis_id == aid, .(metric, slope_t)]
  mspread <- c(A_SPREAD_PRIMARY, A_SPREAD_SECOND, M_SPREAD_PRIMARY, M_SPREAD_SECOND)
  cm <- merge(tr[metric %in% mspread, .(metric, t_recomp = t)], hf, by = "metric", all.x = TRUE)
  cm[, analysis_id := aid]
  chk_spr[[length(chk_spr) + 1L]] <- cm
}

out <- rbindlist(rows)

# ===========================================================================
# Reproduction assertions (the strict result must be reproduced where relevant)
# ===========================================================================
loc <- rbindlist(chk_loc)
loc_bad <- loc[(A_detected_recomp != A_detected_file) | (M_detected_recomp != M_detected_file) |
               (A_median_response != A_strength_file) | (M_median_response != M_strength_file)]
if (nrow(loc_bad)) { print(loc_bad); STOP("LOCATION calls do not reproduce all_compound_conclusions for %d window(s)", nrow(loc_bad)) }

spr <- rbindlist(chk_spr)
spr[, dif := abs(t_recomp - slope_t)]
spr_bad <- spr[is.finite(slope_t) & (!is.finite(t_recomp) | dif > 1e-3)]
if (nrow(spr_bad)) { print(spr_bad); STOP("SPREAD trend t does not reproduce heterogeneity_transition_conclusions for %d row(s)", nrow(spr_bad)) }

# ===========================================================================
# Firewall + write (BLINDED)
# ===========================================================================
if (nrow(out) != nrow(WINDOWS)) STOP("expected %d windows, produced %d", nrow(WINDOWS), nrow(out))
deny_scan_named(out, "heterogeneity_transition_flags.csv")
outfile <- file.path(SENS, "heterogeneity_transition_flags.csv")
fwrite(out, outfile)

# ===========================================================================
# Console report
# ===========================================================================
cat(sprintf("s05: %d named windows -> %s\n", nrow(out), outfile))
cat(sprintf("s05: deny_scan_named PASSED; LOCATION calls reproduce all_compound_conclusions (%d/%d); ",
            nrow(loc) - nrow(loc_bad), nrow(loc)))
cat(sprintf("SPREAD t reproduces heterogeneity_transition_conclusions (max |Delta t| = %.2g)\n",
            suppressWarnings(max(spr$dif, na.rm = TRUE))))
cat("\ns05: per-window heterogeneity-transition flag table:\n")
print(out[, .(blind_window_id, A_median_response, A_heterogeneity_response,
              M_median_response, M_heterogeneity_response,
              het_no_mean_shift_A = heterogeneity_without_mean_shift_A,
              het_no_mean_shift_M = heterogeneity_without_mean_shift_M)])
cat(sprintf("\ns05: heterogeneity-without-mean-shift flagged -> A: %s | M: %s\n",
            paste(out[heterogeneity_without_mean_shift_A == TRUE, blind_window_id], collapse = ", "),
            paste(out[heterogeneity_without_mean_shift_M == TRUE, blind_window_id], collapse = ", ")))

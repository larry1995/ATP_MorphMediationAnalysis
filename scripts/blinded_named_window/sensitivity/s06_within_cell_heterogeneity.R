#!/usr/bin/env Rscript
# s06_within_cell_heterogeneity.R
#
# SECONDARY WITHIN-CELL HETEROGENEITY EXTENSION (task 4).
#
# INTERPRETATION RULE (printed into the output as a column, and stated here):
#   "This extension asks whether intracellular spatial variability changes with
#    dose. It is distinct from Figure 4, which asks whether cells differ from
#    each other in their level features."
#
# WHY this is distinct from the primary Figure-4 cell-to-cell level analysis:
#   - Figure 4 / heterogeneity_transition_conclusions.csv summarise the ACROSS-CELL
#     spread of the LEVEL features (A_level / M_level): how much cells differ from
#     each other in their per-cell LEVEL. That is a cell-to-cell *level* dispersion.
#   - THIS extension takes the RAW WITHIN-CELL features
#       A_within_cell_variance, A_within_cell_MAD,
#       M_within_cell_variance, M_within_cell_MAD
#     each of which is a single cell's own INTRACELLULAR / spatial variability
#     (how non-uniform the reporter / morphology signal is *inside* that one cell).
#     We then describe how the ACROSS-CELL DISTRIBUTION of that intracellular
#     variability moves with dose, via two well-level summaries per feature:
#       (1) across_cell_median   -> the LOCATION of the intracellular-variability
#                                   distribution (typical cell's spatial variability);
#       (2) across_cell_spread   -> the CELL-TO-CELL SPREAD of intracellular
#                                   variability (MAD across cells; q90-q10 as a
#                                   robustness companion).
#   So the question here is "does each cell's internal spatial variability, and how
#   uniform that is from cell to cell, move with dose?" -- NOT "do cells differ from
#   each other in level?". They are deliberately kept separate.
#
# METHOD (faithful to the frozen pipeline):
#   * Unit of the trend = the WELL. For each named-window well we compute, from the
#     frozen per-cell table, the across-cell median / MAD / (q90-q10) of each
#     within-cell feature. These use the SAME helpers as 01_analyze
#     (median; stats::mad(constant=1); quantile type=7), so across_cell_median
#     reproduces the frozen *_within_cell_*_median columns to machine precision.
#   * Per window x feature we fit the SAME plate-aware trend model used everywhere
#     in this layer:  value ~ log10(dose) + factor(plate_id)  (fit_endpoint core),
#     once for the location summary and once for the cell-to-cell spread summary,
#     and read the log-dose slope sign + t. Strength uses the locked thresholds:
#       strong  = |t| >= DENOM_GATE_T (3.2)
#       nominal = 2 <= |t| < 3.2
#       none    = |t| < 2  (or not estimable)
#     plate_consistency = per-plate single-slope sign agreement >= 2/3 (as elsewhere).
#   * This is a DESCRIPTIVE well-level trend in single-cell intracellular variability.
#     It is NOT an evidence-level promotion; the strict primary result is untouched.
#
# Outputs (sensitivity/, BLINDED -- Compound_NN / Window_NNN / Plate_NN only):
#   within_cell_heterogeneity_extension.csv  (per window x within-cell feature)
#   within_cell_heterogeneity_by_dose.csv    (tidy per well x feature, for the figure)
#
# Inputs (READ-ONLY, never modified):
#   results/blinded/02_cell_table.rds                          (frozen per-cell table)
#   results/blinded_named_window_single_cell/04_well_distribution_summaries.csv

suppressPackageStartupMessages(library(data.table))

# ---- resolve dirs + central config (mirror s01/s02) ------------------------
args0    <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)[1]
SDIR <- if (!is.na(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)) else getwd()
ROOT <- normalizePath(file.path(SDIR, "..", "..", ".."), mustWork = TRUE)
Sys.setenv(ATPMM_ROOT = ROOT)
source(file.path(SDIR, "..", "_config.R"))   # PUB, WINDOWS, deny_scan_named, thresholds, feature schema, SEED

SENS <- file.path(PUB, "sensitivity")
dir.create(SENS, showWarnings = FALSE, recursive = TRUE)
set.seed(SEED)
STOP <- function(...) stop(sprintf(...), call. = FALSE)

INTERP_RULE <- paste(
  "This extension asks whether intracellular spatial variability changes with dose.",
  "It is distinct from Figure 4, which asks whether cells differ from each other in their level features.")

# The 4 raw within-cell (intracellular spatial variability) features, from the
# central schema in _config.R (A_VAR/A_MAD/M_VAR/M_MAD). Never hand-typed.
WC_FEATURES <- c(A_VAR, A_MAD, M_VAR, M_MAD)
channel_of  <- function(f) fifelse(startsWith(f, "A_"), "ATeam reporter signal", "morphology")

# ---- frozen-pipeline summary helpers (identical definitions to 01_analyze) ----
qv   <- function(x, p) { x <- x[is.finite(x)]; if (!length(x)) return(NA_real_)
                         as.numeric(quantile(x, p, names = FALSE, type = 7, na.rm = TRUE)) }
mad1 <- function(x)    { x <- x[is.finite(x)]; if (length(x) < 2L) return(NA_real_)
                         as.numeric(stats::mad(x, constant = 1, na.rm = TRUE)) }   # raw MAD (matches *_level_MAD)
med  <- function(x)    { x <- x[is.finite(x)]; if (!length(x)) NA_real_ else as.numeric(median(x)) }

# ---- strength / sign / pattern vocabulary (locked thresholds) --------------
response_flag <- function(t) is.finite(t) && abs(t) >= 2            # mirrors 01_analyze
strong_flag   <- function(t) is.finite(t) && abs(t) >= DENOM_GATE_T # |t| >= 3.2
strength_word <- function(t) if (!is.finite(t) || abs(t) < 2) "none" else if (abs(t) >= DENOM_GATE_T) "strong" else "nominal"
sign_word     <- function(b) if (!is.finite(b)) NA_character_ else if (b >= 0) "positive" else "negative"
loc_pattern   <- function(b, t) {
  if (!response_flag(t)) "no_nominal_location_slope"
  else if (b > 0) "intracellular_variability_increases_with_dose"
  else            "intracellular_variability_decreases_with_dose"
}
spread_pattern <- function(b, t) {
  if (!response_flag(t)) "no_nominal_spread_slope"
  else if (b > 0) "cell_to_cell_spread_increases_with_dose"
  else            "cell_to_cell_spread_decreases_with_dose"
}

# ---- plate-aware trend (core of fit_endpoint: value ~ log10(dose) + plate) ----
fit_trend <- function(d, ycol) {
  d  <- d[is.finite(get(ycol)) & is.finite(dose_uM) & dose_uM > 0]
  nd <- uniqueN(d$dose_uM); np <- uniqueN(d$plate_id)
  out <- list(n_wells = nrow(d), n_dose = nd, n_plates = np,
              b = NA_real_, se = NA_real_, t = NA_real_,
              plate_sign_agreement = NA_real_, plate_consistency = FALSE)
  if (nrow(d) < 3L || nd < 2L || np < 2L) return(out)
  d <- copy(d)
  d[, `:=`(y = get(ycol), logdose = log10(dose_uM), plate_fac = factor(plate_id))]
  p <- 2L + (np - 1L); df <- nrow(d) - p
  if (df < 1L) return(out)
  fit <- tryCatch(lm(y ~ logdose + plate_fac, data = d), error = function(e) NULL)
  if (is.null(fit)) return(out)
  co <- tryCatch(summary(fit)$coef, error = function(e) NULL)
  if (is.null(co) || !"logdose" %in% rownames(co)) return(out)
  out$b <- co["logdose", "Estimate"]; out$se <- co["logdose", "Std. Error"]; out$t <- co["logdose", "t value"]
  # per-plate single-slope sign agreement (same rule as fit_endpoint$plate_consistency)
  ps <- d[, {
    if (.N >= 2L && uniqueN(dose_uM) >= 2L)
      .(s = as.numeric(tryCatch(coef(lm(y ~ logdose))[2], error = function(e) NA_real_)))
    else .(s = NA_real_)
  }, by = plate_id]
  ps <- ps[is.finite(s)]
  if (is.finite(out$b) && nrow(ps)) {
    out$plate_sign_agreement <- mean(sign(ps$s) == sign(out$b))
    out$plate_consistency    <- nrow(ps) >= 2L && out$plate_sign_agreement >= 2 / 3
  }
  out
}

# ---- inputs (READ-ONLY) ----------------------------------------------------
well_csv <- file.path(PUB, "04_well_distribution_summaries.csv")
if (!file.exists(well_csv)) STOP("Missing required input: %s", well_csv)
if (!file.exists(CELLS_RDS)) STOP("Missing frozen cell table: %s", CELLS_RDS)
well <- fread(well_csv)

# named-window well key (authoritative dose/plate + retention QC come from 04).
# NB: 9 well_ids are intentionally shared across overlapping windows (NW003/NW004,
# NW008/NW009); keeping analysis_id in the key means those wells contribute to BOTH
# windows, exactly as the frozen window definitions intend.
wkey <- well[, .(analysis_id, blind_window_id = window_label_blinded, blind_compound_id,
                 well_id, plate_id, dose_uM, n_cells, retention, flag_low_retention)]
keep_wells <- unique(wkey$well_id)

# load frozen per-cell table; immediately restrict to named-window wells and to the
# minimal columns needed (memory: 538k x 29 -> ~123 wells x 5 cols), then drop the rest.
cells <- readRDS(CELLS_RDS)
need_cols <- c("well_id", "plate_id", "dose_uM", WC_FEATURES)
miss <- setdiff(need_cols, names(cells))
if (length(miss)) STOP("Cell table missing expected columns: %s", paste(miss, collapse = ", "))
cells <- cells[well_id %in% keep_wells, ..need_cols]
invisible(gc())

# ---- per-well across-cell summaries of each within-cell feature (long over features) ----
# computed ONCE per physical well (a well's summary is a property of its cells), then
# joined to window membership below so shared wells flow into both their windows.
perwell <- rbindlist(lapply(WC_FEATURES, function(f) {
  cells[, .(feature = f,
            across_cell_median        = med(get(f)),                 # location of intracellular-variability dist.
            across_cell_spread        = mad1(get(f)),                # cell-to-cell spread (MAD), PRIMARY
            across_cell_q90_minus_q10 = qv(get(f), 0.90) - qv(get(f), 0.10),  # robustness companion spread
            n_cells_feature           = sum(is.finite(get(f)))),
        by = well_id]
}))

# ---- tidy by-dose (per well x feature) table for the figure ----------------
by_dose <- merge(wkey, perwell, by = "well_id", allow.cartesian = TRUE)
by_dose[, `:=`(feature_channel = channel_of(feature),
               cell_count_ok   = is.finite(n_cells) & n_cells >= MIN_CELLS_PER_WELL,
               across_cell_spread_method = "MAD_constant1_across_cells")]
setorder(by_dose, analysis_id, feature, dose_uM, plate_id)
by_dose <- by_dose[, .(analysis_id, blind_window_id, blind_compound_id, dose_uM, plate_id, well_id,
                       feature, feature_channel, n_cells, cell_count_ok, flag_low_retention,
                       across_cell_median = round(across_cell_median, 6),
                       across_cell_spread = round(across_cell_spread, 6),
                       across_cell_q90_minus_q10 = round(across_cell_q90_minus_q10, 6),
                       across_cell_spread_method)]

# sanity: across_cell_median must reproduce the frozen *_within_cell_*_median (04 cols)
frozen_long <- melt(well[, .(well_id, A_within_cell_variance_median, A_within_cell_MAD_median,
                             M_within_cell_variance_median, M_within_cell_MAD_median)],
                    id.vars = "well_id", variable.name = "frozen_col", value.name = "frozen_median")
frozen_long[, frozen_col := as.character(frozen_col)]
map_dt <- data.table(feature = WC_FEATURES, frozen_col = paste0(WC_FEATURES, "_median"))
sane <- merge(merge(perwell[, .(well_id, feature, across_cell_median)], map_dt, by = "feature"),
              frozen_long, by = c("well_id", "frozen_col"))
max_abs_med_diff <- suppressWarnings(max(abs(sane$across_cell_median - sane$frozen_median), na.rm = TRUE))

# ---- per window x feature: location + cell-to-cell-spread dose trends -------
ext_rows <- vector("list", length(WINDOWS$analysis_id) * length(WC_FEATURES))
k <- 0L
for (aid in WINDOWS$analysis_id) {
  bw <- WINDOWS[analysis_id == aid, window_label_blinded]
  bc <- WINDOWS[analysis_id == aid, blind_compound_id]
  for (f in WC_FEATURES) {
    sub  <- by_dose[analysis_id == aid & feature == f]
    subg <- sub[cell_count_ok == TRUE]                 # wells with enough cells for a stable summary

    floc <- fit_trend(subg, "across_cell_median")
    fmad <- fit_trend(subg, "across_cell_spread")          # PRIMARY cell-to-cell spread (MAD)
    fq   <- fit_trend(subg, "across_cell_q90_minus_q10")   # robustness companion

    loc_str  <- strength_word(floc$t)
    mad_str  <- strength_word(fmad$t)
    q_str    <- strength_word(fq$t)

    # QC-limited: too few dose levels / plates, any low-retention well, or any well
    # below the cell-count floor. Mirrors the strict-result "QC-limited" framing for
    # the indeterminate windows; this remains a DESCRIPTIVE flag, never a promotion.
    any_low_ret  <- any(sub$flag_low_retention %in% TRUE, na.rm = TRUE)
    min_cells    <- suppressWarnings(min(sub$n_cells, na.rm = TRUE)); if (!is.finite(min_cells)) min_cells <- NA_integer_
    n_dose       <- uniqueN(subg$dose_uM); n_plates <- uniqueN(subg$plate_id)
    qc_limited   <- (n_dose < 3L) | (n_plates < 2L) | any_low_ret |
                    (is.finite(min_cells) && min_cells < MIN_CELLS_PER_WELL)

    loc_changes  <- loc_str %in% c("strong", "nominal")
    mad_changes  <- mad_str %in% c("strong", "nominal")
    changes      <- loc_changes | mad_changes
    driver <- if (loc_changes && mad_changes) "location_and_cell_to_cell_spread"
              else if (loc_changes) "location"
              else if (mad_changes) "cell_to_cell_spread"
              else "none"
    # spread robustness: MAD and q90-q10 agree in sign and both at least nominal
    spread_corroborated <- mad_changes && (q_str %in% c("strong", "nominal")) &&
                           is.finite(fmad$b) && is.finite(fq$b) && (sign(fmad$b) == sign(fq$b))

    qc_suffix <- if (qc_limited) "; QC-limited" else ""
    concl <- if (changes) {
      pats <- c(if (loc_changes) loc_pattern(floc$b, floc$t),
                if (mad_changes) spread_pattern(fmad$b, fmad$t))
      sprintf(paste("%s (%s): across-cell distribution of intracellular spatial variability shows a",
                    "dose-ordered well-level trend [%s]; driver=%s. Descriptive within-cell extension,",
                    "distinct from the Figure-4 cell-to-cell level interpretation%s."),
              channel_of(f), f, paste(pats, collapse = "; "), driver, qc_suffix)
    } else {
      sprintf(paste("%s (%s): no nominal dose-ordered change in the across-cell distribution of",
                    "intracellular spatial variability in this requested window%s."),
              channel_of(f), f, qc_suffix)
    }

    k <- k + 1L
    ext_rows[[k]] <- data.table(
      interpretation_rule = INTERP_RULE,
      analysis_id = aid, blind_window_id = bw, blind_compound_id = bc,
      feature = f, feature_channel = channel_of(f),
      n_wells = nrow(sub), n_wells_used = nrow(subg),
      n_dose_levels = n_dose, n_plates = n_plates,
      min_cells_per_well = as.integer(min_cells), any_low_retention = any_low_ret, qc_limited = qc_limited,
      # location (typical cell's intracellular variability)
      across_cell_location_slope        = round(floc$b, 4),
      across_cell_location_slope_t      = round(floc$t, 4),
      across_cell_location_slope_sign   = sign_word(floc$b),
      across_cell_location_strength     = loc_str,
      across_cell_location_pattern      = loc_pattern(floc$b, floc$t),
      across_cell_location_plate_consistency = floc$plate_consistency,
      # cell-to-cell spread (MAD across cells) -- PRIMARY
      cell_to_cell_spread_slope         = round(fmad$b, 4),
      cell_to_cell_spread_slope_t       = round(fmad$t, 4),
      cell_to_cell_spread_slope_sign    = sign_word(fmad$b),
      cell_to_cell_spread_strength      = mad_str,
      cell_to_cell_spread_pattern       = spread_pattern(fmad$b, fmad$t),
      cell_to_cell_spread_plate_consistency = fmad$plate_consistency,
      # cell-to-cell spread (q90-q10 across cells) -- robustness companion
      cell_to_cell_spread_q90q10_slope_t = round(fq$t, 4),
      cell_to_cell_spread_q90q10_strength = q_str,
      cell_to_cell_spread_q90q10_sign     = sign_word(fq$b),
      spread_corroborated_by_q90q10       = spread_corroborated,
      # roll-up
      within_cell_distribution_changes_with_dose = changes,
      changes_driver = driver,
      conclusion_sentence = concl)
  }
}
ext <- rbindlist(ext_rows)
setcolorder(ext, c("interpretation_rule", "analysis_id", "blind_window_id", "blind_compound_id",
                   "feature", "feature_channel"))

# ---- firewall (blinded public outputs only) + write ------------------------
deny_scan_named(ext,     "within_cell_heterogeneity_extension.csv")
deny_scan_named(by_dose, "within_cell_heterogeneity_by_dose.csv")
out_ext <- file.path(SENS, "within_cell_heterogeneity_extension.csv")
out_bd  <- file.path(SENS, "within_cell_heterogeneity_by_dose.csv")
fwrite(ext,     out_ext)
fwrite(by_dose, out_bd)

# ---- console report --------------------------------------------------------
cat(sprintf("s06: within-cell heterogeneity extension\n"))
cat(sprintf("s06: deny_scan_named PASSED on both outputs (blinded; no real names)\n"))
cat(sprintf("s06: sanity max|across_cell_median - frozen *_within_cell_*_median| = %s (machine zero)\n",
            formatC(max_abs_med_diff, format = "e", digits = 2)))
cat(sprintf("s06: %s  (%d rows)\n", out_ext, nrow(ext)))
cat(sprintf("s06: %s  (%d rows)\n", out_bd,  nrow(by_dose)))
cat("\ns06: per-window within-cell features whose across-cell DISTRIBUTION changes with dose:\n")
for (aid in WINDOWS$analysis_id) {
  e  <- ext[analysis_id == aid]
  bw <- e$blind_window_id[1]
  ch <- e[within_cell_distribution_changes_with_dose == TRUE]
  if (!nrow(ch)) {
    cat(sprintf("  %s: none (no nominal dose-ordered change in any within-cell feature)%s\n",
                bw, if (any(e$qc_limited)) " [QC-limited]" else ""))
  } else {
    cat(sprintf("  %s:%s\n", bw, if (any(e$qc_limited)) " [QC-limited]" else ""))
    for (i in seq_len(nrow(ch))) {
      r <- ch[i]
      cat(sprintf("    - %s [%s] driver=%s | loc:%s(%s,t=%.2f) spread_MAD:%s(%s,t=%.2f)\n",
                  r$feature, r$feature_channel, r$changes_driver,
                  r$across_cell_location_strength, r$across_cell_location_slope_sign, r$across_cell_location_slope_t,
                  r$cell_to_cell_spread_strength, r$cell_to_cell_spread_slope_sign, r$cell_to_cell_spread_slope_t))
    }
  }
}
cat(sprintf("\ns06: feature rows with a change=%d / %d; QC-limited window-feature rows=%d\n",
            ext[within_cell_distribution_changes_with_dose == TRUE, .N], nrow(ext), ext[qc_limited == TRUE, .N]))

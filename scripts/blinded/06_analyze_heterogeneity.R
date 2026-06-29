#!/usr/bin/env Rscript
# 06_analyze_heterogeneity.R — BLINDED ANALYSIS (plan PHASE 7): test the heterogeneity-at-transition
# hypothesis. For each of the 3 nominated transition windows (from Phase 6 / script 05) and each whole-cell
# LEVEL feature, estimate cell-to-cell spread separately within every well, compare the transition dose with
# its lower/upper flanks, determine whether spread changes survive mean-variance dependence, and label the
# distribution-shape pattern — reported PER PLATE (never pooled). FIREWALL: sources ONLY _common_public.R;
# reads ONLY public results/blinded/* (incl. 02_cell_table.rds, a public blinded artifact).
#
# DESIGN (plan-reviewed):
#  - D1 feature scope = the three whole-cell LEVEL features {A_level, M_level, cell_area}. The
#    within_cell_variance/MAD features are themselves within-cell spreads; their ACROSS-cell spread is a
#    second-order quantity that does not answer "cell-to-cell spread of a cell-level value" (adjudicated faithful).
#  - All spread/shape metrics are computed DIRECTLY from the window cells (full control of the transformed scale);
#    the 04 landscape is used only to map windows -> wells and to CROSS-CHECK cell-derived raw sd/mad/median +
#    the bounded logit_sd (the log-scale sd_stable for the positive features has no landscape column to check).
#  - sd_stable = SD on an appropriate transformed scale: logit (with the prespecified 1e-4 clamp) for the bounded
#    feature; log for the positive CV_FEATURES. Raw CV is reported only as a secondary measure.
#  - MEAN-VARIANCE control (plan step 4): per (nomination,feature) regress per-well sd on per-well mean across the
#    9 window wells; "mv_robust" = the mid (transition) spread elevation persists as a positive residual on
#    >= CONCORD_MIN_PLATES non-low-quality plates. sd_stable persistence is reported as corroboration, not the test.
#  - Bimodality coefficient uses Sarle's FULL-kurtosis convention BC=(g1^2+1)/(g2_excess+3); uniform ref = 5/9.
#  - The sd_stable deadband is near-zero by construction; PLATE CONCORDANCE (>= CONCORD_MIN_PLATES) is the operative
#    discriminator. Low-retention / sub-MIN_CELLS wells are reported but omitted from the cross-plate verdict.
#  - All labels are DESCRIPTIVE nominations, not calibrated tests (3 nominations x 3 plates x 3 doses).
#
# Inputs : 05_transition_nominations.csv, 04_categorical_dose_landscape.csv, 03_well_survival_flags.csv,
#          02_cell_table.rds.
# Outputs: 06_heterogeneity_window_metrics.csv (per nomination x feature x plate x position),
#          06_heterogeneity_window_summary.csv (per nomination x feature: elevation/concordance/mv-robust/shape),
#          06_heterogeneity_ecdf_deciles.csv   (plot-ready ECDF deciles for the figures phase).

source("/opt/GitHub/ATP_MorphMediationAnalysis/scripts/blinded/_common_public.R")
SCRIPT <- "06_analyze_heterogeneity"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")

LEVEL_FEATURES <- c("A_level", "M_level", "cell_area")   # D1 scope (adjudicated faithful)
POS            <- c("lo", "mid", "hi")                    # window positions; mid = from_rank = transition shoulder
LOGIT_EPS      <- 1e-4                                    # matches 03_build_well_summaries.R:77 logit_sd clamp (e<-1e-4) BY CONSTRUCTION
BC_UNIFORM     <- 5/9                                     # Sarle full-kurtosis uniform reference (0.555)
SURVIVAL_FRAC  <- RETENTION_MIN                           # survival_loss: mid cells < 0.60 * mean(flank cells)
SKEW_DELTA     <- 0.5                                     # descriptive skew-change magnitude cutoff
SHAPE_LABELS   <- c("uniform_shift", "broadening", "skew_change", "subpopulation_mixture", "survival_loss")

# ---- hand-rolled population moments (remove package kurtosis-convention ambiguity) ----
g1_skew   <- function(x) { m <- mean(x); s2 <- mean((x - m)^2); if (s2 <= 0) return(NA_real_); mean((x - m)^3) / s2^1.5 }
g2_excess <- function(x) { m <- mean(x); s2 <- mean((x - m)^2); if (s2 <= 0) return(NA_real_); mean((x - m)^4) / s2^2 - 3 }
bc_full   <- function(x) { g1 <- g1_skew(x); g2 <- g2_excess(x); if (is.na(g1) || is.na(g2)) return(NA_real_); (g1^2 + 1) / (g2 + 3) }
sd_stable_of <- function(x, ft) {
  if (ft %in% ECC_BOUNDED)      sd(qlogis(pmin(pmax(x, LOGIT_EPS), 1 - LOGIT_EPS)))   # bounded -> clamped logit
  else if (ft %in% CV_FEATURES) sd(log(x))                                            # positive -> log scale
  else                          sd(x)
}

# ---- inputs ----
land  <- fread(file.path(OUT, "04_categorical_dose_landscape.csv"))
noms  <- fread(file.path(OUT, "05_transition_nominations.csv"))[nominated == TRUE]
flg   <- fread(PUB_FLAGS)
cells <- readRDS(PUB_CELLS); setDT(cells)
assert_or_stop(nrow(noms) == 3L, sprintf("expected 3 nominations, got %d", nrow(noms)))
assert_or_stop(nrow(cells) == EXPECT$n_cells, sprintf("cell table not %d rows (%d)", EXPECT$n_cells, nrow(cells)))

# ---- map each nominated window -> its 9 wells (3 plates x 3 positions) ----
win <- rbindlist(lapply(seq_len(nrow(noms)), function(i) {
  n <- noms[i]
  data.table(nom_id = i, nom_compound = n$blind_compound_id, nom_regime = n$solvent_regime, nom_feature = n$feature,
             position = POS, within_regime_dose_rank = c(n$win_lo, n$win_mid, n$win_hi),
             win_dose = c(n$win_dose_lo, n$win_dose_mid, n$win_dose_hi))
}))
wellmap <- unique(land[, .(blind_compound_id, solvent_regime, within_regime_dose_rank, well_id, plate_id)])
w <- merge(win, wellmap, by.x = c("nom_compound","nom_regime","within_regime_dose_rank"),
                         by.y = c("blind_compound_id","solvent_regime","within_regime_dose_rank"), all.x = TRUE)
w <- merge(w, flg[, .(well_id, retention, flag_low_retention)], by = "well_id", all.x = TRUE)
assert_or_stop(nrow(w) == 27L, sprintf("window->well resolution not 27 rows (%d)", nrow(w)))
assert_or_stop(w[, uniqueN(well_id), by = nom_id][, all(V1 == 9L)], "a nomination did not resolve to 9 distinct wells")
assert_or_stop(!anyNA(w$well_id), "a window position did not map to a well")

# ---- per (window well, level feature) spread + shape metrics, computed from the cells ----
cw <- cells[well_id %in% w$well_id]
permetric <- rbindlist(lapply(LEVEL_FEATURES, function(ft) {
  cw[, {
    xall <- get(ft); x <- xall[is.finite(xall)]
    .(feature = ft, n_cells = .N, n_valid = length(x),
      mean = mean(x), median = median(x), sd = sd(x), mad = mad(x), iqr = IQR(x),
      cv = if (abs(mean(x)) > 0) sd(x) / abs(mean(x)) else NA_real_,
      sd_stable = sd_stable_of(x, ft),
      q05 = quantile(x, .05, names = FALSE), q25 = quantile(x, .25, names = FALSE), q50 = quantile(x, .5, names = FALSE),
      q75 = quantile(x, .75, names = FALSE), q95 = quantile(x, .95, names = FALSE),
      skew = g1_skew(x), kurt_excess = g2_excess(x), bimodality_coef = bc_full(x))
  }, by = .(well_id, plate_id)]
}))
m <- merge(w, permetric, by = c("well_id","plate_id"), all.x = TRUE, allow.cartesian = TRUE)
m[, is_nominated_feature := (feature == nom_feature)]
assert_or_stop(nrow(m) == 81L, sprintf("metric rows not 81 (%d)", nrow(m)))
assert_or_stop(m[, all(n_cells >= MIN_CELLS_PER_WELL)], "a window well has < MIN_CELLS_PER_WELL cells")

# ---- consistency gate: cell-derived raw stats (+ bounded logit_sd) must match the 04 landscape ----
landstat <- land[, .(well_id, feature, l_median = median, l_sd = sd, l_mad = mad, l_logit_sd = logit_sd)]
chk <- merge(m[, .(well_id, feature, median, sd, mad, sd_stable)], landstat, by = c("well_id","feature"))
TOL <- 1e-8
assert_or_stop(chk[, all(abs(median - l_median) < TOL & abs(sd - l_sd) < TOL & abs(mad - l_mad) < TOL)],
               "cell-derived median/sd/mad disagree with the 04 landscape")
assert_or_stop(chk[feature %in% ECC_BOUNDED, all(abs(sd_stable - l_logit_sd) < TOL)],
               "M_level sd_stable (clamped logit) disagrees with the landscape logit_sd")

# ---- genuine mean-variance control: residual of per-well sd on per-well mean across the 9 window wells ----
m[, sd_resid_on_mean := {
  if (.N >= 3L && stats::var(mean) > 0) as.numeric(residuals(lm(sd ~ mean))) else rep(NA_real_, .N)
}, by = .(nom_id, feature)]

# ---- per-feature robust deadband scale (mad of sd_stable over that window's own 9 wells; floor to avoid 0) ----
scale_dt <- m[, .(scale = mad(sd_stable)), by = .(nom_id, feature)]
scale_dt[!is.finite(scale) | scale == 0, scale := 1e-9]   # near-zero deadband: concordance is the real discriminator

# ---- per (nomination, feature, plate): elevation at the transition vs flanks ----
wide <- dcast(m, nom_id + nom_compound + nom_regime + nom_feature + feature + is_nominated_feature + plate_id ~ position,
              value.var = c("sd","sd_stable","mean","n_cells","skew","bimodality_coef","sd_resid_on_mean","flag_low_retention"))
wide <- merge(wide, scale_dt, by = c("nom_id","feature"))
wide[, deadband        := DEADBAND_EPS * scale]
wide[, plate_low_qual  := (flag_low_retention_lo | flag_low_retention_mid | flag_low_retention_hi)]
wide[, peak_elev_raw    := sd_mid - pmax(sd_lo, sd_hi)]
wide[, peak_elev_stable := sd_stable_mid - pmax(sd_stable_lo, sd_stable_hi)]
wide[, monotone_stable  := sd_stable_hi - sd_stable_lo]
wide[, peak_elev_resid  := sd_resid_on_mean_mid - pmax(sd_resid_on_mean_lo, sd_resid_on_mean_hi)]
wide[, elevated_stable  := peak_elev_stable > deadband]
wide[, elevated_resid   := peak_elev_resid  > deadband]
wide[, survival_drop    := n_cells_mid < SURVIVAL_FRAC * ((n_cells_lo + n_cells_hi) / 2)]
wide[, bimodal_mid      := bimodality_coef_mid > BC_UNIFORM & bimodality_coef_mid > pmax(bimodality_coef_lo, bimodality_coef_hi)]
wide[, skew_changed     := abs(skew_mid - (skew_lo + skew_hi) / 2) > SKEW_DELTA]

# ---- cross-plate summary per (nomination, feature) + descriptive shape label ----
summ <- wide[, {
  good <- !plate_low_qual
  n_elev_stable <- sum(elevated_stable & good); n_elev_resid <- sum(elevated_resid & good)
  n_surv <- sum(survival_drop & good); n_bim <- sum(bimodal_mid & good); n_skew <- sum(skew_changed & good)
  concord <- n_elev_stable >= CONCORD_MIN_PLATES
  lab <- if (n_surv >= CONCORD_MIN_PLATES) "survival_loss"
         else if (n_bim >= CONCORD_MIN_PLATES) "subpopulation_mixture"
         else if (n_skew >= CONCORD_MIN_PLATES) "skew_change"
         else if (concord) "broadening"
         else "uniform_shift"
  .(n_plates = .N, n_plates_low_qual = sum(plate_low_qual), n_plates_used = sum(good),
    n_plates_elevated_stable = n_elev_stable, n_plates_elevated_resid = n_elev_resid,
    concordant_elevation = concord, mv_robust = n_elev_resid >= CONCORD_MIN_PLATES,
    n_plates_survival_drop = n_surv, n_plates_bimodal = n_bim, n_plates_skew_change = n_skew,
    median_peak_elev_stable = median(peak_elev_stable), median_monotone_stable = median(monotone_stable),
    median_peak_elev_resid = median(peak_elev_resid, na.rm = TRUE),
    shape_label = lab)
}, by = .(nom_id, nom_compound, nom_regime, nom_feature, feature, is_nominated_feature)]
setorder(summ, nom_id, feature)
assert_or_stop(nrow(summ) == 9L, sprintf("summary rows not 9 (%d)", nrow(summ)))
assert_or_stop(summ[!(shape_label %in% SHAPE_LABELS), .N] == 0L, "an invalid shape label was produced")

# ---- plot-ready ECDF deciles (per window well x feature) ----
PROBS <- seq(0.05, 0.95, length.out = 10)
ecdf_dt <- rbindlist(lapply(LEVEL_FEATURES, function(ft) {
  cw[, { x <- get(ft); x <- x[is.finite(x)]
    .(feature = ft, prob = PROBS, value = quantile(x, PROBS, names = FALSE)) }, by = .(well_id, plate_id)]
}))
ecdf_out <- merge(w[, .(well_id, nom_id, nom_compound, nom_regime, nom_feature, position, within_regime_dose_rank, win_dose)],
                  ecdf_dt, by = "well_id", all.x = TRUE, allow.cartesian = TRUE)
setorder(ecdf_out, nom_id, feature, plate_id, position, prob)
assert_or_stop(nrow(ecdf_out) == 810L, sprintf("ecdf rows not 810 (%d)", nrow(ecdf_out)))

# ---- assemble metric output ----
metrics_out <- m[, .(nom_id, nom_compound, nom_regime, nom_feature, feature, is_nominated_feature, position,
                     within_regime_dose_rank, win_dose, plate_id, well_id, retention, flag_low_retention,
                     n_cells, n_valid, mean, median, sd, mad, iqr, cv, sd_stable, q05, q25, q50, q75, q95,
                     skew, kurt_excess, bimodality_coef, sd_resid_on_mean)]
setorder(metrics_out, nom_id, feature, plate_id, position)

# ---- gates + leak guard (allow_vocab for position + shape labels) ----
g <- list(); addg <- function(c, p, d="") g[[length(g)+1]] <<- data.table(check=c, pass=isTRUE(p), detail=d)
addg("metrics_81",       nrow(metrics_out) == 81L, sprintf("%d", nrow(metrics_out)))
addg("summary_9",        nrow(summ) == 9L, sprintf("%d", nrow(summ)))
addg("ecdf_810",         nrow(ecdf_out) == 810L, sprintf("%d", nrow(ecdf_out)))
addg("nominated_feature_present", summ[is_nominated_feature == TRUE, .N] == 3L, "")
addg("shape_labels_valid", summ[!(shape_label %in% SHAPE_LABELS), .N] == 0L, "")
addg("positions_complete", metrics_out[, uniqueN(position), by = .(nom_id, feature)][, all(V1 == 3L)], "")
gdt <- rbindlist(g)
assert_public_clean(metrics_out, allow_vocab = POS, context = "phase-7 metrics")
assert_public_clean(summ,        allow_vocab = SHAPE_LABELS, context = "phase-7 summary")
assert_public_clean(ecdf_out,    allow_vocab = POS, context = "phase-7 ecdf")

cat("\n-- shape labels (nominated feature) --\n"); print(summ[is_nominated_feature == TRUE, .(nom_compound, feature, concordant_elevation, mv_robust, shape_label)])
cat("\n-- all (nomination x feature) labels --\n"); print(summ[, .(nom_id, feature, n_plates_used, concordant_elevation, mv_robust, shape_label)])
cat("\n-- gates --\n"); print(gdt)

fails <- gdt[pass == FALSE]
if (nrow(fails)) { log_line(SCRIPT, sprintf("FAIL: %d gates", nrow(fails)))
  stop(sprintf("PHASE 7 FAILED:\n%s", paste(sprintf("  - %s [%s]", fails$check, fails$detail), collapse="\n")), call.=FALSE) }
safe_fwrite(metrics_out, file.path(OUT, "06_heterogeneity_window_metrics.csv"))   # fail-closed
safe_fwrite(summ,        file.path(OUT, "06_heterogeneity_window_summary.csv"))
safe_fwrite(ecdf_out,    file.path(OUT, "06_heterogeneity_ecdf_deciles.csv"))
log_line(SCRIPT, sprintf("metrics %d | summary %d | ecdf %d | firewall+leak-guard clean | wrote 3 outputs",
                         nrow(metrics_out), nrow(summ), nrow(ecdf_out)))
cat("\n== PHASE 7 (heterogeneity-at-transition) PASSED ==\n")

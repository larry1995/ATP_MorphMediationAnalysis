#!/usr/bin/env Rscript
# 10_run_sensitivity_analyses.R — BLINDED ANALYSIS (plan PHASE 11): for every headline nomination, assess the 8
# prespecified sensitivity axes and label each primary/secondary/exploratory. Every "agree" flag is a DESCRIPTIVE
# sign/conclusion comparison, never a significance test (3 wells/dose). Each axis is evaluated against the HEADLINE
# CONCLUSION of its nomination: for Compound_021 the reportable negative co-response (A up & M down, both strong);
# for Compound_004 the M-dominant pattern (M strong-down, A non-responsive) — NOT the withheld ratio. N/A and
# infeasible cells carry agree=NA + an explicit note enum and are excluded from the robustness tallies.
# FIREWALL: sources ONLY _common_public.R; reads ONLY results/blinded/* (incl 02_cell_table.rds for recompute).
#
# Inputs : 05 noms, 04 landscape, 07 within-well coupling (+by-region), 02 cell table.
# Outputs: 10_sensitivity_matrix.csv (3 headlines x 8 axes), 10_sensitivity_alt_windows.csv (per feasible +/-1 shift).

source("/opt/GitHub/ATP_MorphMediationAnalysis/scripts/blinded/_common_public.R")
SCRIPT <- "10_run_sensitivity_analyses"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")

AXES  <- c("median_vs_mean","pearson_vs_spearman","raw_vs_corrected","low_retention_in_vs_excl",
           "alternative_windows","leave_one_plate_out","cell_area_adjustment","alternative_feature_pairings")
TIERS <- c("primary","secondary","exploratory")
NOTES <- c("agree","disagree","not_applicable","infeasible_window","ratio_unstable_bA_near_zero")
ALLOW <- c(AXES, TIERS, NOTES, "ratio","M_dominant","coupling")

land  <- fread(file.path(OUT, "04_categorical_dose_landscape.csv"))
cpl   <- fread(file.path(OUT, "07_within_well_coupling.csv"))
breg  <- fread(file.path(OUT, "07_coupling_by_region.csv"))
cells <- readRDS(PUB_CELLS); setDT(cells)

# ---- headline nominations (3); C021/A & C021/M share one physical window ----
headlines <- data.table(
  hid = 1:3,
  compound = c("Compound_004","Compound_021","Compound_021"),
  feature  = c("M_level","A_level","M_level"),
  win_lo = c(4L,2L,2L), win_mid = c(5L,3L,3L), win_hi = c(6L,4L,4L),
  conclusion = c("M_dominant","ratio","ratio"),
  window_shared = c(FALSE, TRUE, TRUE), shares_window_hid = c(NA_integer_, 3L, 2L))
REG <- "SolventRegime_02"

# ---- fresh well-level slope refit on a window (value_col = mean|median; optional low-ret drop / leave-one-plate) ----
fit_slope <- function(cmp, ranks, value_col = "mean", drop_lowret = FALSE, leave_plate = NA_character_) {
  wm <- land[blind_compound_id == cmp & solvent_regime == REG & within_regime_dose_rank %in% ranks &
             feature %in% c("A_level","M_level"),
             .(well_id, plate_id, dose_uM, flag_low_retention, feature, val = get(value_col))]
  w <- dcast(wm, well_id + plate_id + dose_uM + flag_low_retention ~ feature, value.var = "val")
  if (drop_lowret) w <- w[flag_low_retention == FALSE]
  if (!is.na(leave_plate)) w <- w[plate_id != leave_plate]
  if (nrow(w) < 4 || uniqueN(w$dose_uM) < 2 || uniqueN(w$plate_id) < 2) return(NULL)
  ld <- log10(w$dose_uM); pf <- factor(w$plate_id)
  fA <- lm(w$A_level ~ ld + pf); fM <- lm(w$M_level ~ ld + pf)
  sA <- summary(fA)$coef; sM <- summary(fM)$coef
  list(bA = sA["ld","Estimate"], tA = sA["ld","t value"], bM = sM["ld","Estimate"], tM = sM["ld","t value"])
}
# does the headline conclusion still hold under a refit?
holds <- function(conc, f) {
  if (is.null(f)) return(NA)
  if (conc == "ratio") (f$tA >= DENOM_GATE_T & f$bA > 0 & abs(f$tM) >= DENOM_GATE_T & f$bM < 0)
  else (abs(f$tM) >= DENOM_GATE_T & f$bM < 0 & f$tA < DENOM_GATE_T)               # M_dominant
}
hl_value <- function(conc, f) if (is.null(f)) NA_real_ else if (conc == "ratio") f$bM / f$bA else f$bM

# ---- window within-well coupling (median per-well r over the window wells, from 07) ----
win_cpl <- function(cmp, ranks) {
  w <- cpl[blind_compound_id == cmp & solvent_regime == REG & within_regime_dose_rank %in% ranks & include == TRUE]
  list(pearson = median(w$r_pearson), spearman = median(w$r_spearman), area_adj = median(w$r_area_adj))
}
# alternative-pairing coupling: per-well r(A_within_cell_variance, M_within_cell_MAD), median over window wells
alt_pair_r <- function(cmp, ranks) {
  cw <- cells[blind_compound_id == cmp & solvent_regime == REG & within_regime_dose_rank %in% ranks]
  rr <- cw[, { a <- A_within_cell_variance; m <- M_within_cell_MAD; ok <- is.finite(a) & is.finite(m)
               if (sum(ok) >= MIN_CELLS_PER_WELL && sd(a[ok]) > 0 && sd(m[ok]) > 0) cor(a[ok], m[ok]) else NA_real_ },
             by = well_id]
  median(rr$V1, na.rm = TRUE)
}

# ---- alternative adjacent windows: enumerate feasible +/-1 rank shifts from data ----
ranks_present <- function(cmp) sort(unique(land[blind_compound_id == cmp & solvent_regime == REG &
                                                eligible_for_dose_axis == TRUE, within_regime_dose_rank]))
altwin_rows <- list()
for (h in seq_len(nrow(headlines))) {
  H <- headlines[h]; have <- ranks_present(H$compound)
  for (sh in c(-1L, 1L)) {
    rk <- c(H$win_lo, H$win_mid, H$win_hi) + sh
    feasible <- all(rk %in% have)
    f <- if (feasible) fit_slope(H$compound, rk) else NULL
    ch <- holds(H$conclusion, f); b0 <- if (is.null(f)) NA else abs(f$tA) < DENOM_GATE_T
    note <- if (!feasible) "infeasible_window" else if (isTRUE(b0) && !isTRUE(ch)) "ratio_unstable_bA_near_zero" else if (isTRUE(ch)) "agree" else "disagree"
    altwin_rows[[length(altwin_rows)+1]] <- data.table(
      hid = H$hid, compound = H$compound, feature = H$feature, shift = sh, feasible = feasible,
      win_lo = rk[1], win_mid = rk[2], win_hi = rk[3],
      bA = if (is.null(f)) NA_real_ else f$bA, t_bA = if (is.null(f)) NA_real_ else f$tA,
      bM = if (is.null(f)) NA_real_ else f$bM, ratio = if (is.null(f)) NA_real_ else f$bM/f$bA,
      bA_near_zero = b0, conclusion_holds = ch, note = note)
  }
}
altwin <- rbindlist(altwin_rows); setorder(altwin, hid, shift)

# ---- build the 3 x 8 matrix ----
sign0 <- function(x) if (is.na(x)) NA_integer_ else as.integer(sign(x))
agree_sign <- function(p, a) if (is.na(p) || is.na(a)) NA else sign0(p) == sign0(a)
rows <- list()
for (h in seq_len(nrow(headlines))) {
  H <- headlines[h]; rk <- c(H$win_lo, H$win_mid, H$win_hi); conc <- H$conclusion
  base <- fit_slope(H$compound, rk, "mean"); base_v <- hl_value(conc, base)
  c0 <- win_cpl(H$compound, rk); p_cpl <- c0$pearson
  add <- function(axis, tier, qkind, applicable, primary, alt, agree) {
    note <- if (!isTRUE(applicable)) "not_applicable" else if (is.na(agree)) "not_applicable" else if (agree) "agree" else "disagree"
    rows[[length(rows)+1]] <<- data.table(hid=H$hid, compound=H$compound, feature=H$feature,
      win_lo=rk[1], win_mid=rk[2], win_hi=rk[3], window_shared=H$window_shared, shares_window_hid=H$shares_window_hid,
      axis=axis, tier=tier, quantity_kind=qkind, applicable=isTRUE(applicable),
      primary_value=primary, alt_value=alt, agree=agree, note=note)
  }
  # 1 median vs mean (slope; conclusion-keyed)
  fm <- fit_slope(H$compound, rk, "median")
  add("median_vs_mean","primary", conc, TRUE, base_v, hl_value(conc, fm), holds(conc, fm))
  # 2 Pearson vs Spearman (coupling sign)
  add("pearson_vs_spearman","secondary","coupling", TRUE, p_cpl, c0$spearman, agree_sign(p_cpl, c0$spearman))
  # 3 raw vs symmetrically corrected (per-well raw vs pooled-centered, transition region)
  pc <- breg[series_compound == H$compound & region == "transition", pooled_centered_r]
  pc <- if (length(pc)) pc[1] else NA_real_
  add("raw_vs_corrected","exploratory","coupling", TRUE, p_cpl, pc, agree_sign(p_cpl, pc))
  # 4 low-retention inclusion vs exclusion (slope; conclusion-keyed); N/A when the window has NO low-retention well
  #   (a zero-well exclusion is a vacuous no-op, not positive robustness — exclude it from the tally)
  n_lowret <- land[blind_compound_id == H$compound & solvent_regime == REG & within_regime_dose_rank %in% rk &
                   feature == "A_level" & flag_low_retention == TRUE, .N]
  if (n_lowret == 0L) add("low_retention_in_vs_excl","primary", conc, FALSE, base_v, base_v, NA)
  else { fl <- fit_slope(H$compound, rk, "mean", drop_lowret = TRUE)
         add("low_retention_in_vs_excl","primary", conc, TRUE, base_v, hl_value(conc, fl), holds(conc, fl)) }
  # 5 alternative windows (conclusion holds across ALL feasible shifts; flips noted)
  aw <- altwin[hid == H$hid]; feas <- aw[feasible == TRUE]
  if (nrow(feas) == 0) { add("alternative_windows","secondary", conc, FALSE, base_v, NA_real_, NA) }
  else {
    near0 <- any(feas$bA_near_zero %in% TRUE)
    ag <- all(feas$conclusion_holds %in% TRUE)
    worst <- feas[which.min(as.integer(feas$conclusion_holds %in% TRUE))]   # a non-holding (or first) shift
    worst_val <- if (conc == "ratio") worst$ratio[1] else worst$bM[1]       # match primary_value units (bM for M_dominant)
    note5 <- if (near0 && !ag) "ratio_unstable_bA_near_zero" else if (!ag) "disagree" else "agree"
    rows[[length(rows)+1]] <- data.table(hid=H$hid, compound=H$compound, feature=H$feature,
      win_lo=rk[1], win_mid=rk[2], win_hi=rk[3], window_shared=H$window_shared, shares_window_hid=H$shares_window_hid,
      axis="alternative_windows", tier="secondary", quantity_kind=conc, applicable=TRUE,
      primary_value=base_v, alt_value=worst_val, agree=ag, note=note5)
    # per-shift detail (incl. any infeasible shift) lives in 10_sensitivity_alt_windows.csv
  }
  # 6 leave-one-plate-out (fresh refit; conclusion-keyed). primary for the reportable ratio, secondary for M-dominant
  pls <- unique(land[blind_compound_id == H$compound & solvent_regime == REG & within_regime_dose_rank %in% rk, plate_id])
  lopo_holds <- sapply(pls, function(pl) holds(conc, fit_slope(H$compound, rk, "mean", leave_plate = pl)))
  lopo_agree <- if (length(pls) == 0L || any(is.na(lopo_holds))) NA else all(lopo_holds)   # NA-aware: a failed fold is N/A, not disagree
  tier6 <- if (conc == "ratio") "primary" else "secondary"
  add("leave_one_plate_out", tier6, conc, !is.na(lopo_agree), base_v, NA_real_, lopo_agree)
  # 7 cell-area adjustment (coupling sign)
  add("cell_area_adjustment","secondary","coupling", TRUE, p_cpl, c0$area_adj, agree_sign(p_cpl, c0$area_adj))
  # 8 alternative feature pairings (coupling sign on the variance/MAD pair)
  ap <- alt_pair_r(H$compound, rk)
  add("alternative_feature_pairings","exploratory","coupling", TRUE, p_cpl, ap, agree_sign(p_cpl, ap))
}
mat <- rbindlist(rows, fill = TRUE)
# robustness summary per headline (over APPLICABLE, non-NA-agree cells)
summ <- mat[applicable == TRUE & !is.na(agree), .(n_axes = .N, n_agree = sum(agree),
            primary_all_agree = all(agree[tier == "primary"])), by = .(hid, compound, feature)]
setorder(mat, hid, axis); setorder(summ, hid)

# ---- gates + leak guard ----
g <- list(); addg <- function(c, p, d="") g[[length(g)+1]] <<- data.table(check=c, pass=isTRUE(p), detail=d)
addg("matrix_24", nrow(mat) == 24L, sprintf("%d", nrow(mat)))               # 3 headlines x 8 axes, one row each
addg("axes_covered", mat[, uniqueN(axis), by = hid][, all(V1 == 8L)], "")   # 8 distinct axes per headline
addg("tiers_valid", mat[!(tier %in% TIERS), .N] == 0L, "")
addg("notes_valid", mat[!(note %in% NOTES), .N] == 0L, "")
addg("na_agree_is_na_note", mat[is.na(agree) & !(note %in% c("not_applicable","infeasible_window")), .N] == 0L, "")
addg("altwin_infeasible_is_na", altwin[feasible == FALSE & (!is.na(conclusion_holds) | note != "infeasible_window"), .N] == 0L, "")
addg("three_headlines", nrow(summ) == 3L, sprintf("%d", nrow(summ)))
gdt <- rbindlist(g)
assert_public_clean(mat,  allow_vocab = ALLOW, context = "phase-11 matrix")
assert_public_clean(altwin, allow_vocab = NOTES, context = "phase-11 alt-windows")
assert_public_clean(summ, context = "phase-11 summary")

cat("\n-- sensitivity matrix (agree by axis) --\n")
print(dcast(mat, compound + feature ~ axis, value.var = "agree")[, .(compound, feature, median_vs_mean,
      low_retention_in_vs_excl, leave_one_plate_out, alternative_windows, pearson_vs_spearman, cell_area_adjustment)])
cat("\n-- alt-window shifts --\n"); print(altwin[, .(compound, feature, shift, feasible, ratio = round(ratio,2), bA_near_zero, conclusion_holds)])
cat("\n-- robustness summary --\n"); print(summ)
cat("\n-- gates --\n"); print(gdt)

fails <- gdt[pass == FALSE]
if (nrow(fails)) { log_line(SCRIPT, sprintf("FAIL: %d gates", nrow(fails)))
  stop(sprintf("PHASE 11 FAILED:\n%s", paste(sprintf("  - %s [%s]", fails$check, fails$detail), collapse="\n")), call.=FALSE) }
safe_fwrite(mat,    file.path(OUT, "10_sensitivity_matrix.csv"))   # fail-closed
safe_fwrite(altwin, file.path(OUT, "10_sensitivity_alt_windows.csv"))
safe_fwrite(summ,   file.path(OUT, "10_sensitivity_summary.csv"))
log_line(SCRIPT, sprintf("matrix %d | alt-windows %d | summary %d | firewall+leak-guard clean | wrote 3 outputs",
                         nrow(mat), nrow(altwin), nrow(summ)))
cat("\n== PHASE 11 (sensitivity analyses) PASSED ==\n")

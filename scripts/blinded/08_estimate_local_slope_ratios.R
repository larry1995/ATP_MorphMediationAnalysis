#!/usr/bin/env Rscript
# 08_estimate_local_slope_ratios.R — BLINDED ANALYSIS (plan PHASE 9): estimate local dose-response slope ratios bM/bA
# for the coherent local windows (the Phase-6 nominations). Well-level models A~log10(dose)+plate and
# M~log10(dose)+plate on each window's 9 wells; extract bA/se/t, bM/se/t, and the SUR shared-design covariance
# cov(bA,bM); a Fieller 95% interval for the ratio; and the prespecified MATHEMATICAL gates (denominator
# strength, finite Fieller, residuals, plate consistency, leave-one-plate-out stability, retention, local
# linear adequacy). bM/bA is reported ONLY when ALL gates pass. NO expected-/wrong-sign criterion (step 4).
# The ratio is a local PROPORTIONAL CO-RESPONSE — not mediation, not causal, not directional (step 6).
# FIREWALL: sources ONLY _common_public.R; reads ONLY results/blinded/*. Well-level throughout — the cell-level
# n NEVER enters the slope SE or the Fieller interval (residual df = n_wells - p = 5).
#
# Inputs : 05_transition_nominations.csv, 04_categorical_dose_landscape.csv (well-mean A/M in column `mean`).
# Outputs: 08_slope_ratio_estimates.csv (per window: coefficients, cov, ratio, Fieller, every gate, report_ratio),
#          08_slope_ratio_lopo.csv (per window x left-out plate: bA, t_bA, bM, ratio),
#          08_slope_ratio_wellfits.csv (the 9 window well-means used; provenance/plot-ready).

source("/opt/GitHub/ATP_MorphMediationAnalysis/scripts/blinded/_common_public.R")
SCRIPT <- "08_estimate_local_slope_ratios"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")

RSTUDENT_MAX <- 3            # locked residual / local-linear-adequacy cutoff (n=9 wells, df=5)
LOPO_T_FLOOR <- DENOM_GATE_T # 3.2; C021 LOPO is marginal (min |t_bA|=3.37) — do NOT raise this floor
ALPHA <- 0.05

land <- fread(file.path(OUT, "04_categorical_dose_landscape.csv"))
noms <- fread(file.path(OUT, "05_transition_nominations.csv"))[nominated == TRUE]

# ---- inventory: 3 nominated rows -> exactly 2 unique coherent windows (C021 nominated on both A & M) ----
windows <- unique(noms[, .(blind_compound_id, solvent_regime, win_lo, win_mid, win_hi)])
assert_or_stop(nrow(windows) == 2L, sprintf("expected 2 unique coherent windows, got %d", nrow(windows)))

fit_window <- function(i) {
  cmp <- windows$blind_compound_id[i]; reg <- windows$solvent_regime[i]
  wl <- windows$win_lo[i]; wmid <- windows$win_mid[i]; wh <- windows$win_hi[i]
  nf <- noms[blind_compound_id == cmp & solvent_regime == reg, unique(feature)]
  wm <- land[blind_compound_id == cmp & solvent_regime == reg &
             within_regime_dose_rank %in% c(wl, wmid, wh) & feature %in% c("A_level","M_level"),
             .(well_id, plate_id, within_regime_dose_rank, dose_uM, feature, mean, retention, flag_low_retention)]
  w9 <- dcast(wm, well_id + plate_id + within_regime_dose_rank + dose_uM + retention + flag_low_retention ~ feature,
              value.var = "mean")
  assert_or_stop(nrow(w9) == 9L, sprintf("window %s did not resolve to 9 wells (%d)", cmp, nrow(w9)))

  ld <- log10(w9$dose_uM); pf <- factor(w9$plate_id)
  fA <- lm(w9$A_level ~ ld + pf); fM <- lm(w9$M_level ~ ld + pf)
  sA <- summary(fA)$coef; sM <- summary(fM)$coef
  bA <- sA["ld","Estimate"]; seA <- sA["ld","Std. Error"]; tA <- sA["ld","t value"]
  bM <- sM["ld","Estimate"]; seM <- sM["ld","Std. Error"]; tM <- sM["ld","t value"]
  n <- nrow(w9); p <- length(coef(fA)); df <- n - p                      # 9 - 4 = 5

  # SUR shared-design covariance of the two dose-slope estimators
  rA <- residuals(fA); rM <- residuals(fM)
  sigma_AM <- sum(rA * rM) / df
  X <- model.matrix(fA); XtXinv <- solve(crossprod(X)); di <- which(colnames(X) == "ld")
  cov_bAbM <- sigma_AM * XtXinv[di, di]
  ratio <- bM / bA

  # Fieller 95% interval (quadratic a*rho^2 + b*rho + c = 0; bounded iff a>0 i.e. g<1)
  tcrit <- qt(1 - ALPHA/2, df); vA <- seA^2; vM <- seM^2; cAM <- cov_bAbM
  a <- bA^2 - tcrit^2 * vA; b <- -2*bA*bM + 2*tcrit^2*cAM; cc <- bM^2 - tcrit^2 * vM
  gg <- (tcrit^2 * vA) / bA^2
  fieller_bounded <- a > 0
  fieller_lo <- NA_real_; fieller_hi <- NA_real_
  if (fieller_bounded) { disc <- b^2 - 4*a*cc
    if (disc >= 0) { r1 <- (-b - sqrt(disc))/(2*a); r2 <- (-b + sqrt(disc))/(2*a)
      fieller_lo <- min(r1, r2); fieller_hi <- max(r1, r2) } }

  # gates (math only; NO sign criterion)
  rsA <- rstudent(fA); rsM <- rstudent(fM); mid <- w9$within_regime_dose_rank == wmid
  residuals_ok     <- max(abs(rsA)) < RSTUDENT_MAX & max(abs(rsM)) < RSTUDENT_MAX
  local_linear_ok  <- max(abs(rsA[mid])) < RSTUDENT_MAX & max(abs(rsM[mid])) < RSTUDENT_MAX
  denom_strength   <- abs(tA) >= DENOM_GATE_T
  retention_ok     <- all(w9$retention >= RETENTION_MIN)

  # leave-one-plate-out (deterministic 3-fold)
  lopo <- rbindlist(lapply(sort(unique(w9$plate_id)), function(pl) {
    s <- w9[plate_id != pl]; lds <- log10(s$dose_uM); pfs <- factor(s$plate_id)
    fAs <- lm(s$A_level ~ lds + pfs); fMs <- lm(s$M_level ~ lds + pfs)
    bAs <- coef(fAs)["lds"]; tAs <- summary(fAs)$coef["lds","t value"]; bMs <- coef(fMs)["lds"]
    data.table(blind_compound_id = cmp, solvent_regime = reg, left_out_plate = pl,
               bA = bAs, t_bA = tAs, bM = bMs, ratio = bMs/bAs)
  }))
  plate_consistency <- all(sign(lopo$bA) == sign(bA)) & all(sign(lopo$bM) == sign(bM))
  lopo_stable <- all(sign(lopo$ratio) == sign(ratio)) & all(abs(lopo$t_bA) >= LOPO_T_FLOOR)
  report_ratio <- denom_strength & fieller_bounded & residuals_ok & plate_consistency &
                  lopo_stable & retention_ok & local_linear_ok

  est <- data.table(blind_compound_id = cmp, solvent_regime = reg, win_lo = wl, win_mid = wmid, win_hi = wh,
                    nominated_on_A = "A_level" %in% nf, nominated_on_M = "M_level" %in% nf, n_wells = n,
                    bA = bA, se_bA = seA, t_bA = tA, bM = bM, se_bM = seM, t_bM = tM, cov_bAbM = cov_bAbM,
                    ratio_bM_bA = ratio, fieller_lo = fieller_lo, fieller_hi = fieller_hi,
                    fieller_bounded = fieller_bounded, g = gg, denom_strength = denom_strength,
                    residuals_ok = residuals_ok, plate_consistency = plate_consistency, lopo_stable = lopo_stable,
                    retention_ok = retention_ok, local_linear_ok = local_linear_ok, report_ratio = report_ratio,
                    max_rstudent_A = max(abs(rsA)), max_rstudent_M = max(abs(rsM)), min_retention = min(w9$retention))
  wf <- w9[, .(blind_compound_id = cmp, solvent_regime = reg, well_id, plate_id, within_regime_dose_rank,
               dose_uM, A_mean = A_level, M_mean = M_level, retention, flag_low_retention)]
  list(est = est, lopo = lopo, wf = wf)
}

res <- lapply(seq_len(nrow(windows)), fit_window)
est  <- rbindlist(lapply(res, `[[`, "est"));  setorder(est, blind_compound_id, solvent_regime)
lopo <- rbindlist(lapply(res, `[[`, "lopo")); setorder(lopo, blind_compound_id, left_out_plate)
wf   <- rbindlist(lapply(res, `[[`, "wf"));   setorder(wf, blind_compound_id, within_regime_dose_rank, plate_id)

# ---- gates + leak guard ----
g <- list(); addg <- function(c, p, d="") g[[length(g)+1]] <<- data.table(check=c, pass=isTRUE(p), detail=d)
addg("two_windows",   nrow(est) == 2L, sprintf("%d", nrow(est)))
addg("nine_wells_each", nrow(wf) == 18L, sprintf("%d", nrow(wf)))
addg("lopo_6", nrow(lopo) == 6L, sprintf("%d", nrow(lopo)))
addg("no_sign_gate", !any(grepl("sign|expected|wrong", names(est))), "")  # step 4: no sign criterion column
# ground-truth regression checks (prespecified windows; verified by plan-review)
addg("c021_ratio_xcheck", est[blind_compound_id=="Compound_021", abs(ratio_bM_bA - (-0.4872))] < 0.02, "")
addg("c021_reports",  isTRUE(est[blind_compound_id=="Compound_021", report_ratio]), "")
addg("c004_withheld", isFALSE(est[blind_compound_id=="Compound_004", report_ratio]), "")
gdt <- rbindlist(g)
for (o in list(est, lopo, wf)) assert_public_clean(o, context = "phase-9 output")

cat("\n-- slope-ratio estimates --\n")
print(est[, .(blind_compound_id, bA = round(bA,3), t_bA = round(t_bA,2), bM = round(bM,3), ratio = round(ratio_bM_bA,3),
              fieller_lo = round(fieller_lo,3), fieller_hi = round(fieller_hi,3), denom_strength, retention_ok, report_ratio)])
cat("\n-- LOPO --\n"); print(lopo[, .(blind_compound_id, left_out_plate, t_bA = round(t_bA,2), ratio = round(ratio,3))])
cat("\n-- gates --\n"); print(gdt)

fails <- gdt[pass == FALSE]
if (nrow(fails)) { log_line(SCRIPT, sprintf("FAIL: %d gates", nrow(fails)))
  stop(sprintf("PHASE 9 FAILED:\n%s", paste(sprintf("  - %s [%s]", fails$check, fails$detail), collapse="\n")), call.=FALSE) }
safe_fwrite(est,  file.path(OUT, "08_slope_ratio_estimates.csv"))   # fail-closed
safe_fwrite(lopo, file.path(OUT, "08_slope_ratio_lopo.csv"))
safe_fwrite(wf,   file.path(OUT, "08_slope_ratio_wellfits.csv"))
log_line(SCRIPT, sprintf("windows %d | reported %d | firewall+leak-guard clean | wrote 3 outputs",
                         nrow(est), est[report_ratio == TRUE, .N]))
cat("\n== PHASE 9 (local slope ratios) PASSED ==\n")

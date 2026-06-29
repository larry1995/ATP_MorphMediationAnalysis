#!/usr/bin/env Rscript
# QUARANTINED POST-UNBLINDED PROVENANCE SCRIPT.
# Not part of the blinded primary pipeline; not used for transition selection
# or classification. Retained unchanged below for historical provenance and may
# contain superseded biological assumptions or terminology.
#
# 08_threepoint_doseresponse_coupling.R
# Local-linear ("3-point") dose-response characterization of FOUR added compounds, extending the
# ATP<->morphology COUPLING register. Per the Codex methodology review (2026-06-24): these compounds
# are mechanistically diverse and NOT ATP-only ETC inhibitors, so they do NOT satisfy the exclusion
# restriction that lets script 07 read mediation DIRECTION. They are reported here as DESCRIPTIVE,
# direction-agnostic dose-coupling -- never as ATP-specific instruments, and deliberately kept OUT of
# the script-07 IV/over-identification panel.
#
# METHOD (mimic the sigmoid as a local straight line around IC50):
#  * unit of analysis = WELL means (3 wells/conc); plate fixed effects -> honest residual df (~5 for 3
#    concentrations, ~8 for 4). Cell-level slopes would be pseudoreplication (rejected in scripts 02/03).
#  * standardize each well's mean atp_median / morph_med_ecc vs the DMSO baseline (frozen cell-level SD,
#    plate-matched: subtract the same-plate DMSO mean), consistent with scripts 04/07.
#  * primary transform f(conc)=log10(conc) (response ~linear in log-dose near IC50; script 04 already
#    uses log10(dose) for its mean_slope). reciprocal 1/conc and raw-linear = SENSITIVITY only; if the
#    slope sign flips across transforms the coupling is downgraded to descriptive.
#  * fit z_atp_well ~ f(conc) + plate -> slope bA + SE + first-stage t (does the compound move ATP?)
#         z_ecc_well ~ f(conc) + plate -> slope bM + SE
#  * SURVIVOR-CLEAN: drop conc points with survfrac < SURV_MIN; a slope dragged through the death cliff
#    inherits the documented survivorship-collider bias. Need >= MIN_PTS retained concentrations to call
#    the clean slope well-powered; the FULL window is also reported, flagged as toxicity/collider-exposed.
#  * descriptive slope ratio bM/bA = local d(morph)/d(ATP); reported ONLY for the survivor-clean,
#    well-powered case when the ATP first stage is STRONG (|bA|/SE(bA) > FS_T = 3.2) and not wrong-sign;
#    CI by Fieller's theorem (denominator can cross zero, which delta-method CIs hide). Else the two
#    slopes stand alone (ratio NA). This is a DESCRIPTIVE co-response ratio, not a causal/IV estimate.
#  * ATeam caveats: report sat_frac (frac cells >= 2.9 ceiling) + a wrong-sign flag (bA > 0 = ATP
#    *rises*, a suspected pH/ratiometric artifact for these compounds) -> suppress the descriptive slope ratio.
#  * robust monotone-trend sensitivity: Kendall tau of well-mean response vs dose (tie-tolerant).

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
RNGkind("L'Ecuyer-CMRG"); SEED <- 20260618L; set.seed(SEED)

ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
META <- file.path(ROOT, "MetaData"); OUT <- file.path(ROOT, "results")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

CLEAN <- c("well_id","cell_id","frame","timestamp","folder","plate_idx","cond_idx",
           "morph_med_fiberlen","morph_mad_fiberlen","morph_med_ecc","morph_mad_ecc",
           "morph_var_fiberlen","morph_var_ecc","cell_ecc","cell_area",
           "atp_median","atp_mean","atp_mad","atp_var")

SURV_MIN <- 0.6      # survivor-clean retention floor (pre-cliff)
MIN_PTS  <- 3L       # >= this many clean concentrations -> "well-powered" clean slope
FS_T     <- 3.2      # first-stage |t| gate before a Wald ratio is reportable (~sqrt(10))
SAT_CEIL <- 2.9      # ATeam saturation ceiling
DMSO_IDX <- 3L

# user-specified windows, resolved to cond_idx (names = dose uM). Conditions are keyed by index; the
# names()=dose labels are cross-checked against categories.csv PositionName below (a swap here is exactly
# the bug the 10x Codex review caught: AMPK 180=5uM, 208=3uM, NOT 180=3/208=5).
COMPOUNDS <- list(
  AMPK_activator_2 = c("3" = 208L, "5" = 180L, "10" = 139L),                       # 3 highest (3-10 uM); 208=3,180=5,139=10
  Visomitin        = c("0.5" = 58L, "1" = 134L, "1.5" = 115L, "3" = 150L),          # 0.5-3 uM
  Chelerythrine    = c("1" = 176L, "1.5" = 20L, "3" = 182L, "5" = 169L),            # plain, 1-5 uM
  CIL56            = c("0.5" = 116L, "1" = 191L, "1.5" = 155L, "3" = 127L)          # 0.5-3 uM
)
TRANSFORMS <- list(log10 = function(d) log10(d), recip = function(d) 1 / d, linear = function(d) d)

# ---- guard against cond_idx<->dose drift: assert every mapped label matches the categories PositionName ----
catg <- fread(file.path(META, "chronic-single-cell_categories.csv"))
setnames(catg, c("category_index","FolderName","BaseName","PositionName"))
dose_of_cond <- function(ci) {
  nm <- catg[category_index == ci, PositionName]
  if (!length(nm) || is.na(nm) || nm == "") return(NA_real_)
  as.numeric(sub(".*_([0-9.]+)$", "\\1", sub("\\+.*$", "", nm)))   # dose = number after last "_" of the pre-"+" stem
}
for (cmp in names(COMPOUNDS)) {
  cc <- COMPOUNDS[[cmp]]
  for (j in seq_along(cc)) {
    lab <- as.numeric(names(cc)[j]); got <- dose_of_cond(cc[[j]])
    if (!isTRUE(all.equal(lab, got)))
      stop(sprintf("COMPOUND MAP MISMATCH: %s cond_idx %d labeled %s uM but categories.csv says %s uM",
                   cmp, cc[[j]], names(cc)[j], format(got)))
  }
}
cat(sprintf("[check] all %d compound cond_idx->dose labels match categories.csv PositionName\n",
            sum(lengths(COMPOUNDS))))

# ============================ load + baseline ============================
obj <- fread(file.path(META, "chronic-single-cell_objects.csv"), showProgress = FALSE)
setnames(obj, CLEAN)
n_raw <- nrow(obj)
obj <- obj[is.finite(atp_median) & is.finite(morph_med_ecc)]
cat(sprintf("[load] dropped %d/%d (%.4f%%) non-finite ATP/morph cells\n",
            n_raw - nrow(obj), n_raw, 100 * (n_raw - nrow(obj)) / n_raw))
obj[, plate := factor(plate_idx, levels = 1:3, labels = c("DST1","DST2","DST3"))]

dm <- obj[cond_idx == DMSO_IDX]
sd_atp <- sd(dm$atp_median); sd_ecc <- sd(dm$morph_med_ecc)
dmso_plate <- dm[, .(b_atp = mean(atp_median), b_ecc = mean(morph_med_ecc)), by = plate]
# QC log: persist the frozen standardization constants + per-plate DMSO baselines so the
# standardization is auditable without rerunning (Codex 10x review improvement).
qc <- rbind(
  data.table(item = "sd_atp_DMSO_cell", plate = NA_character_, value = sd_atp),
  data.table(item = "sd_ecc_DMSO_cell", plate = NA_character_, value = sd_ecc),
  dmso_plate[, .(item = "DMSO_plate_mean_atp", plate = as.character(plate), value = b_atp)],
  dmso_plate[, .(item = "DMSO_plate_mean_ecc", plate = as.character(plate), value = b_ecc)])
fwrite(qc, file.path(OUT, "threepoint_doseresponse_qc.csv"))
cat(sprintf("[qc] frozen DMSO cell-level SD: atp=%.6f ecc=%.6f | per-plate DMSO baselines -> qc.csv\n", sd_atp, sd_ecc))

ppw <- obj[, .(cpw = .N / uniqueN(well_id)), by = .(cond_idx, plate)]
dmso_ppw <- ppw[cond_idx == DMSO_IDX, .(plate, base_cpw = cpw)]
survfrac <- function(ci) {
  st <- merge(ppw[cond_idx == ci, .(plate, point_cpw = cpw)], dmso_ppw, by = "plate")
  if (!nrow(st)) return(NA_real_)
  mean(st$point_cpw / st$base_cpw)
}

# ============================ helpers ============================
# well-level standardized table for one compound's conditions
well_tab <- function(conds) {
  ci <- as.integer(conds); doses <- as.numeric(names(conds))
  w <- obj[cond_idx %in% ci,
           .(m_atp = mean(atp_median), m_ecc = mean(morph_med_ecc),
             n_cells = .N, sat = mean(atp_median >= SAT_CEIL)),
           by = .(cond_idx, well_id, plate)]
  pre <- nrow(w)
  w <- merge(w, dmso_plate, by = "plate")
  stopifnot(nrow(w) == pre)   # plate merge must not drop or duplicate well rows
  w[, `:=`(zatp = (m_atp - b_atp) / sd_atp, zecc = (m_ecc - b_ecc) / sd_ecc)]
  w[, dose := doses[match(cond_idx, ci)]]
  surv_by <- vapply(ci, survfrac, numeric(1)); names(surv_by) <- as.character(ci)
  w[, surv := surv_by[as.character(cond_idx)]]
  w[]
}

# slope of z ~ f(dose) + plate at the WELL level
fit_slope <- function(w, zcol, fdose) {
  if (uniqueN(w$dose) < 2) return(list(b = NA_real_, se = NA_real_, t = NA_real_, df = NA_integer_, p = NA_real_, resid = NULL))
  w2 <- copy(w); w2[, x := fdose(dose)]
  form <- if (uniqueN(w2$plate) > 1) reformulate(c("x","plate"), zcol) else reformulate("x", zcol)
  m <- lm(form, data = w2)
  s <- coef(summary(m))
  if (!"x" %in% rownames(s)) return(list(b = NA_real_, se = NA_real_, t = NA_real_, df = NA_integer_, p = NA_real_, resid = NULL))
  list(b = s["x","Estimate"], se = s["x","Std. Error"], t = s["x","t value"],
       df = df.residual(m), p = s["x","Pr(>|t|)"], resid = residuals(m))
}

# Fieller CI for R = bM/bA given slopes, SEs, residual correlation re, df. Returns c(lo, hi) or
# c(-Inf,Inf) if the denominator is too weak (interval unbounded) -> the honest "ratio undefined" signal.
# Cov(bA,bM)=re*seA*seM is the homoskedastic same-design (SUR) approximation, valid because both slopes
# come from the identical well-level design matrix; only invoked when a ratio is actually reportable.
fieller_ci <- function(bA, bM, seA, seM, re, df, level = 0.95) {
  if (any(is.na(c(bA, bM, seA, seM, re, df))) || df < 1) return(c(NA_real_, NA_real_))
  re <- max(-1, min(1, re))                                    # defensive clamp (cor() is already in [-1,1])
  z <- qt(1 - (1 - level) / 2, df)
  vAA <- seA^2; vMM <- seM^2; vAM <- re * seA * seM           # Cov(bA,bM)=re*seA*seM (shared design)
  denom <- bA^2 - z^2 * vAA
  if (denom <= 0) return(c(-Inf, Inf))                        # weak denominator -> unbounded (undefined)
  ctr  <- bA * bM - z^2 * vAM
  disc <- ctr^2 - denom * (bM^2 - z^2 * vMM)
  if (disc < 0) return(c(-Inf, Inf))
  c((ctr - sqrt(disc)) / denom, (ctr + sqrt(disc)) / denom)
}

kendall_trend <- function(w, zcol) {
  out <- tryCatch(suppressWarnings(cor.test(w$dose, w[[zcol]], method = "kendall")),
                  error = function(e) NULL)
  if (is.null(out)) return(c(tau = NA_real_, p = NA_real_))
  c(tau = unname(out$estimate), p = out$p.value)
}

# ============================ per-compound analysis ============================
rows <- list(); sens_rows <- list(); pts <- list()
for (cmp in names(COMPOUNDS)) {
  w_all <- well_tab(COMPOUNDS[[cmp]])
  pts[[cmp]] <- copy(w_all)[, compound := cmp]
  for (subset in c("survivor_clean","full_window")) {
    w <- if (subset == "survivor_clean") w_all[is.finite(surv) & surv >= SURV_MIN] else w_all
    n_conc <- uniqueN(w$dose); n_wells <- nrow(w)
    well_powered <- n_conc >= MIN_PTS
    # fit ALL transforms once (primary = log10; recip/linear = sensitivity, emitted to a separate CSV)
    fitsA <- lapply(TRANSFORMS, function(f) fit_slope(w, "zatp", f))
    fitsM <- lapply(TRANSFORMS, function(f) fit_slope(w, "zecc", f))
    fa <- fitsA$log10; fm <- fitsM$log10
    for (tn in names(TRANSFORMS))
      sens_rows[[length(sens_rows)+1]] <- data.table(
        compound = cmp, subset = subset, transform = tn,
        bA = fitsA[[tn]]$b, seA = fitsA[[tn]]$se, tA = fitsA[[tn]]$t,
        bM = fitsM[[tn]]$b, seM = fitsM[[tn]]$se, tM = fitsM[[tn]]$t)
    re <- if (!is.null(fa$resid) && !is.null(fm$resid) && length(fa$resid) == length(fm$resid) && length(fa$resid) > 2)
            suppressWarnings(cor(fa$resid, fm$resid)) else NA_real_
    fs_strong  <- is.finite(fa$t) && abs(fa$t) > FS_T
    wrong_sign <- is.finite(fa$b) && fa$b > 0           # ATP rising = suspected pH/ratiometric artifact
    # ratio reportable ONLY on the survivor-clean, well-powered, strong, right-sign case (no full-window
    # leak: a strong-negative slope dragged through the death cliff must not emit a ratio)
    report_ratio <- subset == "survivor_clean" && fs_strong && !wrong_sign && well_powered
    fie    <- if (report_ratio) fieller_ci(fa$b, fm$b, fa$se, fm$se, re, min(c(fa$df, fm$df), na.rm = TRUE)) else c(NA_real_, NA_real_)
    sratio <- if (report_ratio) fm$b / fa$b else NA_real_
    # direction-corrected sign stability: 1/conc reverses dose order, so multiply each slope's sign by
    # the sign of cor(f(dose), dose) before comparing across transforms (else a stable monotone trend
    # reads as "unstable").
    dir_of <- sapply(TRANSFORMS, function(f) { xx <- f(w$dose); if (uniqueN(xx) < 2) NA_real_ else sign(cor(xx, w$dose)) })
    csA <- vapply(names(TRANSFORMS), function(tn) sign(fitsA[[tn]]$b) * dir_of[[tn]], numeric(1))
    csM <- vapply(names(TRANSFORMS), function(tn) sign(fitsM[[tn]]$b) * dir_of[[tn]], numeric(1))
    # non-estimable rows (e.g. only 1 survivor-clean dose -> no slope fit) have NO slopes to be stable;
    # report NA, not a spurious TRUE from the empty-set "<=1 unique sign" check.
    sign_stable <- if (sum(is.finite(csA)) == 0 || sum(is.finite(csM)) == 0) NA
                   else (uniqueN(csA[is.finite(csA)]) <= 1) && (uniqueN(csM[is.finite(csM)]) <= 1)
    ka <- kendall_trend(w, "zatp"); km <- kendall_trend(w, "zecc")
    rows[[length(rows)+1]] <- data.table(
      compound = cmp, subset = subset, transform = "log10",
      n_conc = n_conc, n_wells = n_wells, well_powered = well_powered,
      doses = paste(sort(unique(w$dose)), collapse = "/"),
      surv_min = if (nrow(w)) min(w$surv, na.rm = TRUE) else NA_real_,
      surv_max = if (nrow(w)) max(w$surv, na.rm = TRUE) else NA_real_,
      sat_frac = if (nrow(w)) weighted.mean(w$sat, w$n_cells) else NA_real_,   # pooled cell-level saturation fraction
      bA = fa$b, seA = fa$se, tA = fa$t, dfA = fa$df, pA = fa$p, first_stage_strong = fs_strong,
      atp_wrong_sign = wrong_sign,
      bM = fm$b, seM = fm$se, tM = fm$t, pM = fm$p,
      resid_cor = re, sign_stable_across_transforms = sign_stable,
      slope_ratio_bM_bA = sratio, fieller_lo = fie[1], fieller_hi = fie[2], ratio_reported = report_ratio,
      kendall_tau_atp = ka["tau"], kendall_p_atp = ka["p"],
      kendall_tau_ecc = km["tau"], kendall_p_ecc = km["p"])
  }
}
res <- rbindlist(rows); sens <- rbindlist(sens_rows)
fwrite(res, file.path(OUT, "threepoint_doseresponse_slopes.csv"))
fwrite(sens, file.path(OUT, "threepoint_doseresponse_sensitivity.csv"))
allpts <- rbindlist(pts)
fwrite(allpts[, .(compound, cond_idx, dose, plate, well_id, n_cells, surv, sat, zatp, zecc)],
       file.path(OUT, "threepoint_doseresponse_wellpoints.csv"))

# ============================ figure: per-compound dose-response (well points + clean fit) ============================
plong <- melt(allpts, id.vars = c("compound","dose","plate","surv"),
              measure.vars = c("zatp","zecc"),
              variable.name = "channel", value.name = "z")
plong[, channel := factor(channel, levels = c("zatp","zecc"),
                          labels = c("ATP (atp_median)", "morphology (median ecc)"))]
plong[, clean := is.finite(surv) & surv >= SURV_MIN]
p <- ggplot(plong, aes(dose, z, color = channel)) +
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_smooth(data = plong[clean == TRUE], aes(group = channel), method = "lm", formula = y ~ x,
              se = TRUE, linewidth = 0.6) +
  geom_point(aes(shape = clean), size = 2.4, alpha = 0.9) +
  scale_x_log10() +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                     name = "survivor-clean\n(surv>=0.6)") +
  facet_wrap(~ compound, scales = "free_x", nrow = 1) +
  labs(title = "3-point local-linear dose-response of added compounds (DESCRIPTIVE coupling, not IV)",
       subtitle = "Well-level standardized effect vs DMSO (z), log10-dose. Lines = survivor-clean OLS slope. Open points = below 0.6 retention (death-cliff / collider-exposed).",
       x = "concentration (uM, log10 scale)", y = "standardized effect vs DMSO (z, frozen DMSO SD)",
       caption = paste(strwrap(paste(
         "These four compounds are NOT ATP-only ETC inhibitors, so they do not satisfy the script-07 exclusion",
         "restriction and carry NO mediation direction -- shown only as direction-agnostic dose-coupling. A",
         "descriptive slope ratio bM/bA is reported (table) only where the ATP first stage is strong (|t|>3.2) and not wrong-sign."),
         width = 140), collapse = "\n")) +
  theme_bw(base_size = 11) +
  theme(plot.subtitle = element_text(size = 8.5), plot.caption = element_text(hjust = 0, size = 7.5),
        legend.position = "right")
ggsave(file.path(FIG, "fig_threepoint_doseresponse.png"), p, width = 13, height = 5.2, dpi = 150)

# ============================ console digest ============================
cat("\n== 3-point dose-response coupling (added compounds) | seed", SEED, "==\n")
cat("DMSO baseline cells/well:", round(nrow(dm)/uniqueN(dm$well_id), 1),
    "| SURV_MIN", SURV_MIN, "| first-stage |t| gate", FS_T, "\n\n")
show <- res[, .(compound, subset, n_conc, well_powered, doses,
                surv = sprintf("%.2f-%.2f", surv_min, surv_max), sat = round(sat_frac, 2),
                bA = round(bA, 3), tA = round(tA, 2), bM = round(bM, 3), tM = round(tM, 2),
                wrong_sign = atp_wrong_sign, fs_strong = first_stage_strong,
                ratio = ifelse(ratio_reported, sprintf("%.2f", slope_ratio_bM_bA), "NA"),
                fieller = ifelse(ratio_reported, sprintf("[%.2f,%.2f]", fieller_lo, fieller_hi), "-"))]
print(show, nrows = 100)
cat("\nInterpretation: bA = ATP dose-slope, bM = morphology dose-slope (per log10 uM), standardized vs DMSO.\n")
cat("A descriptive slope ratio is shown ONLY for survivor-clean, well-powered rows with a strong ATP first\n")
cat("stage (|t|>3.2) that is not wrong-sign (rising). It is a co-response descriptor, NOT a causal/IV estimate.\n")
cat(sprintf("Survivor-clean rows with well_powered=FALSE have <%d retained concentrations -> the responsive\n", MIN_PTS))
cat("window sits in the death cliff; read the full_window row as toxicity/survivor-selection, NOT a clean slope.\n")
cat("\nThese compounds are a DESCRIPTIVE coupling register (NOT ATP-only instruments) -> kept OUT of the\n")
cat("script-07 IV/over-identification direction panel by design (Codex review 2026-06-24).\n")
cat("\n== wrote threepoint_doseresponse_slopes.csv / threepoint_doseresponse_sensitivity.csv /",
    "threepoint_doseresponse_wellpoints.csv + figures/fig_threepoint_doseresponse.png ==\n")

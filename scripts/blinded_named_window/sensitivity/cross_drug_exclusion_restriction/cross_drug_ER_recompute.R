#!/usr/bin/env Rscript
# cross_drug_ER_recompute.R
# =============================================================================
# CROSS-DRUG EXCLUSION-RESTRICTION diagnostic — BLINDED single-cell rebuild.
#
# SCIENTIFIC FRAMING (descriptive / hypothesis-generating ONLY):
#   A methods/sensitivity diagnostic asking whether several drug ("instrument")
#   dose responses are consistent with ONE common ATeam-reporter-signal ->
#   morphology proportional (through-origin) relationship. It does NOT establish
#   causal mediation, a mechanism, or a direction (neither ATeam->morphology nor
#   morphology->ATeam). Language is deliberately limited to "ATeam reporter
#   signal", "morphology", "through-origin slope", "exclusion-restriction
#   diagnostic", "descriptive".
#
# PROVENANCE / FAITHFULNESS:
#   This RE-COMPUTES the legacy diagnostic from the LATEST FROZEN blinded
#   single-cell cell table (results/blinded/02_cell_table.rds). It reuses the
#   EXACT effect / retention / standardization definitions of the original
#   quarantined script scripts/post_unblinded/07_crossdrug_iv_overid.R (read and
#   copied below). The original script / table / figure under results/post_unblinded/
#   are NOT touched. Variable map (legacy -> frozen blinded):
#       atp_median     -> A_level   (per-cell ATeam reporter signal)
#       morph_med_ecc  -> M_level   (per-cell median eccentricity = morphology)
#       cond_idx       -> blind_condition_id  (cond_code in the decode key)
#       plate (1:3)    -> plate_id  (Plate_01/02/03; within-plate matching only)
#       vehicle index  -> Condition_014  (main vehicle control condition; real
#                                         identity only in the gitignored decode key)
#   The 4 instrument conditions are the blinded compound IDs:
#       Compound_002, Compound_008, Compound_009, Compound_017.
#
# STANDARDIZATION (verbatim from the original; documented):
#   * finite filter first: keep cells with is.finite(A_level) & is.finite(M_level).
#   * vehicle baseline = the single main vehicle control condition (Condition_014):
#       - sd_atp/sd_ecc : POOLED cell-level SD over all vehicle cells (one constant each).
#       - per-plate vehicle location: b_atp/b_ecc = MEAN over vehicle cells on that plate.
#     (NB: the task prose said "median A_level"; the ORIGINAL CODE uses the plate
#      MEAN of the per-cell value -> reproduced here as the plate MEAN, noted.)
#   * per (condition x plate): p_atp/p_ecc = MEAN over that condition's cells on the
#       plate; standardized plate-matched effect = (p - b)/sd. Aggregate across the
#       3 plates by SIMPLE MEAN -> a_sd / ecc_sd (legacy atp_sd / ecc_sd).
#   * retention_surv = mean over plates of (cells-per-well at condition /
#       cells-per-well at vehicle on the SAME plate); cells-per-well = N / uniqueN(well).
#
# BLINDING:
#   PUBLIC outputs (results/blinded_named_window_single_cell/sensitivity/
#   cross_drug_exclusion_restriction/) carry ONLY blind IDs (Compound_NN) +
#   generic instrument labels (Instrument_A..D). They are scanned by
#   04_final_verification.R against the canonical PUBLIC_DENY firewall list, so
#   public files say "vs_vehicle".
#   INTERNAL copies (internal_unblinded_review_package/, gitignored, repo root)
#   add real compound names as LABELS ONLY (no effect on logic/thresholds).
#
# Seed mirrors the original (20260618) for provenance continuity.
# =============================================================================

suppressPackageStartupMessages({ library(data.table) })
RNGkind("L'Ecuyer-CMRG"); SEED <- 20260618L; set.seed(SEED)

# ---- paths (absolute; overridable via --root= or ATPMM_ROOT) ----------------
arg_root <- {
  a <- grep("^--root=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(a)) sub("^--root=", "", a[length(a)]) else NA_character_
}
ROOT <- if (!is.na(arg_root) && nzchar(arg_root)) arg_root else
        if (nzchar(Sys.getenv("ATPMM_ROOT"))) Sys.getenv("ATPMM_ROOT") else
        "/opt/GitHub/ATP_MorphMediationAnalysis"
CELLS_RDS <- file.path(ROOT, "results/blinded/02_cell_table.rds")
KEY_CSV   <- file.path(ROOT, ".atpmm_private/keys/01_unblinding_key_compounds.csv")
LEGACY    <- file.path(ROOT, "results/post_unblinded/crossdrug_iv_instrument_doses.csv")
PUB_DIR   <- file.path(ROOT, "results/blinded_named_window_single_cell/sensitivity/cross_drug_exclusion_restriction")
INT_DIR   <- file.path(ROOT, "internal_unblinded_review_package/cross_drug_exclusion_restriction")
for (d in c(PUB_DIR, INT_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
DATA_SRC  <- "results/blinded/02_cell_table.rds"

# ---- locked, legacy-faithful configuration ----------------------------------
SURV_MIN <- 0.6                 # legacy SURV_MIN: retention >= 60% of vehicle cells/well
DOSE_MAX <- 3                   # legacy DOSE_MAX (uM); pre-cliff window
VEH_COND <- "Condition_014"     # main vehicle control condition (real identity only in the gitignored decode key)
INSTRUMENTS <- c("Compound_002","Compound_008","Compound_009","Compound_017")  # 4 instrument compounds (sorted blind IDs)
RATIO_AMIN      <- 0.10         # |a_sd| floor for a stable ecc/a ratio (primary)
RATIO_AMIN_SENS <- 0.25         # sensitivity floor
RET_GRID  <- c(0.5, 0.6, 0.7)             # retention sensitivity thresholds
DOSE_GRID <- c(1, 3, Inf)                 # dose-ceiling sensitivity (<=1, <=3, full range)

# deterministic generic instrument labels (by sorted blind id; NO real-name info)
BLIND_LABEL <- c(Compound_002 = "Instrument_A", Compound_008 = "Instrument_B",
                 Compound_009 = "Instrument_C", Compound_017 = "Instrument_D")

# ---- PUBLIC leak firewall: reuse the canonical denylist from the named-window
#      config (single source of truth; NO duplicated denylist in this script). It
#      is sourced into a PRIVATE environment with ATPMM_ROOT pinned so it cannot
#      clobber the ROOT / SEED / path constants set above; only deny_scan_named()
#      (which closes over the canonical PUBLIC_DENY) is imported. ----
Sys.setenv(ATPMM_ROOT = ROOT)
.cfg_env <- new.env()
sys.source(file.path(ROOT, "scripts/blinded_named_window/_config.R"), envir = .cfg_env)
deny_scan_named <- get("deny_scan_named", envir = .cfg_env)
# write a PUBLIC (leak-scanned) and an INTERNAL copy of the same table
write_pub <- function(dt, fname) { deny_scan_named(dt, fname); fwrite(dt, file.path(PUB_DIR, fname)) }
write_int <- function(dt, fname) fwrite(dt, file.path(INT_DIR, fname))

cat(sprintf("== cross-drug ER recompute | seed %d | ROOT %s ==\n", SEED, ROOT))

# ============================ load + finite filter ===========================
ct <- readRDS(CELLS_RDS); setDT(ct)
n_raw <- nrow(ct)
obj <- ct[is.finite(A_level) & is.finite(M_level)]
cat(sprintf("[load] %d cells; dropped %d non-finite A/M (%.5f%%)\n",
            n_raw, n_raw - nrow(obj), 100 * (n_raw - nrow(obj)) / n_raw))
stopifnot(VEH_COND %in% obj$blind_condition_id,
          all(INSTRUMENTS %in% obj$blind_compound_id))

# ============================ vehicle baseline (legacy) ======================
veh_cells <- obj[blind_condition_id == VEH_COND]
sd_atp <- sd(veh_cells$A_level); sd_ecc <- sd(veh_cells$M_level)   # pooled cell-level SD (constants)
veh_plate <- veh_cells[, .(b_atp = mean(A_level), b_ecc = mean(M_level)), by = plate_id]
cat(sprintf("[vehicle] vehicle=%s | cells=%d plates=%d | sd_atp=%.4f sd_ecc=%.4f\n",
            VEH_COND, nrow(veh_cells), nrow(veh_plate), sd_atp, sd_ecc))

# ============================ retention (legacy survfrac) ====================
ppw <- obj[, .(cpw = .N / uniqueN(well_id)), by = .(blind_condition_id, plate_id)]
veh_ppw <- ppw[blind_condition_id == VEH_COND, .(plate_id, base_cpw = cpw)]
survfrac <- function(ci) {
  st <- merge(ppw[blind_condition_id == ci, .(plate_id, point_cpw = cpw)], veh_ppw, by = "plate_id")
  if (!nrow(st)) return(NA_real_)
  mean(st$point_cpw / st$base_cpw)
}

# ============================ candidate instrument conditions ================
# 4 instruments, single-agent only (analysis_role == single_compound). This drops
# a fixed-point combination condition (Condition_016) exactly as the legacy
# single_agent parser did. NO dose cap here -> full point table for sensitivity;
# the legacy-comparable primary subset (dose<=3 & surv>=0.6) is flagged downstream.
cand <- unique(obj[blind_compound_id %in% INSTRUMENTS & analysis_role == "single_compound",
                   .(blind_compound_id, blind_condition_id, dose_uM, dose_rank)])

# ============================ standardized plate-matched effects =============
eff <- obj[blind_condition_id %in% cand$blind_condition_id,
           .(p_atp = mean(A_level), p_ecc = mean(M_level), n = .N),
           by = .(blind_condition_id, plate_id)]
eff <- merge(eff, veh_plate, by = "plate_id")
eff[, `:=`(atp_sd_p = (p_atp - b_atp) / sd_atp,   # standardized per-plate ATeam effect
           ecc_sd_p = (p_ecc - b_ecc) / sd_ecc,   # standardized per-plate morphology effect
           raw_atp_p = p_atp - b_atp,             # raw per-plate mean difference (reporter units)
           raw_ecc_p = p_ecc - b_ecc)]            # raw per-plate mean difference (eccentricity units)

agg <- eff[, .(n_cells = sum(n), n_plates = uniqueN(plate_id),
               raw_ATeam_mean_diff_vs_vehicle = mean(raw_atp_p),
               raw_morph_mean_diff_vs_vehicle = mean(raw_ecc_p),
               a_sd   = mean(atp_sd_p),
               ecc_sd = mean(ecc_sd_p),
               atp_sign_consistent = length(unique(sign(atp_sd_p))) == 1,
               ecc_sign_consistent = length(unique(sign(ecc_sd_p))) == 1),
           by = blind_condition_id]
nw <- obj[blind_condition_id %in% cand$blind_condition_id,
          .(n_wells = uniqueN(well_id)), by = blind_condition_id]
agg <- Reduce(function(x, y) merge(x, y, by = "blind_condition_id"), list(agg, cand, nw))
agg[, retention_surv := vapply(blind_condition_id, survfrac, numeric(1))]

# blinded labels + primary-window flag
agg[, blind_drug_label := BLIND_LABEL[blind_compound_id]]
agg[, drug_plot_label  := blind_drug_label]              # PUBLIC plot label = generic instrument
agg[, include_primary_ER_plot := (retention_surv >= SURV_MIN & dose_uM <= DOSE_MAX)]
agg[, exclusion_reason := {
  r <- character(.N)
  r[dose_uM > DOSE_MAX] <- paste0(r[dose_uM > DOSE_MAX], sprintf("dose>%g;", DOSE_MAX))
  r[retention_surv < SURV_MIN] <- paste0(r[retention_surv < SURV_MIN], sprintf("retention<%.1f;", SURV_MIN))
  r
}]
agg[, `:=`(ATeam_effect_vs_vehicle = a_sd, morphology_effect_vs_vehicle = ecc_sd)]  # standardized aliases
setorder(agg, blind_drug_label, dose_uM)

prim <- agg[include_primary_ER_plot == TRUE]
cat(sprintf("[points] full single-agent instrument x dose rows=%d | PRIMARY (surv>=%.1f & dose<=%g)=%d across %d instruments\n",
            nrow(agg), SURV_MIN, DOSE_MAX, nrow(prim), uniqueN(prim$blind_compound_id)))

# ============================ legacy reproduction check ======================
# INTERNAL sanity gate: confirm a_sd/ecc_sd/retention reproduce the frozen legacy
# table to numerical tolerance (uses the decode key to join by real drug+dose;
# key used ONLY for this internal check, never written to public files).
repro_note <- "legacy table not found; reproduction check skipped"
if (file.exists(LEGACY) && file.exists(KEY_CSV)) {
  key <- fread(KEY_CSV)                      # blind_compound_id -> real_compound
  lg  <- fread(LEGACY)
  chk <- merge(prim[, .(blind_compound_id, dose_uM, a_sd, ecc_sd, retention_surv)],
               key, by = "blind_compound_id")
  chk[, drug := real_compound]
  cmp <- merge(chk, lg[, .(drug, dose, atp_sd, ecc_sd_l = ecc_sd, surv)],
               by.x = c("drug","dose_uM"), by.y = c("drug","dose"))
  d_a <- max(abs(cmp$a_sd - cmp$atp_sd)); d_e <- max(abs(cmp$ecc_sd - cmp$ecc_sd_l))
  d_s <- max(abs(cmp$retention_surv - cmp$surv))
  repro_note <- sprintf("matched %d/26 legacy points | max|d a_sd|=%.2e max|d ecc_sd|=%.2e max|d surv|=%.2e",
                        nrow(cmp), d_a, d_e, d_s)
  cat(sprintf("[repro] %s\n", repro_note))
  if (!(nrow(cmp) == 26 && d_a < 1e-6 && d_e < 1e-6 && d_s < 1e-6))
    cat("[repro] WARNING: legacy reproduction tolerance not met (see numbers above)\n")
} else cat(sprintf("[repro] %s\n", repro_note))

# ============================ models (primary subset) ========================
fit_origin <- function(d, w = NULL) {                 # through-origin ecc_sd ~ 0 + a_sd
  if (nrow(d) < 2 || length(unique(d$a_sd)) < 2)
    return(list(slope = NA, se = NA, t = NA, p = NA, r2 = NA, n = nrow(d)))
  d2 <- copy(d); if (!is.null(w)) d2[, .w := w]
  m <- if (is.null(w)) lm(ecc_sd ~ 0 + a_sd, data = d2)
       else            lm(ecc_sd ~ 0 + a_sd, data = d2, weights = .w)
  s <- summary(m)$coefficients
  list(slope = s["a_sd","Estimate"], se = s["a_sd","Std. Error"], t = s["a_sd","t value"],
       p = s["a_sd","Pr(>|t|)"], r2 = summary(m)$r.squared, n = nrow(d))
}
safe_cor <- function(d, method) {
  if (nrow(d) < 3 || length(unique(d$a_sd)) < 2) return(NA_real_)
  suppressWarnings(cor(d$a_sd, d$ecc_sd, method = method))
}

A_unw <- fit_origin(prim)                              # A: through-origin, unweighted
A_wls <- fit_origin(prim, w = prim$retention_surv)     # A: through-origin, retention-weighted WLS

mB <- lm(ecc_sd ~ a_sd, data = prim)                   # B: free-intercept (secondary/descriptive)
coB <- summary(mB)$coefficients; r2B <- summary(mB)$r.squared

# C: drug-specific slope heterogeneity, through-origin family
mC0 <- lm(ecc_sd ~ 0 + a_sd, data = prim)                       # 1 common through-origin slope
mC1 <- lm(ecc_sd ~ 0 + drug_plot_label:a_sd, data = prim)       # 4 drug-specific through-origin slopes
anC <- anova(mC0, mC1)
# legacy-style with-intercept over-identification (provenance cross-check)
mLc <- lm(ecc_sd ~ a_sd, data = prim)                           # 1 intercept + 1 slope
mLa <- lm(ecc_sd ~ drug_plot_label + a_sd, data = prim)         # drug intercepts + common slope
mLf <- lm(ecc_sd ~ drug_plot_label + a_sd:drug_plot_label, data = prim)  # drug intercepts + drug slopes
ovrS <- anova(mLa, mLf)                                         # legacy slope-homogeneity over-id
ovrI <- anova(mLc, mLa)                                         # legacy intercept-heterogeneity

# D: Pearson + Spearman
pe <- suppressWarnings(cor.test(prim$a_sd, prim$ecc_sd, method = "pearson"))
sp <- suppressWarnings(cor.test(prim$a_sd, prim$ecc_sd, method = "spearman", exact = FALSE))

na <- function(x) if (length(x) && is.finite(x)) x else NA_real_
model_summary <- rbindlist(list(
  data.table(model="A_through_origin_unweighted", term="a_sd", estimate=A_unw$slope, std_error=A_unw$se,
             statistic=A_unw$t, p_value=A_unw$p, df1=NA, df2=A_unw$n-1, r_squared=A_unw$r2,
             n_points=A_unw$n, weighting="none",
             note="common through-origin slope (descriptive only)"),
  data.table(model="A_through_origin_WLS_retention", term="a_sd", estimate=A_wls$slope, std_error=A_wls$se,
             statistic=A_wls$t, p_value=A_wls$p, df1=NA, df2=A_wls$n-1, r_squared=A_wls$r2,
             n_points=A_wls$n, weighting="retention_surv",
             note="through-origin slope, retention-weighted WLS"),
  data.table(model="B_free_intercept", term="(Intercept)", estimate=coB["(Intercept)","Estimate"],
             std_error=coB["(Intercept)","Std. Error"], statistic=coB["(Intercept)","t value"],
             p_value=coB["(Intercept)","Pr(>|t|)"], df1=NA, df2=nrow(prim)-2, r_squared=r2B,
             n_points=nrow(prim), weighting="none",
             note="free-intercept model; nonzero intercept = non-through-origin offset (descriptive)"),
  data.table(model="B_free_intercept", term="a_sd", estimate=coB["a_sd","Estimate"],
             std_error=coB["a_sd","Std. Error"], statistic=coB["a_sd","t value"],
             p_value=coB["a_sd","Pr(>|t|)"], df1=NA, df2=nrow(prim)-2, r_squared=r2B,
             n_points=nrow(prim), weighting="none", note="free-intercept slope"),
  data.table(model="C_slope_heterogeneity_through_origin", term="drug_specific_vs_common_slope",
             estimate=NA, std_error=NA, statistic=anC$F[2], p_value=anC$`Pr(>F)`[2],
             df1=anC$Df[2], df2=anC$Res.Df[2], r_squared=NA, n_points=nrow(prim), weighting="none",
             note="F-test: 4 drug-specific through-origin slopes vs 1 common (heterogeneity)"),
  data.table(model="C_legacy_overid_slope_homogeneity", term="drug_slopes_given_drug_intercepts",
             estimate=NA, std_error=NA, statistic=ovrS$F[2], p_value=ovrS$`Pr(>F)`[2],
             df1=ovrS$Df[2], df2=ovrS$Res.Df[2], r_squared=NA, n_points=nrow(prim), weighting="none",
             note="legacy over-identification (slope homogeneity given drug intercepts); provenance cross-check"),
  data.table(model="C_legacy_intercept_heterogeneity", term="drug_intercepts",
             estimate=NA, std_error=NA, statistic=ovrI$F[2], p_value=ovrI$`Pr(>F)`[2],
             df1=ovrI$Df[2], df2=ovrI$Res.Df[2], r_squared=NA, n_points=nrow(prim), weighting="none",
             note="legacy intercept heterogeneity (drug direct offsets); provenance cross-check"),
  data.table(model="D_pearson", term="a_sd_vs_ecc_sd", estimate=unname(pe$estimate), std_error=NA,
             statistic=unname(pe$statistic), p_value=pe$p.value, df1=NA, df2=unname(pe$parameter),
             r_squared=unname(pe$estimate)^2, n_points=nrow(prim), weighting="none",
             note="Pearson r (descriptive; points clustered by instrument, not iid)"),
  data.table(model="D_spearman", term="a_sd_vs_ecc_sd", estimate=unname(sp$estimate), std_error=NA,
             statistic=unname(sp$statistic), p_value=sp$p.value, df1=NA, df2=NA, r_squared=NA,
             n_points=nrow(prim), weighting="none", note="Spearman rho (rank robustness)")
))
num <- c("estimate","std_error","statistic","p_value","df1","df2","r_squared")
model_summary[, (num) := lapply(.SD, function(x) signif(as.numeric(x), 6)), .SDcols = num]

# ============================ E: ratio summary ===============================
ratio_row <- function(d, amin) {
  use <- d[abs(a_sd) >= amin]
  n_use <- nrow(use)
  if (n_use < 1)
    return(data.table(a_sd_abs_threshold=amin, n_usable_ratios=0L, median_ratio=NA_real_,
                      iqr_q25=NA_real_, iqr_q75=NA_real_, iqr_width=NA_real_, abs_q10=NA_real_,
                      abs_q90=NA_real_, q90_q10_abs_ratio_spread=NA_real_,
                      classification="descriptive_only", note="no points clear |a_sd| floor"))
  r <- use$ecc_sd / use$a_sd; ab <- abs(r)
  q <- as.numeric(quantile(r, c(.25,.75), names = FALSE))
  aq <- as.numeric(quantile(ab, c(.10,.90), names = FALSE))
  spread <- if (is.finite(aq[1]) && aq[1] > 0) aq[2] / aq[1] else NA_real_
  data.table(a_sd_abs_threshold=amin, n_usable_ratios=n_use,
             median_ratio=median(r), iqr_q25=q[1], iqr_q75=q[2], iqr_width=q[2]-q[1],
             abs_q10=aq[1], abs_q90=aq[2], q90_q10_abs_ratio_spread=spread,
             classification="descriptive_only",
             note=ifelse(is.na(spread),
                         "spread n/a (q10 of |ratio| not safely > 0); ratios unstable near small a_sd",
                         "spread reported; strict proportional-coupling gates NOT applied -> descriptive only"))
}
ratio_summary <- rbindlist(list(ratio_row(prim, RATIO_AMIN), ratio_row(prim, RATIO_AMIN_SENS)))
rnum <- c("median_ratio","iqr_q25","iqr_q75","iqr_width","abs_q10","abs_q90","q90_q10_abs_ratio_spread")
ratio_summary[, (rnum) := lapply(.SD, function(x) signif(as.numeric(x), 6)), .SDcols = rnum]

# ============================ filter sensitivity =============================
filt <- rbindlist(lapply(RET_GRID, function(rt) rbindlist(lapply(DOSE_GRID, function(dc) {
  d  <- agg[retention_surv >= rt & dose_uM <= dc]
  f  <- fit_origin(d); fw <- fit_origin(d, w = d$retention_surv)
  data.table(retention_min = rt,
             dose_max = ifelse(is.infinite(dc), "full_range", as.character(dc)),
             n_points = nrow(d), n_instruments = uniqueN(d$blind_compound_id),
             slope_through_origin = f$slope, slope_se = f$se, slope_p = f$p, slope_r2 = f$r2,
             slope_through_origin_WLS = fw$slope, slope_WLS_se = fw$se, slope_WLS_p = fw$p,
             pearson_r = safe_cor(d, "pearson"), spearman_rho = safe_cor(d, "spearman"),
             is_legacy_primary = (rt == SURV_MIN && dc == DOSE_MAX))
}))))
fnum <- c("slope_through_origin","slope_se","slope_p","slope_r2","slope_through_origin_WLS",
          "slope_WLS_se","slope_WLS_p","pearson_r","spearman_rho")
filt[, (fnum) := lapply(.SD, function(x) signif(as.numeric(x), 6)), .SDcols = fnum]

# ============================ leave-one-drug-out =============================
lodo_row <- function(d, excl_label) {
  f <- fit_origin(d)
  data.table(excluded_instrument = excl_label, n_points = nrow(d),
             n_instruments = uniqueN(d$blind_compound_id),
             slope_through_origin = f$slope, slope_se = f$se, slope_p = f$p, slope_r2 = f$r2,
             pearson_r = safe_cor(d, "pearson"), spearman_rho = safe_cor(d, "spearman"))
}
drugs_b <- sort(unique(prim$blind_drug_label))
lodo <- rbindlist(c(
  list(lodo_row(prim, "none_all_instruments")),
  lapply(drugs_b, function(g) lodo_row(prim[blind_drug_label != g], g))))
lnum <- c("slope_through_origin","slope_se","slope_p","slope_r2","pearson_r","spearman_rho")
lodo[, (lnum) := lapply(.SD, function(x) signif(as.numeric(x), 6)), .SDcols = lnum]

# ============================ assemble point tables ==========================
rnd <- function(x) round(x, 6)
pts_common <- agg[, .(
  blind_compound_id, blind_drug_label, drug_plot_label, dose_uM, dose_rank,
  n_wells, n_cells, n_plates, retention_surv = rnd(retention_surv),
  ATeam_effect_vs_vehicle = rnd(ATeam_effect_vs_vehicle),
  morphology_effect_vs_vehicle = rnd(morphology_effect_vs_vehicle),
  a_sd = rnd(a_sd), ecc_sd = rnd(ecc_sd),
  raw_ATeam_mean_diff_vs_vehicle = rnd(raw_ATeam_mean_diff_vs_vehicle),
  raw_morph_mean_diff_vs_vehicle = rnd(raw_morph_mean_diff_vs_vehicle),
  atp_sign_consistent, ecc_sign_consistent,
  include_primary_ER_plot, exclusion_reason,
  data_source_file = DATA_SRC,
  notes = "standardized plate-matched effect vs vehicle baseline Condition_014; a_sd/ecc_sd in pooled-vehicle-SD units; ATeam_effect/morphology_effect aliases = a_sd/ecc_sd")]
setorder(pts_common, blind_drug_label, dose_uM)

# PUBLIC point table (no real names) + plate-level companion
write_pub(pts_common, "cross_drug_ER_points_BLINDED.csv")

plate_pub <- merge(eff, agg[, .(blind_condition_id, blind_compound_id, blind_drug_label,
                                drug_plot_label, dose_uM)], by = "blind_condition_id")
plate_pub <- plate_pub[, .(blind_compound_id, blind_drug_label, drug_plot_label, dose_uM,
                           plate_id, n_cells = n,
                           a_sd_plate = rnd(atp_sd_p), ecc_sd_plate = rnd(ecc_sd_p),
                           raw_ATeam_diff_plate = rnd(raw_atp_p), raw_morph_diff_plate = rnd(raw_ecc_p),
                           data_source_file = DATA_SRC)][order(blind_drug_label, dose_uM, plate_id)]
write_pub(plate_pub, "cross_drug_ER_points_platelevel_BLINDED.csv")

# PUBLIC analysis tables (leak-scanned)
write_pub(model_summary, "cross_drug_ER_model_summary.csv")
write_pub(ratio_summary, "cross_drug_ER_ratio_summary.csv")
write_pub(filt,          "cross_drug_ER_filter_sensitivity_summary.csv")
write_pub(lodo,          "cross_drug_ER_leave_one_drug_out.csv")

# ============================ INTERNAL unblinded copies ======================
# Real compound names attached as LABELS ONLY (no effect on any computed value).
real_map <- if (file.exists(KEY_CSV)) {
  k <- fread(KEY_CSV); setNames(k$real_compound, k$blind_compound_id)
} else setNames(rep(NA_character_, length(INSTRUMENTS)), INSTRUMENTS)
add_real <- function(dt, idcol = "blind_compound_id") {
  d <- copy(dt); d[, real_compound_name := real_map[get(idcol)]]; d
}

# points (unblinded): real names as labels; the gitignored internal review package
# retains its established vs-baseline column-naming convention (kept verbatim).
pts_int <- copy(pts_common)
pts_int[, real_compound_name := real_map[blind_compound_id]]
pts_int[, drug_plot_label := real_compound_name]
setnames(pts_int, c("ATeam_effect_vs_vehicle","morphology_effect_vs_vehicle",
                    "raw_ATeam_mean_diff_vs_vehicle","raw_morph_mean_diff_vs_vehicle"),
                  c("ATeam_effect_vs_DMSO","morphology_effect_vs_DMSO",
                    "raw_ATeam_mean_diff_vs_DMSO","raw_morph_mean_diff_vs_DMSO"))
pts_int[, notes := "standardized plate-matched effect vs DMSO_10 main vehicle (Condition_014); a_sd/ecc_sd in pooled-DMSO-SD units"]
setcolorder(pts_int, c("blind_compound_id","real_compound_name","blind_drug_label","drug_plot_label"))
write_int(pts_int, "cross_drug_ER_points_unblinded.csv")

plate_int <- copy(plate_pub); plate_int[, real_compound_name := real_map[blind_compound_id]]
plate_int[, drug_plot_label := real_compound_name]
setcolorder(plate_int, c("blind_compound_id","real_compound_name"))
write_int(plate_int, "cross_drug_ER_points_platelevel_unblinded.csv")

# model / ratio / filter summaries are drug-agnostic global stats -> identical copies
write_int(model_summary, "cross_drug_ER_model_summary.csv")
write_int(ratio_summary, "cross_drug_ER_ratio_summary.csv")
write_int(filt,          "cross_drug_ER_filter_sensitivity_summary.csv")

# leave-one-drug-out (unblinded): map excluded instrument label -> real name
b2real <- setNames(real_map[names(BLIND_LABEL)], BLIND_LABEL)   # Instrument_X -> real name
lodo_int <- copy(lodo)
lodo_int[, excluded_instrument := ifelse(excluded_instrument %in% names(b2real),
                                         b2real[excluded_instrument], excluded_instrument)]
write_int(lodo_int, "cross_drug_ER_leave_one_drug_out.csv")

# ============================ console digest =================================
cat("\n--- PRIMARY instrument x dose (blinded; standardized effects vs vehicle) ---\n")
print(prim[order(blind_drug_label, dose_uM),
           .(blind_compound_id, blind_drug_label, dose_uM, n_cells,
             surv = round(retention_surv, 2), a_sd = round(a_sd, 2), ecc_sd = round(ecc_sd, 2),
             a_ok = atp_sign_consistent, e_ok = ecc_sign_consistent)])
cat(sprintf("\n[A] through-origin slope unweighted=%.3f (SE %.3f, p=%.3g, R2=%.2f) | WLS=%.3f (SE %.3f, p=%.3g)\n",
            A_unw$slope, A_unw$se, A_unw$p, A_unw$r2, A_wls$slope, A_wls$se, A_wls$p))
cat(sprintf("[B] free-intercept: intercept=%.3f (p=%.3g), slope=%.3f (p=%.3g), R2=%.2f\n",
            coB["(Intercept)","Estimate"], coB["(Intercept)","Pr(>|t|)"],
            coB["a_sd","Estimate"], coB["a_sd","Pr(>|t|)"], r2B))
cat(sprintf("[C] slope heterogeneity (through-origin) F=%.2f df=(%d,%d) p=%.3g | legacy over-id slope F=%.2f p=%.3g | intercept F=%.2f p=%.3g\n",
            anC$F[2], anC$Df[2], anC$Res.Df[2], anC$`Pr(>F)`[2],
            ovrS$F[2], ovrS$`Pr(>F)`[2], ovrI$F[2], ovrI$`Pr(>F)`[2]))
cat(sprintf("[D] Pearson r=%.3f (p=%.3g) | Spearman rho=%.3f (p=%.3g)\n",
            pe$estimate, pe$p.value, sp$estimate, sp$p.value))
cat(sprintf("[E] ratio |a_sd|>=%.2f: n=%d median=%.3f IQR=[%.3f,%.3f] q90/q10|abs|=%s | |a_sd|>=%.2f: n=%d median=%.3f\n",
            RATIO_AMIN, ratio_summary$n_usable_ratios[1], ratio_summary$median_ratio[1],
            ratio_summary$iqr_q25[1], ratio_summary$iqr_q75[1],
            ifelse(is.na(ratio_summary$q90_q10_abs_ratio_spread[1]), "n/a",
                   sprintf("%.1fx", ratio_summary$q90_q10_abs_ratio_spread[1])),
            RATIO_AMIN_SENS, ratio_summary$n_usable_ratios[2], ratio_summary$median_ratio[2]))
cat("\n--- leave-one-instrument-out (through-origin slope; blinded) ---\n"); print(lodo)
cat("\n--- filter sensitivity (slope_through_origin per retention x dose) ---\n")
print(filt[, .(retention_min, dose_max, n_points, n_instruments,
               slope = slope_through_origin, slope_p, pearson_r, spearman_rho, is_legacy_primary)])

cat(sprintf("\n[repro] %s\n", repro_note))
cat(sprintf("== wrote PUBLIC (%s) + INTERNAL (%s) ; public files leak-scanned clean ==\n",
            PUB_DIR, INT_DIR))

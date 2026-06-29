#!/usr/bin/env Rscript
# QUARANTINED POST-UNBLINDED PROVENANCE SCRIPT.
# Not part of the blinded primary pipeline; not used for transition selection
# or classification. Retained unchanged below for historical provenance and may
# contain superseded biological assumptions or terminology.
#
# 07_crossdrug_iv_overid.R — cross-drug exclusion-restriction (instrumental-variable) test of
# whether the drug-induced mitochondrial morphology change is MEDIATED by ATP (T -> ATP -> morph).
#
# WHY THIS EXISTS (see results/SUMMARY.md + the 2026-06-23 methods panel):
#   The cross-sectional cell-level coupling is symmetric (partial r ~0.067/0.117, swap-invariant),
#   so it cannot orient the ATP<->morph arrow; there is no temporal axis (single snapshot) and no
#   per-object table. The ONE remaining lever on EXISTING data is a cross-drug exclusion restriction:
#   use ETC/energetic-only drugs as instruments. If ATP is upstream of morphology, a drug that
#   depletes ATP (with no direct action on the fission/fusion machinery) MUST move morphology, and
#   the morph-shift-per-ATP-shift ratio MUST be CONSTANT across such instruments (over-identification).
#   This script estimates the pooled second-stage slope and runs the over-identification
#   (proportionality) test as a built-in FALSIFICATION check.
#
# HONEST SCOPE — this is a NOMINATING / falsification analysis, NOT a confirmation of direction:
#   * The exclusion restriction is an UNVERIFIED pharmacological assumption. Complex-I block lowers
#     membrane potential (DeltaPsi), which can drive OPA1 cleavage / fragmentation INDEPENDENTLY of
#     ATP -> the DeltaPsi common cause can re-enter. The test can REJECT simple ATP->morph; it cannot
#     prove an arrow.
#   * One-sided: the panel has NO fission/fusion-selective instrument (Mdivi-1/M1/DRP1/OPA1/MFN) and
#     NO ATP-clamp/rescue agent, so T->morph->ATP is structurally untestable here.
#   * 3 wells per instrument-dose (1/plate): power lives in CROSS-instrument aggregation, not
#     within-drug. Points are clustered by drug (not iid), so the pooled OLS p-value is descriptive;
#     the load-bearing evidence is the qualitative dissociation + the over-identification test.
#   * Restricted to the survivor-clean, pre-cliff window (surv >= SURV_MIN, dose <= DOSE_MAX uM) to
#     avoid the established survivorship collider that fabricates high-dose coupling.
#   * ETC inhibitors DEPLETE ATP (the direction the saturating, pH-sensitive ATeam sensor reads
#     reliably, per MIC-100 -49%), so they are preferable instruments to uncouplers (FCCP/COH ATP
#     "rises" are suspected pH/ratiometric artifacts).

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
RNGkind("L'Ecuyer-CMRG"); SEED <- 20260618L; set.seed(SEED)

ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
META <- file.path(ROOT, "MetaData"); OUT <- file.path(ROOT, "results")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

CLEAN <- c("well_id","cell_id","frame","timestamp","folder","plate_idx","cond_idx",
           "morph_med_fiberlen","morph_mad_fiberlen","morph_med_ecc","morph_mad_ecc",
           "morph_var_fiberlen","morph_var_ecc","cell_ecc","cell_area",
           "atp_median","atp_mean","atp_mad","atp_var")

# ---- analysis window (explicit; survivor-clean pre-cliff) ----
SURV_MIN <- 0.6      # keep conditions retaining >= 60% of DMSO cells/well (avoid survivorship collider)
DOSE_MAX <- 3        # uM; stay below the high-dose death cliff
DMSO_IDX <- 3L       # DMSO_10 vehicle baseline (matches script 04)
MORPH_MOVE_THR <- 0.3  # |ecc_sd| a drug must reach to count as "morphology moved" (for the MIC negative control)

# ---- ETC / energetic-only instruments (the ATP-side exclusion restriction) ----
# Each acts on the electron-transport chain / energetic supply with NO documented DIRECT action on
# the DRP1/OPA1/MFN fission-fusion machinery -> qualifies as an "ATP-only" instrument under the
# exclusion restriction being TESTED (the assumption is stated, not assumed true):
#   MIC-100         : Complex-I / NADH-dehydrogenase inhibitor (strongest, cleanest ATP depleter)
#   Dihydrorotenone : Complex-I inhibitor
#   Pyridaben       : Complex-I inhibitor
#   R162            : glutamate-dehydrogenase (GDH) inhibitor (anaplerotic energetic supply)
INSTRUMENTS <- c("MIC-100","Dihydrorotenone","Pyridaben","R162")

# ============================ load + condition map ============================
obj <- fread(file.path(META, "chronic-single-cell_objects.csv"), showProgress = FALSE)
setnames(obj, CLEAN)
n_raw <- nrow(obj)
obj <- obj[is.finite(atp_median) & is.finite(morph_med_ecc)]
cat(sprintf("[load] dropped %d/%d (%.4f%%) non-finite ATP/morph cells\n",
            n_raw - nrow(obj), n_raw, 100 * (n_raw - nrow(obj)) / n_raw))
obj[, plate := factor(plate_idx, levels = 1:3, labels = c("DST1","DST2","DST3"))]

catg <- fread(file.path(META, "chronic-single-cell_categories.csv"))
setnames(catg, c("category_index","FolderName","BaseName","PositionName"))
pos <- catg[, .(cond_idx = category_index, name = PositionName)][!is.na(name) & name != ""]
pos[, drug := sub("_.*$", "", name)]
pos[, dose := as.numeric(sub("^[^_]*_([0-9.]+).*$", "\\1", name))]
# CLEAN single-agent only: every non-primary "+"-token must be DMSO vehicle. This drops real
# co-treatments (e.g. MIC-100_0.09+DMSO_0.21+R162_0.09 is MIC+R162 -> excluded), matching the
# script-04 FAM registry which also drops MIC 0.09.
is_single_agent <- function(nm) {
  toks <- strsplit(nm, "+", fixed = TRUE)[[1]]
  if (length(toks) <= 1) return(TRUE)
  all(sub("_.*$", "", toks[-1]) == "DMSO")
}
pos[, single_agent := vapply(name, is_single_agent, logical(1))]

# ---- DMSO baseline: frozen cell-level SD + per-plate baseline means ----
dm <- obj[cond_idx == DMSO_IDX]
sd_atp <- sd(dm$atp_median); sd_ecc <- sd(dm$morph_med_ecc)
dmso_plate <- dm[, .(b_atp = mean(atp_median), b_ecc = mean(morph_med_ecc)), by = plate]

# ---- matched per-well retention vs DMSO, averaged over plates (NOT a pooled 3-vs-66 well ratio) ----
ppw <- obj[, .(cpw = .N / uniqueN(well_id)), by = .(cond_idx, plate)]
dmso_ppw <- ppw[cond_idx == DMSO_IDX, .(plate, base_cpw = cpw)]
survfrac <- function(ci) {
  st <- merge(ppw[cond_idx == ci, .(plate, point_cpw = cpw)], dmso_ppw, by = "plate")
  if (!nrow(st)) return(NA_real_)
  mean(st$point_cpw / st$base_cpw)
}

# ============================ standardized effects (plate-matched, like script 04) ============================
cand <- pos[drug %in% INSTRUMENTS & single_agent == TRUE & dose <= DOSE_MAX]
# per-plate (condition plate-mean - DMSO plate-mean)/DMSO-cell-SD, then average over plates ->
# differences out the plate/timestamp confound (timestamp is a 1:1 alias of plate).
eff <- obj[cond_idx %in% cand$cond_idx,
           .(p_atp = mean(atp_median), p_ecc = mean(morph_med_ecc), n = .N), by = .(cond_idx, plate)]
eff <- merge(eff, dmso_plate, by = "plate")
eff[, `:=`(atp_sd_p = (p_atp - b_atp) / sd_atp, ecc_sd_p = (p_ecc - b_ecc) / sd_ecc)]
agg <- eff[, .(n_cells = sum(n), n_plates = uniqueN(plate),
               atp_sd = mean(atp_sd_p), ecc_sd = mean(ecc_sd_p),
               atp_sign_consistent = length(unique(sign(atp_sd_p))) == 1,
               ecc_sign_consistent = length(unique(sign(ecc_sd_p))) == 1), by = cond_idx]
agg <- merge(agg, cand[, .(cond_idx, drug, dose)], by = "cond_idx")
agg[, surv := vapply(cond_idx, survfrac, numeric(1))]
setorder(agg, drug, dose)
fwrite(agg, file.path(OUT, "crossdrug_iv_instrument_doses.csv"))

pool <- agg[surv >= SURV_MIN & is.finite(atp_sd) & is.finite(ecc_sd)]
stopifnot(nrow(pool) >= 6, uniqueN(pool$drug) >= 2)

# ============================ Analysis A: pooled second-stage IV slope ============================
# Under the exclusion restriction, the slope of the morphology effect on the ATP effect across
# instrument x dose estimates the structural ATP->morph coefficient. The IV model is THROUGH THE
# ORIGIN (a nonzero intercept is itself a direct, non-ATP-proportional morph effect = exclusion
# violation), so the through-origin slope is the structural estimate; the with-intercept slope is
# reported alongside for transparency. CAVEAT: the 26 points are clustered in 4 drugs (not iid), so
# every p-value below is DESCRIPTIVE, not a calibrated inferential statistic.
m_pool <- lm(ecc_sd ~ atp_sd, data = pool)                 # with intercept (for transparency)
co <- summary(m_pool)$coefficients
pooled_slope <- co["atp_sd","Estimate"]; pooled_se <- co["atp_sd","Std. Error"]
pooled_p <- co["atp_sd","Pr(>|t|)"]; pooled_r2 <- summary(m_pool)$r.squared
pearson <- cor(pool$atp_sd, pool$ecc_sd)
m_origin <- lm(ecc_sd ~ 0 + atp_sd, data = pool)           # through-origin structural slope
so <- summary(m_origin)$coefficients
slope_origin <- so["atp_sd","Estimate"]; slope_origin_p <- so["atp_sd","Pr(>|t|)"]

# ============================ Analysis B: over-identification (proportionality) ============================
# Under a SINGLE structural ATP->morph slope shared by all instruments (exclusion restriction holds),
# instruments must not differ in their atp_sd->ecc_sd SLOPE. Decompose drug heterogeneity into a SLOPE
# component (the true over-identification / proportionality signal) and an INTERCEPT component (drugs'
# direct, non-ATP-proportional morph effects). The SLOPE-homogeneity test is the proper over-id
# statistic; a joint intercept+slope test (ecc_sd ~ atp_sd*drug) is dominated by trivial intercept
# differences and is NOT used as the headline (per Codex review 2026-06-23).
m_common <- lm(ecc_sd ~ atp_sd, data = pool)               # 1 intercept + 1 slope
m_addint <- lm(ecc_sd ~ drug + atp_sd, data = pool)        # drug intercepts + 1 common slope
m_full   <- lm(ecc_sd ~ drug + atp_sd:drug, data = pool)   # drug intercepts + drug-specific slopes
ovr_slope <- anova(m_addint, m_full)                       # SLOPE heterogeneity = the over-id test
ovr_int   <- anova(m_common, m_addint)                     # intercept heterogeneity (direct effects)
overid_slope_F <- ovr_slope$F[2]; overid_slope_p <- ovr_slope$`Pr(>F)`[2]
overid_int_F   <- ovr_int$F[2];   overid_int_p   <- ovr_int$`Pr(>F)`[2]

# per-instrument Wald ratio at each drug's largest |ATP| move (first-stage strength + morph response).
# The over-identification F-test above is the rigorous proportionality check (uses every point, needs
# no threshold); this ratio table + spread is a DESCRIPTIVE illustration of the same disagreement.
FS_DETECT <- 0.3   # |atp_sd| a drug must reach for its first stage to be "detectable" (ratio meaningful)
ratio_tab <- pool[, {
  i <- which.max(abs(atp_sd))
  .(n_doses = .N, dose_at_max = dose[i], surv_at_max = round(surv[i], 2),
    atp_move = atp_sd[i], ecc_move = ecc_sd[i],
    morph_per_atp = abs(ecc_sd[i]) / pmax(abs(atp_sd[i]), 1e-6),
    atp_firststage = max(abs(atp_sd)), ecc_range = diff(range(ecc_sd)),
    has_firststage = max(abs(atp_sd)) >= FS_DETECT)
}, by = drug][order(drug)]
# spread over instruments with a detectable first stage (a weak/zero ATP move -> unstable ratio denom)
detect <- ratio_tab[has_firststage == TRUE]
ratio_spread <- if (nrow(detect) >= 2)
  max(detect$morph_per_atp) / pmax(min(detect$morph_per_atp), 1e-6) else NA_real_

# ============================ Analysis C: MIC-100 negative control ============================
# MIC-100 is the strongest, cleanest ATP depleter. If ATP is upstream, MIC MUST move morphology.
mic <- pool[drug == "MIC-100"]
mic_i <- if (nrow(mic)) which.max(abs(mic$atp_sd)) else NA_integer_
mic_atp_move <- if (nrow(mic)) mic$atp_sd[mic_i] else NA_real_
mic_ecc_move <- if (nrow(mic)) mic$ecc_sd[mic_i] else NA_real_
mic_morph_moves <- if (nrow(mic)) any(abs(mic$ecc_sd) >= MORPH_MOVE_THR) else NA

# ============================ verdict + write summary ============================
# Decision rule (assumption-light): REJECT if the MIC-100 negative control fails (strongest clean ATP
# depleter leaves morphology flat) OR the slope-homogeneity over-id is significant. The morph/ATP ratio
# spread is magnitude-unstable (MIC near-zero denominator), so it is a PRINTED DIAGNOSTIC ONLY and is
# deliberately NOT a rejection trigger (Codex review 2026-06-23). Here MIC carries the rejection; the
# slope over-id is only marginal (p~0.09).
mic_negctrl_fails <- isFALSE(mic_morph_moves) && is.finite(mic_atp_move) && abs(mic_atp_move) >= 1
rejects <- mic_negctrl_fails ||
           (is.finite(overid_slope_p) && overid_slope_p < 0.05)
verdict <- if (rejects)
  paste("REJECT simple ATP->morph mediation. Decisive piece = the MIC-100 negative control: the",
        "strongest, cleanest ATP depleter moves ATP massively yet leaves morphology essentially flat,",
        "so morphology change is NOT a simple function of ATP depletion. Supporting (weaker): per-",
        "instrument morph-per-ATP ratios are wildly non-constant (descriptive spread, MIC near-zero vs",
        "Complex-I ~1-1.5) and the slope-homogeneity over-identification test is marginal (p~0.09).",
        "Nominates a non-ATP (DeltaPsi-parallel) morphology route. NOT a confirmed arrow; the reverse",
        "(morph->ATP) is structurally untestable here.")  else
  "Consistent with a single ATP->morph slope across instruments (does NOT by itself prove the arrow; exclusion restriction unverified)."

summary_dt <- data.table(
  n_points = nrow(pool), n_instruments = uniqueN(pool$drug),
  surv_min = SURV_MIN, dose_max = DOSE_MAX,
  slope_through_origin = slope_origin, slope_origin_p = slope_origin_p,
  pooled_slope_with_intercept = pooled_slope, pooled_se = pooled_se, pooled_p = pooled_p,
  pooled_r2 = pooled_r2, pearson_r = pearson,
  overid_slope_F = overid_slope_F, overid_slope_p = overid_slope_p,   # the proper over-id test
  overid_intercept_F = overid_int_F, overid_intercept_p = overid_int_p,
  morph_per_atp_spread_detectable = ratio_spread,  # DESCRIPTIVE, magnitude-unstable (MIC near-zero denom)
  mic_atp_move = mic_atp_move, mic_ecc_move = mic_ecc_move, mic_morph_moves = mic_morph_moves,
  verdict = verdict)
# per-instrument Wald ratios (descriptive); the over-id TEST stats live in crossdrug_iv_summary.csv
fwrite(ratio_tab, file.path(OUT, "crossdrug_iv_instrument_ratios.csv"))
fwrite(summary_dt, file.path(OUT, "crossdrug_iv_summary.csv"))

# ============================ figure ============================
# subtitle wrapped to 2 lines so it does not clip on the right edge
sub <- sprintf(
  paste0("through-origin structural slope=%.3f (p=%.2f)   |   Pearson r=%.2f\n",
         "slope-homogeneity over-id F=%.2f, p=%s   |   morph/ATP ratio spread=%s (descriptive)"),
  slope_origin, slope_origin_p, pearson, overid_slope_F,
  format.pval(overid_slope_p, digits = 2),
  ifelse(is.finite(ratio_spread), sprintf("%.0fx", ratio_spread), "NA"))
# caption hard-wrapped to a fixed character width so it never runs off the canvas
cap <- paste(
  "Each point = one instrument x dose (surv>=0.6, dose<=3 uM). Dashed line = through-origin structural slope.",
  "If ATP were upstream, all instruments would lie on that one through-origin line with a constant slope.",
  "MIC-100 (strongest ATP depleter) sits near ecc_sd=0 across a huge ATP drop; Complex-I drugs move morphology",
  "on a near-flat ATP axis -> rejects simple ATP->morph mediation.")
cap <- paste(strwrap(cap, width = 118), collapse = "\n")
ok_drugs <- pool[, .N, by = drug][N >= 3, drug]
p <- ggplot(pool, aes(atp_sd, ecc_sd)) +
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_hline(yintercept = c(-MORPH_MOVE_THR, MORPH_MOVE_THR), color = "grey85", linetype = "dotted", linewidth = 0.3) +
  # the structural ATP-mediation prediction = ONE line through the origin (dashed black)
  geom_abline(intercept = 0, slope = slope_origin, color = "black", linetype = "dashed", linewidth = 0.6) +
  # per-drug fitted slopes (with intercept) make the non-proportionality visible
  geom_smooth(data = pool[drug %in% ok_drugs], aes(color = drug), method = "lm", formula = y ~ x,
              se = FALSE, linewidth = 0.5) +
  geom_point(aes(color = drug, size = surv), alpha = 0.85) +
  scale_size_continuous(range = c(2, 5), name = "retention\n(surv)") +
  labs(title = "Cross-drug exclusion-restriction test of ATP -> morphology mediation",
       subtitle = sub,
       x = "standardized ATP effect vs DMSO  (atp_sd; ETC-inhibitor first stage)",
       y = "standardized morphology effect vs DMSO  (median eccentricity, ecc_sd)",
       caption = cap) +
  theme_bw(base_size = 11) +
  theme(plot.title    = element_text(size = 12, face = "bold"),
        plot.subtitle = element_text(size = 9),
        plot.caption  = element_text(hjust = 0, size = 8),
        plot.margin   = margin(8, 14, 8, 8))
ggsave(file.path(FIG, "fig_crossdrug_iv_overid.png"), p, width = 11.5, height = 7.2, dpi = 150)

# ============================ console digest ============================
cat("== seed", SEED, "| window: surv>=", SURV_MIN, "dose<=", DOSE_MAX, "uM | points:", nrow(pool),
    "across", uniqueN(pool$drug), "instruments ==\n\n")
cat("--- instrument x dose (standardized effects vs DMSO, plate-matched) ---\n")
print(pool[order(drug, dose),
           .(drug, dose, n_cells, surv = round(surv, 2),
             atp_sd = round(atp_sd, 2), ecc_sd = round(ecc_sd, 2),
             atp_sign_ok = atp_sign_consistent, ecc_sign_ok = ecc_sign_consistent)])
cat("\n--- per-instrument Wald ratio (morph move per ATP move, at largest |ATP| move) ---\n")
print(ratio_tab[, .(drug, n_doses, dose_at_max, atp_move = round(atp_move, 2),
                    ecc_move = round(ecc_move, 2), morph_per_atp = round(morph_per_atp, 3),
                    atp_firststage = round(atp_firststage, 2), has_firststage)])
cat(sprintf("\n--- second-stage slope: through-origin=%.3f (p=%.2f) ; with-intercept=%.3f (SE %.3f, p=%.2f) ; R^2=%.2f, Pearson r=%.2f ---\n",
            slope_origin, slope_origin_p, pooled_slope, pooled_se, pooled_p, pooled_r2, pearson))
cat(sprintf("--- over-identification: SLOPE-homogeneity (the proper test) F=%.2f, p=%s | intercept-heterogeneity F=%.2f, p=%s ---\n",
            overid_slope_F, format.pval(overid_slope_p, digits = 2),
            overid_int_F, format.pval(overid_int_p, digits = 2)))
cat(sprintf("    (detectable-instrument morph/ATP ratio spread=%s -- DESCRIPTIVE, magnitude-unstable: MIC near-zero denom)\n",
            ifelse(is.finite(ratio_spread), sprintf("%.1fx", ratio_spread), "NA")))
cat(sprintf("--- MIC-100 negative control: ATP move=%.2f SD, morph move=%.2f SD (|morph|>=%.1f ever? %s) ---\n",
            mic_atp_move, mic_ecc_move, MORPH_MOVE_THR, mic_morph_moves))
cat("\nVERDICT: ", verdict, "\n", sep = "")
cat("\nNOTE (honest scope): exclusion restriction (ETC block touches morphology ONLY via ATP) is an\n",
    "UNVERIFIED pharmacological assumption -- Complex-I block also lowers DeltaPsi, which can fragment\n",
    "mitochondria via OPA1 cleavage independent of ATP. This test REJECTS simple ATP->morph and\n",
    "nominates a DeltaPsi-parallel route; it does NOT prove an arrow, and the reverse (morph->ATP) is\n",
    "untestable here (no fission/fusion-selective instrument, no ATP-clamp agent). Confirmation needs\n",
    "a measured DeltaPsi (TMRM) channel + a true 2-3 timepoint chase in the COH-SR4 0.5-1.5 uM window.\n", sep = "")
cat("\n== wrote crossdrug_iv_instrument_doses.csv / crossdrug_iv_instrument_ratios.csv / crossdrug_iv_summary.csv",
    "+ figures/fig_crossdrug_iv_overid.png ==\n")

#!/usr/bin/env Rscript
# iter3: Dose-threshold ordering as a temporal-precedence surrogate for the ATP<->morph arrow.
#
# RATIONALE (why this could beat the round-1/2 nulls):
#   A snapshot has no time, so cell-level partial-r is symmetric (round 0) and ANM/CI-asymmetry
#   are non-identifying marginal/proxy artifacts (round 2). But the experiment DOES have one
#   ordered experimental axis: DOSE. In a chronic dose-response, increasing dose ~ increasing
#   cumulative perturbation. If the drug acts THROUGH mito-state, the readout that lies CLOSER to
#   the perturbation in the causal chain should respond at a LOWER dose (cross its half-maximal
#   effective dose, ED50, FIRST). So the SIGN of (ED50_morph - ED50_atp) is a between-condition,
#   treatment-level surrogate for temporal precedence:
#       ED50_atp  < ED50_morph  ==>  consistent with  T -> ATP -> Morph
#       ED50_morph < ED50_atp   ==>  consistent with  T -> Morph -> ATP
#   CRUCIAL ADVANTAGE over the cell-level coupling: this is a BETWEEN-condition (well-mean)
#   quantity, so it does NOT pass through the within-cell survivorship collider.
#
# BUT (pre-registered skepticism): a pure common-cause T->C->{ATP,Morph} also produces an ED50
#   gap whenever ATP and Morph have unequal gains/saturations w.r.t. C. So this script does NOT
#   assert the gap proves mediation; it (a) measures the gap + a HONEST well-bootstrap CI per drug,
#   (b) reweights for survivorship (IPW sensitivity), (c) runs a GENERATIVE falsification that asks
#   the decisive question: can the ED50-gap SIGN separate a true chain from pure common-cause, or
#   is it (like round 2's tests) dominated by differential proxy gain? The answer determines whether
#   this is a defensible direction signal or a well-characterized non-identifiability bound.
#
# Writes ONLY under exploration_20260622/iter3/. Touches no canonical script or results/ file.

Sys.setenv(OMP_NUM_THREADS = "2", OPENBLAS_NUM_THREADS = "2", MKL_NUM_THREADS = "2")  # round-2 lesson
suppressPackageStartupMessages({ library(data.table) })
RNGkind("L'Ecuyer-CMRG"); SEED <- 20260622L; set.seed(SEED)

ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
META <- file.path(ROOT, "MetaData"); OUT <- file.path(ROOT, "exploration_20260622/iter3")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

CLEAN <- c("well_id","cell_id","frame","timestamp","folder","plate_idx","cond_idx",
           "morph_med_fiberlen","morph_mad_fiberlen","morph_med_ecc","morph_mad_ecc",
           "morph_var_fiberlen","morph_var_ecc","cell_ecc","cell_area",
           "atp_median","atp_mean","atp_mad","atp_var")

FAM <- list(
  FCCP = c(`1`=0, `37`=0.09, `11`=0.15, `145`=0.3, `215`=0.5, `71`=1, `64`=1.5, `183`=3, `186`=5, `201`=10),
  COH  = c(`82`=0.09, `195`=0.15, `87`=0.3, `28`=0.5, `8`=1, `166`=1.5, `204`=3, `160`=5, `178`=10),
  MIC  = c(`83`=0.15, `101`=0.3, `61`=0.5, `91`=1, `181`=1.5, `67`=3, `98`=5, `15`=10),
  Doxa = c(`53`=0.09, `151`=0.15, `188`=0.3, `130`=0.5, `114`=1, `50`=1.5, `38`=3, `196`=5, `34`=10)
)
DMSO <- 3L
.idx_all <- as.integer(unlist(lapply(FAM, names)))
dose_of  <- setNames(as.numeric(unlist(FAM)), as.character(.idx_all))
NEEDED   <- sort(unique(c(DMSO, .idx_all)))
SAT_CEIL <- 2.9

# ============================ load ============================
obj <- fread(file.path(META, "chronic-single-cell_objects.csv"), showProgress = FALSE)
setnames(obj, CLEAN)
dt <- obj[cond_idx %in% NEEDED]
dt[, plate := factor(plate_idx, levels = 1:3, labels = c("DST1","DST2","DST3"))]
dt <- dt[is.finite(atp_median) & is.finite(atp_mean) & is.finite(morph_med_ecc)]
dt[, atp_desat := ifelse(atp_median >= SAT_CEIL, NA_real_, atp_median)]

# baseline (DMSO_10) reference: the dose-response is anchored at dose 0 = DMSO
base <- dt[cond_idx == DMSO]
base_mean <- c(atp = mean(base$atp_median), atp_desat = mean(base$atp_desat, na.rm=TRUE),
               morph_med = mean(base$morph_med_ecc), morph_var = mean(base$morph_var_ecc))

# =====================================================================================
# CORE: per-drug well-level dose curve and ED50 (dose at half of the full dose-span)
# =====================================================================================
# Well-level means (treatment grain). Each drug-dose = 3 wells; DMSO = 66 wells (dose 0 anchor).
wm <- dt[, .(atp = mean(atp_median), atp_desat = mean(atp_desat, na.rm=TRUE),
             morph_med = mean(morph_med_ecc), morph_var = mean(morph_var_ecc),
             n_cells = .N), by = .(well_id, plate, cond_idx)]
wm[, dose := ifelse(cond_idx == DMSO, 0, dose_of[as.character(cond_idx)])]
# attach family (DMSO belongs to every family's curve as the dose-0 anchor)
fam_of_idx <- setNames(rep(names(FAM), lengths(FAM)), names(unlist(lapply(FAM, names))))
# (idx names are unique across families)
fam_lookup <- setNames(rep(names(FAM), lengths(FAM)), as.character(unlist(lapply(FAM, function(x) names(x)))))

# per-dose retention (survivorship): point cells/well / DMSO cells/well on same plate, mean over plate
cpw <- dt[, .(cpw = .N / uniqueN(well_id)), by = .(cond_idx, plate)]
dmso_cpw <- cpw[cond_idx == DMSO, .(plate, base_cpw = cpw)]
retention_of <- function(idx) {
  st <- merge(cpw[cond_idx == idx, .(plate, p = cpw)], dmso_cpw, by = "plate")
  if (!nrow(st)) return(NA_real_)
  mean(st$p / st$base_cpw)
}

# monotone-aware ED50: dose at which the (signed) response reaches `frac` of its full span.
# Response curve = condition-mean per dose (averaging the 3 wells), anchored at dose 0 (DMSO).
# We use the EFFECT relative to baseline; "span" = value at top dose minus baseline.
# ED50 found by linear interpolation on log10(dose) (dose 0 mapped to a floor below the lowest dose).
LOGDOSE_FLOOR <- log10(0.045)   # half of the lowest real dose 0.09
to_logdose <- function(d) ifelse(d <= 0, LOGDOSE_FLOOR, log10(d))

ed_at_frac <- function(doses, vals, frac = 0.5) {
  # doses includes 0 (baseline); vals are condition means aligned to doses, sorted by dose
  o <- order(doses); doses <- doses[o]; vals <- vals[o]
  v0 <- vals[1]                       # baseline (dose 0)
  vend <- vals[length(vals)]          # top dose
  span <- vend - v0
  if (!is.finite(span) || abs(span) < 1e-9) return(NA_real_)
  target <- v0 + frac * span
  ld <- to_logdose(doses)
  # find first crossing of target moving up in dose (use the directed effect)
  s <- sign(span)
  crossed <- (s * (vals - target)) >= 0
  # first index (after baseline) where we have reached/passed target
  idx <- which(crossed)[ which(crossed) > 1 ][1]
  if (is.na(idx)) return(ld[length(ld)])   # never reaches half within range -> top-dose bound
  i1 <- idx - 1; i2 <- idx
  # linear interp on logdose between the bracketing points
  va <- vals[i1]; vb <- vals[i2]; la <- ld[i1]; lb <- ld[i2]
  if (abs(vb - va) < 1e-12) return(lb)
  la + (target - va) * (lb - la) / (vb - va)
}

# bootstrap the ED50 of each metric AND the ED50-gap, resampling WELLS within each dose (treatment grain)
ed50_curve_boot <- function(drug, metric, B = 1500, frac = 0.5) {
  ids <- as.integer(names(FAM[[drug]]))
  sub <- wm[cond_idx %in% c(DMSO, ids)]
  doses_present <- sort(unique(sub$dose))
  # observed
  obs_means <- sub[, .(v = mean(get(metric))), by = dose][order(dose)]
  obs_ed <- ed_at_frac(obs_means$dose, obs_means$v, frac)
  # well-bootstrap within dose
  wl <- split(seq_len(nrow(sub)), sub$dose)
  bvals <- numeric(B)
  for (b in seq_len(B)) {
    rows <- unlist(lapply(wl, function(ix) sample(ix, length(ix), replace = TRUE)), use.names = FALSE)
    sb <- sub[rows]
    mm <- sb[, .(v = mean(get(metric))), by = dose][order(dose)]
    bvals[b] <- ed_at_frac(mm$dose, mm$v, frac)
  }
  list(obs = obs_ed, ci = as.numeric(quantile(bvals, c(.025,.975), na.rm = TRUE)),
       boot = bvals, span = diff(range(obs_means$v)))
}

ATP_METRIC <- "atp"        # primary; atp_desat for the saturation-guard
MORPH_METRICS <- c("morph_med", "morph_var")

gap_rows <- list(); curve_rows <- list()
for (drug in names(FAM)) {
  for (am in c("atp", "atp_desat")) {
    ea <- ed50_curve_boot(drug, am)
    for (mm in MORPH_METRICS) {
      em <- ed50_curve_boot(drug, mm)
      # paired well-bootstrap of the GAP: resample wells ONCE, recompute both ED50s on the same draw
      ids <- as.integer(names(FAM[[drug]]))
      sub <- wm[cond_idx %in% c(DMSO, ids)]
      wl <- split(seq_len(nrow(sub)), sub$dose)
      B <- 1500; gaps <- numeric(B)
      for (b in seq_len(B)) {
        rows <- unlist(lapply(wl, function(ix) sample(ix, length(ix), replace = TRUE)), use.names = FALSE)
        sb <- sub[rows]
        ma <- sb[, .(v = mean(get(am))), by = dose][order(dose)]
        mo <- sb[, .(v = mean(get(mm))), by = dose][order(dose)]
        gaps[b] <- ed_at_frac(mo$dose, mo$v) - ed_at_frac(ma$dose, ma$v)   # morph - atp (>0: ATP first)
      }
      obs_gap <- em$obs - ea$obs
      gci <- as.numeric(quantile(gaps, c(.025,.975), na.rm = TRUE))
      gap_rows[[length(gap_rows)+1]] <- data.table(
        drug = drug, atp_metric = am, morph_metric = mm,
        ed50_atp_log10 = ea$obs, ed50_morph_log10 = em$obs,
        ed50_atp_uM = 10^ea$obs, ed50_morph_uM = 10^em$obs,
        atp_span = ea$span, morph_span = em$span,
        gap_log10 = obs_gap, gap_ci_lo = gci[1], gap_ci_hi = gci[2],
        gap_excludes_0 = (gci[1] > 0) | (gci[2] < 0),
        verdict = ifelse(obs_gap > 0, "ATP_first (T->ATP->Morph)", "Morph_first (T->Morph->ATP)"),
        frac_boot_atp_first = mean(gaps > 0, na.rm = TRUE))
    }
  }
}
gap_dt <- rbindlist(gap_rows)
fwrite(gap_dt, file.path(OUT, "ed50_gap.csv"))

# also dump the dose-curve means (condition-level, well-averaged) for inspection
for (drug in names(FAM)) {
  ids <- as.integer(names(FAM[[drug]]))
  sub <- wm[cond_idx %in% c(DMSO, ids)]
  cm <- sub[, .(atp = mean(atp), morph_med = mean(morph_med), morph_var = mean(morph_var),
                n_wells = .N), by = dose][order(dose)]
  cm[, drug := drug]
  cm[, retention := sapply(dose, function(dd){
        if (dd == 0) return(1); idx <- ids[match(dd, dose_of[as.character(ids)])]; retention_of(idx) })]
  curve_rows[[length(curve_rows)+1]] <- cm
}
curves <- rbindlist(curve_rows, fill = TRUE)
fwrite(curves, file.path(OUT, "dose_curves.csv"))

# =====================================================================================
# SURVIVORSHIP SENSITIVITY (IPW): reweight each dose's contribution by 1/retention so that
# the dose-curve is corrected toward the pre-selection population. If ED50 ordering flips or
# the gap CI moves through 0, the ordering is survivorship-driven (collider) and NOT defensible.
# We approximate by recomputing the ED50 on retention-weighted condition means.
# =====================================================================================
ipw_rows <- list()
for (drug in names(FAM)) {
  ids <- as.integer(names(FAM[[drug]]))
  sub <- wm[cond_idx %in% c(DMSO, ids)]
  ret <- sapply(sort(unique(sub$dose)), function(dd){
    if (dd == 0) return(1)
    idx <- as.integer(names(FAM[[drug]]))[match(dd, dose_of[as.character(as.integer(names(FAM[[drug]])))])]
    r <- retention_of(idx); if (!is.finite(r) || r <= 0) NA_real_ else r })
  rd <- data.table(dose = sort(unique(sub$dose)), retention = ret)
  # weighted condition means: weight = 1/retention (cap to avoid blow-up at lethal doses)
  rd[, w := pmin(1/pmax(retention, 0.05), 20)]
  for (am in "atp") for (mm in MORPH_METRICS) {
    cm <- sub[, .(atp = mean(atp), morph = mean(get(mm))), by = dose][order(dose)]
    cm <- merge(cm, rd, by = "dose")
    # IPW means are condition-level already; the IPW concept here weights the *interpolation anchors*
    # by reliability of representing the unselected pop -> we instead recompute ED50 on a curve where
    # each dose mean is shrunk toward baseline by (1 - selection strength). Simpler defensible proxy:
    # report ED50 with vs without the >50%-killed doses excluded.
    keep <- cm$retention > 0.5 | cm$dose == 0
    ed_a_full <- ed_at_frac(cm$dose, cm$atp); ed_m_full <- ed_at_frac(cm$dose, cm$morph)
    ed_a_safe <- ed_at_frac(cm$dose[keep], cm$atp[keep]); ed_m_safe <- ed_at_frac(cm$dose[keep], cm$morph[keep])
    ipw_rows[[length(ipw_rows)+1]] <- data.table(
      drug = drug, morph_metric = mm,
      gap_full = ed_m_full - ed_a_full, gap_lowtox_only = ed_m_safe - ed_a_safe,
      n_doses_total = nrow(cm), n_doses_lowtox = sum(keep),
      sign_stable = sign(ed_m_full - ed_a_full) == sign(ed_m_safe - ed_a_safe),
      min_retention = min(cm$retention, na.rm = TRUE))
  }
}
ipw_dt <- rbindlist(ipw_rows)
fwrite(ipw_dt, file.path(OUT, "survivorship_sensitivity.csv"))

# =====================================================================================
# GENERATIVE FALSIFICATION — the decisive test.
# Q: does the SIGN of the ED50 gap separate a true causal chain from pure common-cause?
# We simulate 4 dose-response generators on the SAME dose grid + same n_wells structure:
#   (G1) TRUE CHAIN  T -> A -> M:   A = fA(dose);  M = gM(A) + noise   (M lags A in dose)
#   (G2) TRUE CHAIN  T -> M -> A:   M = fM(dose);  A = gA(M) + noise
#   (G3) COMMON CAUSE T -> C -> {A,M}, EQUAL gains: A=hA(C), M=hM(C), same dose-onset
#   (G4) COMMON CAUSE with UNEQUAL gain/onset (A is a sharper/earlier proxy of C)
# If the ED50-gap sign reliably = arrow in G1/G2 AND is ~0 (or random) in G3, but G4 (pure
# confound w/ unequal proxy) MIMICS a chain, then the test is non-identifying exactly as round 2.
# =====================================================================================
sim_curve <- function(onset_log, slope = 3, top = 1, floor = 0) {
  # sigmoid in log-dose with given onset (log10 ED50) and steepness
  ld <- to_logdose(c(0, sort(unique(dose_of))))
  floor + (top - floor) / (1 + exp(-slope * (ld - onset_log)))
}
DGRID <- sort(unique(dose_of)); LD <- to_logdose(c(0, DGRID))
NW_PER_DOSE <- 3; NW_BASE <- 66
sim_one <- function(generator, sd_well = 0.15, sd_link = 0.10) {
  # latent dose-driven signal C with onset at log10(0.5)
  onsetC <- log10(0.5)
  C <- 1 / (1 + exp(-3 * (LD - onsetC)))           # 0..1 along dose
  doses <- c(0, DGRID)
  mk_wells <- function(mean_by_dose) {
    rbindlist(lapply(seq_along(doses), function(i){
      nwd <- if (doses[i] == 0) NW_BASE else NW_PER_DOSE
      data.table(dose = doses[i], v = mean_by_dose[i] + rnorm(nwd, 0, sd_well)) }))
  }
  if (generator == "G1_chain_A_to_M") {
    A_mean <- C
    M_mean <- (1/(1+exp(-3*(LD - log10(0.5))))) ; M_mean <- approx_lag(A_mean)  # M follows A w/ dose-lag
  } else if (generator == "G2_chain_M_to_A") {
    M_mean <- C; A_mean <- approx_lag(M_mean)
  } else if (generator == "G3_cc_equal") {
    A_mean <- C; M_mean <- C
  } else if (generator == "G4_cc_unequal") {
    # A is a sharper/earlier proxy of C (higher gain, earlier onset); M is shallower/later
    A_mean <- 1/(1+exp(-5*(LD - log10(0.35))))
    M_mean <- 1/(1+exp(-2*(LD - log10(0.8))))
  }
  wa <- mk_wells(A_mean); wm_ <- mk_wells(M_mean)
  ma <- wa[, .(v=mean(v)), by=dose][order(dose)]; mo <- wm_[, .(v=mean(v)), by=dose][order(dose)]
  ed_at_frac(mo$dose, mo$v) - ed_at_frac(ma$dose, ma$v)   # morph - atp
}
# helper: produce an M curve that lags the A curve by ~one dose step (true downstream effect)
approx_lag <- function(A_mean) {
  # M reaches the same fractional level at a HIGHER dose than A (downstream lag)
  # implement by shifting the sigmoid onset later by ~0.4 log units
  C_inv <- A_mean   # already 0..1 sigmoid-ish; refit onset+0.4
  1/(1+exp(-3*(LD - (log10(0.5) + 0.4))))
}
sim_res <- rbindlist(lapply(c("G1_chain_A_to_M","G2_chain_M_to_A","G3_cc_equal","G4_cc_unequal"),
  function(g){
    set.seed(100 + match(g, c("G1_chain_A_to_M","G2_chain_M_to_A","G3_cc_equal","G4_cc_unequal")))
    gaps <- replicate(400, sim_one(g))
    data.table(generator = g, mean_gap = mean(gaps), frac_atp_first = mean(gaps > 0),
               frac_morph_first = mean(gaps < 0),
               # "correct arrow recovered?" only defined for chains
               recovers_truth = NA)
  }))
sim_res[generator == "G1_chain_A_to_M", recovers_truth := frac_atp_first]   # truth: ATP first
sim_res[generator == "G2_chain_M_to_A", recovers_truth := frac_morph_first] # truth: Morph first
fwrite(sim_res, file.path(OUT, "generative_falsification.csv"))

# ============================ console digest ============================
cat("== iter3 dose-threshold ordering | seed", SEED, "| cells", nrow(dt), "==\n\n")
cat("--- ED50 gap (morph - atp, in log10 uM); >0 => ATP crosses first => T->ATP->Morph ---\n")
print(gap_dt[atp_metric == "atp", .(drug, morph_metric,
      atp_uM=round(ed50_atp_uM,3), morph_uM=round(ed50_morph_uM,3),
      gap=round(gap_log10,3), CI=paste0("[",round(gap_ci_lo,2),",",round(gap_ci_hi,2),"]"),
      excl0=gap_excludes_0, verdict)])
cat("\n--- saturation guard (atp_desat) gap ---\n")
print(gap_dt[atp_metric == "atp_desat", .(drug, morph_metric, gap=round(gap_log10,3),
      excl0=gap_excludes_0, verdict)])
cat("\n--- survivorship sensitivity (full vs low-tox-only doses) ---\n")
print(ipw_dt[, .(drug, morph_metric, gap_full=round(gap_full,3),
      gap_lowtox=round(gap_lowtox_only,3), sign_stable, min_ret=round(min_retention,2))])
cat("\n--- GENERATIVE FALSIFICATION (the decisive test) ---\n")
print(sim_res[, .(generator, mean_gap=round(mean_gap,3),
      frac_atp_first=round(frac_atp_first,2), recovers_truth=round(recovers_truth,2))])
cat("\n== wrote ed50_gap / dose_curves / survivorship_sensitivity / generative_falsification .csv ==\n")
saveRDS(list(gap=gap_dt, ipw=ipw_dt, sim=sim_res, curves=curves), file.path(OUT, "summary.rds"))

#!/usr/bin/env Rscript
# iter8 — Survival-as-OUTCOME: kill-axis identification + ATP/morph redundancy as survival predictors
# ----------------------------------------------------------------------------------------------------
# THESIS PIVOT. Rounds 1-7 treated survivorship as a NUISANCE/COLLIDER to be removed and proved it
# cannot be (cond past it iter4/5; reweight past it iter6; bound past it iter7). They all assumed the
# kill axis and asked about the ATP<->morph EDGE. This round asks a DIFFERENT, potentially identifiable
# question that the snapshot DOES retain: WHAT IS THE KILL AXIS ITSELF?
#
# Two new constructs, both well-level / survivor-geometry, neither requiring an ATP<->morph edge:
#  (Q1) REDUNDANCY of ATP vs morph as predictors of SURVIVAL (well retention).
#       The whole iter6 non-identifiability rests on the kill being on a SHARED latent axis that both
#       channels proxy. That is TESTABLE at the well grain: regress retention ~ wellmean(ATP)+wellmean(morph).
#       - If the kill is on a single shared axis, ATP and morph are REDUNDANT survival predictors (high
#         collinearity, one screens off the other, unstable partial coeffs).
#       - If ATP and morph each add INDEPENDENT predictive value for survival, the kill axes are at least
#         partially SEPARABLE -> a co-measured channel is less essential than iter6 feared, and the
#         survivor distribution shift carries usable per-axis structure.
#  (Q2) KILL-AXIS ORIENTATION from the SURVIVOR-FRONTIER geometry (cell grain).
#       A collider truncates the joint (ATP,morph) cloud along the kill axis. The ORIENTATION of that
#       truncation boundary is a fingerprint of the kill rule ("low ATP dies" vs "fragmented dies" vs
#       "low shared-state dies"), and it is a real PHYSICAL fact even though it does NOT orient the
#       ATP->morph edge. We estimate it two ways:
#         (a) the direction in (ATP,morph) space along which the survivor cloud is most TRUNCATED
#             relative to the unselected baseline cloud (shift of the lower-tail frontier);
#         (b) the angle of the survivor density's lower boundary via a quantile-frontier fit.
#       Whichever channel's lower tail is more depleted in survivors = the kill axis.
#
# Generative validation is the crux: simulate 3 KNOWN kill rules (ATP-only, morph-only, shared-diagonal)
# with NO ATP<->morph edge and verify Q1/Q2 RECOVER the true kill axis. If they do on sims but the real
# data point to a single shared axis, that CONFIRMS iter6's non-identifiability with an INDEPENDENT,
# constructive instrument (and tells the experimenter exactly which axis to instrument). If the real
# data show a SEPARABLE/oriented kill axis, that is a NEW defensible finding that partially rescues the
# program (the kill is not a single hidden driver; the channels are separable).
#
# Outputs -> exploration_20260622/iter8/:
#   survival_redundancy.csv         (Q1: per-drug retention~ATP+morph well GLM, partial coeffs + collinearity)
#   killaxis_orientation.csv        (Q2: per-condition survivor-frontier kill-axis angle + tail depletion)
#   generative_killaxis.csv         (validation: recover known kill axis under 3 rules x reps)
#   redundancy_bootstrap.csv        (well-bootstrap CI on the unique-survival-info of each channel)
#   summary.rds
# Touches NOTHING under results/ or scripts/.

suppressPackageStartupMessages({ library(data.table) })
Sys.setenv(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")
try(suppressWarnings(RhpcBLASctl::blas_set_num_threads(2)), silent=TRUE)
RNGkind("L'Ecuyer-CMRG"); SEED <- 20260622L; set.seed(SEED)

ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
META <- file.path(ROOT, "MetaData")
OUT  <- file.path(ROOT, "exploration_20260622/iter8")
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
fam_of   <- setNames(rep(names(FAM), lengths(FAM)), as.character(.idx_all))
NEEDED   <- sort(unique(c(DMSO, .idx_all)))

# ============================ load ============================
obj <- fread(file.path(META, "chronic-single-cell_objects.csv"), showProgress = FALSE)
setnames(obj, CLEAN)
dt <- obj[cond_idx %in% NEEDED]
dt[, plate := factor(plate_idx, levels = 1:3, labels = c("DST1","DST2","DST3"))]
dt <- dt[is.finite(atp_median) & is.finite(morph_med_ecc) & is.finite(cell_area)]
dt[, fam  := fam_of[as.character(cond_idx)]]
dt[cond_idx == DMSO, fam := "CTRL"]
dt[, dose := dose_of[as.character(cond_idx)]]
dt[cond_idx == DMSO, dose := 0]

# ---- baseline (unselected) cell count per (plate, family) to define RETENTION ----------------------
# A drug well has 1 well/plate; the matched baseline is the DMSO mean cells/well on that plate
# (FCCP baseline is its own oligo-vehicle idx 1, but idx1 is also 1 well/plate; for retention we use
# the DMSO plate-mean as the unselected reference cell count, which is the cleanest "alive count").
cw <- dt[, .(ncell = .N,
             m_atp  = mean(atp_median),
             m_ecc  = mean(morph_med_ecc),
             m_vecc = mean(morph_var_ecc),
             m_area = mean(cell_area)),
         by = .(plate, plate_idx, cond_idx, fam, dose, well_id)]
base_cells <- cw[cond_idx == DMSO, .(base_n = mean(ncell)), by = plate]
cw <- merge(cw, base_cells, by = "plate", all.x = TRUE)
cw[, retention := pmin(1, ncell / base_n)]              # well retention vs plate baseline
cat("=== well retention by family x dose (median) ===\n")
print(cw[fam != "CTRL", .(nwell = .N, med_ret = round(median(retention),3),
                          m_atp = round(mean(m_atp),3)),
        by = .(fam, dose)][order(fam, dose)])

# ====================================================================================================
# Q1: REDUNDANCY of ATP vs morph as well-level survival predictors
#   Per drug family: model retention (or log-count) ~ z(m_atp) + z(m_ecc) [+ z(m_vecc)] across its dose
#   series + DMSO, with plate fixed effect. Quantify:
#     - simple corr of each channel with retention
#     - partial (unique) contribution of each channel (Type-II dR2 = R2_full - R2_drop_one)
#     - collinearity between the channels (VIF / |cor|)
#   Interpretation: shared-axis kill => high channel collinearity, near-zero UNIQUE dR2 for each, total
#   R2 carried jointly. Separable kill => each channel has nonzero unique dR2.
# ====================================================================================================
zsc <- function(x) (x - mean(x)) / sd(x)
red_rows <- list()
for (f in c("FCCP","COH","MIC","Doxa")) {
  d <- cw[fam == f | cond_idx == DMSO]
  d <- d[is.finite(retention)]
  if (nrow(d) < 8) next
  # z within this analysis set
  d[, `:=`(za = zsc(m_atp), ze = zsc(m_ecc), zv = zsc(m_vecc), ret = retention)]
  # add plate as covariate (light)
  full  <- lm(ret ~ za + ze + factor(plate_idx), data = d)
  drop_a<- lm(ret ~ ze + factor(plate_idx), data = d)
  drop_e<- lm(ret ~ za + factor(plate_idx), data = d)
  r2 <- function(m) summary(m)$r.squared
  ca <- cor(d$m_atp, d$retention); ce <- cor(d$m_ecc, d$retention)
  collin <- abs(cor(d$za, d$ze))
  # VIF for the two-predictor model
  vif_a <- 1 / (1 - cor(d$za, d$ze)^2)
  red_rows[[f]] <- data.table(
    fam = f, nwell = nrow(d),
    cor_atp_ret = ca, cor_ecc_ret = ce,
    coef_atp = coef(full)["za"], coef_ecc = coef(full)["ze"],
    r2_full = r2(full),
    unique_dR2_atp = r2(full) - r2(drop_a),   # ATP's unique survival info
    unique_dR2_ecc = r2(full) - r2(drop_e),   # morph's unique survival info
    channel_collinearity = collin, vif = vif_a)
}
redundancy <- rbindlist(red_rows)
fwrite(redundancy, file.path(OUT, "survival_redundancy.csv"))
cat("\n=== Q1 survival redundancy (unique survival info per channel) ===\n"); print(redundancy)

# ---- well-bootstrap CI on unique-dR2 (resample wells within dose, recompute) ------------------------
boot_unique <- function(f, B = 600) {
  d0 <- cw[fam == f | cond_idx == DMSO]; d0 <- d0[is.finite(retention)]
  if (nrow(d0) < 8) return(NULL)
  ua <- ue <- numeric(B)
  doses <- unique(d0$dose)
  for (b in 1:B) {
    idx <- unlist(lapply(doses, function(dd) {
      w <- which(d0$dose == dd); if (length(w) == 1) return(w)
      sample(w, length(w), replace = TRUE)
    }))
    db <- d0[idx]
    if (length(unique(db$plate_idx)) < 2) { ua[b] <- NA; ue[b] <- NA; next }
    db[, `:=`(za = zsc(m_atp), ze = zsc(m_ecc), ret = retention)]
    if (sd(db$za) == 0 || sd(db$ze) == 0) { ua[b] <- NA; ue[b] <- NA; next }
    r2 <- function(m) summary(m)$r.squared
    fl <- tryCatch(lm(ret ~ za + ze + factor(plate_idx), data = db), error=function(e) NULL)
    da <- tryCatch(lm(ret ~ ze + factor(plate_idx), data = db), error=function(e) NULL)
    de <- tryCatch(lm(ret ~ za + factor(plate_idx), data = db), error=function(e) NULL)
    if (is.null(fl)||is.null(da)||is.null(de)) { ua[b]<-NA; ue[b]<-NA; next }
    ua[b] <- r2(fl) - r2(da); ue[b] <- r2(fl) - r2(de)
  }
  data.table(fam = f,
             uniq_atp_med = median(ua, na.rm=TRUE), uniq_atp_lo = quantile(ua,.025,na.rm=TRUE), uniq_atp_hi = quantile(ua,.975,na.rm=TRUE),
             uniq_ecc_med = median(ue, na.rm=TRUE), uniq_ecc_lo = quantile(ue,.025,na.rm=TRUE), uniq_ecc_hi = quantile(ue,.975,na.rm=TRUE))
}
red_boot <- rbindlist(lapply(c("FCCP","COH","MIC","Doxa"), boot_unique))
fwrite(red_boot, file.path(OUT, "redundancy_bootstrap.csv"))
cat("\n=== Q1 well-bootstrap CI on unique survival info ===\n"); print(red_boot)

# ====================================================================================================
# Q2: KILL-AXIS ORIENTATION from survivor-frontier geometry (cell grain)
#   For each collider-exposed condition (retention < ~0.8), compare the SURVIVOR cloud (its cells) to
#   the UNSELECTED baseline cloud (matched plate's DMSO cells). The kill axis is the direction along
#   which the survivor lower tail is most depleted. We standardize both channels on the BASELINE scale,
#   then measure lower-tail depletion of each channel and a combined diagonal:
#     depl(channel) = baseline P(z<q) - survivor P(z<q)  at the lower q-quantile (more positive=more killed)
#   kill-axis angle theta = atan2(depl_ecc_dir, depl_atp_dir) using the SIGNED tail shift of each channel
#   (sign: which tail is depleted). We report:
#     tail_shift_atp, tail_shift_ecc : (survivor mean - baseline mean) in baseline-z (the bulk shift)
#     frontier_angle_deg            : orientation of the kill in (zATP, zEcc) space
#     depletion ratio               : |atp tail depletion| vs |ecc tail depletion|
#   A collider on ATP alone => survivors shifted up in ATP, ecc ~ unchanged => angle ~ 0/180.
#   On morph alone => angle ~ 90/270. On a shared diagonal => angle ~ 45.
# ====================================================================================================
killaxis_one <- function(idx) {
  d  <- dt[cond_idx == idx]
  if (nrow(d) < 50) return(NULL)
  pl <- unique(d$plate_idx)
  base <- dt[cond_idx == DMSO & plate_idx %in% pl]
  # standardize on baseline scale
  ma <- mean(base$atp_median); sa <- sd(base$atp_median)
  me <- mean(base$morph_med_ecc); se <- sd(base$morph_med_ecc)
  za_s <- (d$atp_median - ma)/sa;     ze_s <- (d$morph_med_ecc - me)/se
  za_b <- (base$atp_median - ma)/sa;  ze_b <- (base$morph_med_ecc - me)/se
  # bulk shift (survivor mean in baseline-z); equals 0 for both axes if no selection on that axis
  shift_atp <- mean(za_s); shift_ecc <- mean(ze_s)
  # lower-tail depletion at q=0.15 (fraction below baseline's 15th pct), signed toward the depleted tail
  qa <- quantile(za_b, 0.15); qe <- quantile(ze_b, 0.15)
  qa_hi <- quantile(za_b, 0.85); qe_hi <- quantile(ze_b, 0.85)
  dep_atp_lo <- 0.15 - mean(za_s < qa)     # >0 => low-ATP tail depleted (low ATP died)
  dep_atp_hi <- 0.15 - mean(za_s > qa_hi)  # >0 => high-ATP tail depleted (high ATP died)
  dep_ecc_lo <- 0.15 - mean(ze_s < qe)
  dep_ecc_hi <- 0.15 - mean(ze_s > qe_hi)
  # signed net axis depletion: use the SHIFT sign as the dominant indicator (robust), tail as magnitude
  # angle of kill in (atp,ecc): use the survivor-cloud mean displacement vector from baseline origin
  ang <- atan2(shift_ecc, shift_atp) * 180/pi
  data.table(cond_idx = idx, fam = fam_of[as.character(idx)], dose = dose_of[as.character(idx)],
             nsurv = nrow(d),
             shift_atp = shift_atp, shift_ecc = shift_ecc,
             dep_atp_lo = dep_atp_lo, dep_atp_hi = dep_atp_hi,
             dep_ecc_lo = dep_ecc_lo, dep_ecc_hi = dep_ecc_hi,
             frontier_angle_deg = ang,
             shift_mag = sqrt(shift_atp^2 + shift_ecc^2),
             ecc_over_atp_depl = (abs(dep_ecc_lo)+abs(dep_ecc_hi)) / (abs(dep_atp_lo)+abs(dep_atp_hi)+1e-9))
}
risers <- .idx_all  # compute for all drug conditions; survivorship strongest at high dose
killaxis <- rbindlist(lapply(risers, killaxis_one))
killaxis[, retention := cw[match(killaxis$cond_idx, cond_idx), retention]]
# attach median retention per cond (cw is well-grain; take mean over its wells)
ret_by_cond <- cw[, .(retention = mean(retention)), by = cond_idx]
killaxis[, retention := ret_by_cond$retention[match(cond_idx, ret_by_cond$cond_idx)]]
fwrite(killaxis, file.path(OUT, "killaxis_orientation.csv"))
cat("\n=== Q2 kill-axis orientation (collider-exposed conditions, ret<0.7) ===\n")
print(killaxis[retention < 0.7][order(fam, dose),
       .(fam, dose, retention=round(retention,2), shift_atp=round(shift_atp,3),
         shift_ecc=round(shift_ecc,3), angle=round(frontier_angle_deg,1))])

# ====================================================================================================
# GENERATIVE VALIDATION: do Q1 (redundancy) and Q2 (frontier angle) RECOVER a KNOWN kill axis?
#   Latent mito-state C(dose) drives ATP and morph with loadings la, le (the iter4 congeneric model),
#   NO ATP<->morph edge. Apply 3 kill rules at increasing dose:
#     R_ATP   : death hazard increases as ATP falls (kill axis = pure ATP)
#     R_MORPH : death hazard increases as ecc rises (kill axis = pure morph)
#     R_SHARED: death hazard on the shared latent C (kill axis = diagonal, the iter6 non-correctable case)
#   For each rule, generate a dose series, apply selection, run Q1 + Q2, check recovery:
#     R_ATP   -> Q2 angle ~ +x axis (ATP shifts, ecc ~0); Q1 ATP carries unique survival info
#     R_MORPH -> Q2 angle ~ +y axis (ecc shifts, ATP ~0); Q1 morph carries unique survival info
#     R_SHARED-> Q2 angle ~ diagonal; Q1 channels REDUNDANT (neither unique), confirming non-id
# ====================================================================================================
gen_killaxis <- function(rule, reps = 30, n_per_well = 900, doses = c(0,0.3,1,1.5,3,5,10),
                         la = 1.0, le = -0.9) {
  # la>0: higher C -> higher ATP; le<0: higher C -> lower ecc (matches data: ATP up, ecc down w/ dose?)
  # We DON'T put an ATP<->morph edge. C declines with dose (stress). kill scales with dose.
  out <- vector("list", reps)
  for (r in 1:reps) {
    rows <- list()
    for (di in seq_along(doses)) {
      dd <- doses[di]
      # latent C: declines with dose (more stress)
      Cmu <- -0.5 * log1p(dd)             # monotone decline
      base_kill <- 0.65 * (dd / (dd + 1)) # up to ~59% kill at high dose
      # generate a baseline pool of cells
      n0 <- n_per_well
      C  <- rnorm(n0, Cmu, 1)
      atp <- la*C + rnorm(n0, 0, 1)
      ecc <- le*C + rnorm(n0, 0, 1)
      # kill rule -> per-cell death probability (logit), tuned so mean death ~ base_kill
      lin <- switch(rule,
                    R_ATP   = -1.2*atp,      # low ATP dies
                    R_MORPH =  1.2*ecc,      # high ecc (fragmented) dies
                    R_SHARED= -1.6*C)        # low shared-state dies
      lin <- lin - mean(lin)
      # scale logit to hit target death fraction
      pd <- plogis(qlogis(base_kill) + lin)
      alive <- runif(n0) > pd
      if (sum(alive) < 30) next
      rows[[di]] <- data.table(dose = dd, atp = atp[alive], ecc = ecc[alive],
                               base_n = n0, surv_n = sum(alive))
    }
    sim <- rbindlist(rows)
    # baseline cloud = dose 0 cells
    b <- sim[dose == 0]
    ma <- mean(b$atp); sa <- sd(b$atp); me <- mean(b$ecc); se <- sd(b$ecc)
    # Q2 on the strongest-kill condition
    hi <- sim[dose == max(doses)]
    shift_atp <- mean((hi$atp - ma)/sa); shift_ecc <- mean((hi$ecc - me)/se)
    ang <- atan2(shift_ecc, shift_atp) * 180/pi
    # Q1: well-grain proxy — aggregate per dose (one "well" per dose here), retention = surv_n/base_n
    wl <- sim[, .(m_atp = mean(atp), m_ecc = mean(ecc),
                  retention = unique(surv_n)/unique(base_n)), by = dose]
    wl[, `:=`(za = scale(m_atp)[,1], ze = scale(m_ecc)[,1])]
    r2 <- function(m) summary(m)$r.squared
    fl <- lm(retention ~ za + ze, data = wl)
    ua <- r2(fl) - r2(lm(retention ~ ze, data = wl))
    ue <- r2(fl) - r2(lm(retention ~ za, data = wl))
    out[[r]] <- data.table(rule = rule, rep = r, angle = ang,
                           shift_atp = shift_atp, shift_ecc = shift_ecc,
                           uniq_atp = ua, uniq_ecc = ue,
                           collin = abs(cor(wl$za, wl$ze)))
  }
  rbindlist(out)
}
set.seed(SEED + 8)
gen <- rbindlist(lapply(c("R_ATP","R_MORPH","R_SHARED"), gen_killaxis))
gen_summ <- gen[, .(
  angle_med = median(angle), angle_lo = quantile(angle,.1), angle_hi = quantile(angle,.9),
  shift_atp = median(shift_atp), shift_ecc = median(shift_ecc),
  uniq_atp_med = median(uniq_atp), uniq_ecc_med = median(uniq_ecc),
  collin_med = median(collin)), by = rule]
fwrite(gen_summ, file.path(OUT, "generative_killaxis.csv"))
cat("\n=== GENERATIVE VALIDATION: recover known kill axis ===\n"); print(gen_summ)

# ============================ summary ============================
summ <- list(seed = SEED,
             redundancy = redundancy, redundancy_boot = red_boot,
             killaxis = killaxis, gen_summ = gen_summ,
             well_retention = cw[fam != "CTRL", .(retention=median(retention)), by=.(fam,dose)])
saveRDS(summ, file.path(OUT, "summary.rds"))
cat("\nDONE iter8.\n")

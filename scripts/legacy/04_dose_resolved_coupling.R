#!/usr/bin/env Rscript
# 04_dose_resolved_coupling.R  —  implements docs/analysis_plan.md v2
# Supersedes 02 (lmer/mediate: fake precision) and 03 (degenerate 3-well bootstrap).
#
# Honest posture (see plan §0): 3 wells per drug/transition condition -> NO calibrated
# treatment p-value. This is a candidate-NOMINATING screen. Bootstrap CIs are emitted ONLY
# for conditions with >= 8 distinct wells (DMSO_10, 66 wells); every 3-well quantity is
# reported as 3 per-plate values + range. Direction is not identifiable (reported both ways);
# ATP & morphology are treated as a COUPLING that may reflect a common mito-state driver.

suppressPackageStartupMessages({ library(data.table) })
RNGkind("L'Ecuyer-CMRG"); SEED <- 20260618L; set.seed(SEED)

ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
META <- file.path(ROOT, "MetaData"); OUT <- file.path(ROOT, "results")
dir.create(OUT, showWarnings = FALSE)

CLEAN <- c("well_id","cell_id","frame","timestamp","folder","plate_idx","cond_idx",
           "morph_med_fiberlen","morph_mad_fiberlen","morph_med_ecc","morph_mad_ecc",
           "morph_var_fiberlen","morph_var_ecc","cell_ecc","cell_area",
           "atp_median","atp_mean","atp_mad","atp_var")

# ---- condition registry: family -> (cond_idx -> dose). idx 1 = DMSO+Oligo (FCCP vehicle, 0 FCCP)
FAM <- list(
  FCCP = c(`1`=0, `37`=0.09, `11`=0.15, `145`=0.3, `215`=0.5, `71`=1, `64`=1.5, `183`=3, `186`=5, `201`=10),
  COH  = c(`82`=0.09, `195`=0.15, `87`=0.3, `28`=0.5, `8`=1, `166`=1.5, `204`=3, `160`=5, `178`=10),
  MIC  = c(`83`=0.15, `101`=0.3, `61`=0.5, `91`=1, `181`=1.5, `67`=3, `98`=5, `15`=10),   # 0.09 only in R162 combo -> absent
  Doxa = c(`53`=0.09, `151`=0.15, `188`=0.3, `130`=0.5, `114`=1, `50`=1.5, `38`=3, `196`=5, `34`=10)
)
DMSO <- 3L
.idx_all <- as.integer(unlist(lapply(FAM, names)))            # cond_idx, prefix-free
dose_of  <- setNames(as.numeric(unlist(FAM)), as.character(.idx_all))
fam_of   <- setNames(rep(names(FAM), lengths(FAM)), as.character(.idx_all))
NEEDED  <- sort(unique(c(DMSO, as.integer(unlist(lapply(FAM, names))))))

# ---- pre-specified contrasts (plan §1); doses chosen from the MEAN dose-response, not heterogeneity
CONTRASTS <- list(
  list(drug="MIC-100",          base=3L,  point=15L),
  list(drug="Doxazosin",        base=3L,  point=34L),
  list(drug="COH-SR4 morph(<=1)", base=3L,  point=8L),
  list(drug="COH-SR4 ATP(>1)",  base=8L,  point=204L),
  list(drug="FCCP 0.09->0.3",   base=37L, point=145L),
  list(drug="FCCP 0.09->3",     base=37L, point=183L),
  list(drug="FCCP 0.09->10",    base=37L, point=201L),
  list(drug="FCCP Oligo->10",   base=1L,  point=201L)   # robustness baseline (oligo vehicle)
)

SAT_CEIL <- 2.9      # near the ~2.96 ATeam hard ceiling
ATP_PRIMARY <- "atp_median"; ATP_HET <- "atp_var_resid"; MORPH_PRIMARY <- "morph_var_ecc"

# ============================ load ============================
obj <- fread(file.path(META, "chronic-single-cell_objects.csv"), showProgress = FALSE)
setnames(obj, CLEAN)
dt <- obj[cond_idx %in% NEEDED]
dt[, plate := factor(plate_idx, levels = 1:3, labels = c("DST1","DST2","DST3"))]
dt <- dt[is.finite(atp_median) & is.finite(atp_mean)]                    # drop the few NA-ATP cells
# §8: residualize atp_var on atp_mean + cell_area so "heterogeneity" is not a mean/size artifact.
# For dose-landscape/coupling-by-dose outputs, fit the nuisance regression on each family's
# matched baseline only. Contrast-level outputs below refit on that contrast's baseline.
dt[, atp_var_resid := NA_real_]
# SYMMETRIC morph-side correction (review P0/DA-1): the "not a residualization artifact"
# defense only corrected the ATP side; morph_var_ecc itself co-depends on its median
# (cor ~ -0.31), so residualize morph_var_ecc on morph_med_ecc + cell_area too. The fully
# symmetric coupling atp_var_resid x morph_var_ecc_resid is the honest primary.
dt[, morph_var_ecc_resid := NA_real_]
FAMILY_BASELINE <- c(FCCP = 1L, COH = DMSO, MIC = DMSO, Doxa = DMSO)
# baseline atp_mean 5-95% support band per family -> flag nuisance-extrapolated point
# conditions where atp_var_resid is an out-of-support prediction (review P1/C3).
atp_support <- list()
for (f in names(FAM)) {
  bdat <- dt[cond_idx == FAMILY_BASELINE[[f]]]
  fit  <- lm(atp_var ~ atp_mean + cell_area, data = bdat)
  mfit <- lm(morph_var_ecc ~ morph_med_ecc + cell_area, data = bdat)
  ids <- as.integer(names(FAM[[f]]))
  dt[cond_idx %in% ids,
     atp_var_resid := atp_var - predict(fit, newdata = .SD),
     .SDcols = c("atp_mean", "cell_area")]
  dt[cond_idx %in% ids,
     morph_var_ecc_resid := morph_var_ecc - predict(mfit, newdata = .SD),
     .SDcols = c("morph_med_ecc", "cell_area")]
  atp_support[[f]] <- as.numeric(quantile(bdat$atp_mean, c(.05, .95), na.rm = TRUE))
}
frac_outside_support <- function(f, x) mean(x < atp_support[[f]][1] | x > atp_support[[f]][2], na.rm = TRUE)

cond_n <- dt[, .(n_cells = .N, n_wells = uniqueN(well_id)), by = cond_idx]
setkey(cond_n, cond_idx)

# matched per-well retention: point cells/well divided by baseline cells/well on the SAME plate,
# averaged over plates. NOT a 3-vs-66-well pool ratio, which conflates well count with toxicity.
ppw_by_cond <- dt[, .(cpw = .N / uniqueN(well_id)), by = .(cond_idx, plate)]
survfrac_vs <- function(base_idx, point_idx) {
  st <- merge(
    ppw_by_cond[cond_idx == point_idx, .(plate, point_cpw = cpw)],
    ppw_by_cond[cond_idx == base_idx,  .(plate, base_cpw = cpw)],
    by = "plate"
  )
  mean(st$point_cpw / st$base_cpw)
}

make_contrast_dt <- function(base_idx, point_idx) {
  d <- copy(dt[cond_idx %in% c(base_idx, point_idx)])
  fit  <- lm(atp_var ~ atp_mean + cell_area, data = d[cond_idx == base_idx])
  mfit <- lm(morph_var_ecc ~ morph_med_ecc + cell_area, data = d[cond_idx == base_idx])
  d[, atp_var_resid := atp_var - predict(fit, newdata = .SD),
    .SDcols = c("atp_mean", "cell_area")]
  d[, morph_var_ecc_resid := morph_var_ecc - predict(mfit, newdata = .SD),
    .SDcols = c("morph_med_ecc", "cell_area")]
  d
}

# ============================ Analysis 1: heterogeneity landscape (plan §5) ============================
LAND_METRICS <- c("morph_med_ecc","morph_var_ecc","morph_var_ecc_resid","atp_median","atp_var","atp_var_resid")
NO_CV_METRICS <- c("atp_var_resid","morph_var_ecc_resid")  # CV of a signed residual is not meaningful.
land <- rbindlist(lapply(names(FAM), function(f) {
  rbindlist(lapply(names(FAM[[f]]), function(ci) {
    ci <- as.integer(ci); d <- dt[cond_idx == ci]
    if (!nrow(d)) return(NULL)
    surv_base <- FAMILY_BASELINE[[f]]
    surv <- survfrac_vs(surv_base, ci)
    sat  <- mean(d$atp_median >= SAT_CEIL)
    frac_out <- frac_outside_support(f, d$atp_mean)   # atp_var_resid nuisance-extrapolation flag (review P1/C3)
    rbindlist(lapply(LAND_METRICS, function(m) {
      x <- d[[m]]; no_cv <- m %in% NO_CV_METRICS
      ppcv <- sapply(c("DST1","DST2","DST3"), function(pl){
        xs <- d[plate==pl][[m]]
        if (length(xs) < 3 || no_cv) NA_real_ else sd(xs)/abs(mean(xs)) })   # per-plate CV (review P2/EIC-6)
      # MEAN-DECOUPLED dispersion (review #1): raw CV inflates mechanically as a bounded metric's
      # mean falls. Report measures that do NOT scale with the mean to test whether the
      # transition "heterogeneity peak" is a genuine spread increase vs a mean-collapse artifact:
      #   cell_mad   = cross-cell MAD (robust SD; absolute spread, mean-independent)
      #   qcd        = quartile coefficient of dispersion (Q3-Q1)/(Q3+Q1) (robust, ratio)
      #   logit_sd   = cross-cell SD on the logit scale (only for the bounded [0,1] eccentricity) =
      #                the boundary-aware spread; a rise here is NOT a bounded-mean artifact.
      q  <- as.numeric(quantile(x, c(.25,.75), names = FALSE, na.rm = TRUE))
      bounded <- m == "morph_med_ecc"
      logit_sd <- if (bounded) { e <- 1e-4; sd(qlogis(pmin(pmax(x, e), 1 - e))) } else NA_real_
      data.table(family=f, cond_idx=ci, dose=dose_of[as.character(ci)], metric=m,
                 n_cells=nrow(d), n_wells=uniqueN(d$well_id),
                 mean=mean(x), cell_sd=sd(x),
                 cell_cv=if (no_cv) NA_real_ else sd(x)/abs(mean(x)),
                 cell_mad=mad(x),
                 qcd=if (no_cv || (q[2]+q[1])==0) NA_real_ else (q[2]-q[1])/(q[2]+q[1]),
                 logit_sd=logit_sd,
                 cv_DST1=ppcv[[1]], cv_DST2=ppcv[[2]], cv_DST3=ppcv[[3]],
                 atp_mean_frac_outside_baseline=frac_out,
                 survival_baseline_idx=surv_base,
                 survival_frac=surv, sat_frac=sat)
    }))
  }))
}))
setorder(land, family, metric, dose)
# mean-trend slope between adjacent doses (per family, per metric) -> locate transition (descriptive)
land[, mean_slope := c(NA, diff(mean)/diff(log10(pmax(dose,0.045)))), by = .(family, metric)]
fwrite(land, file.path(OUT, "heterogeneity_landscape.csv"))

# ============================ helpers ============================
# partial correlation of (x,y) controlling plate, within a condition (plate-mean centering = exact)
pcor_plate <- function(d, xc, yc) {
  if (nrow(d) < 5) return(NA_real_)
  x <- d[[xc]]; y <- d[[yc]]; p <- d$plate
  if (uniqueN(p) > 1) { rx <- x - ave(x, p); ry <- y - ave(y, p) } else { rx <- x - mean(x); ry <- y - mean(y) }
  cor(rx, ry)
}
.boot_cache <- new.env(parent = emptyenv())
# per-plate Pearson r (3 values)
perplate_r <- function(d, xc, yc) {
  vals <- sapply(c("DST1","DST2","DST3"), function(p){ dd <- d[plate==p]; if (nrow(dd) > 3) cor(dd[[xc]], dd[[yc]]) else NA_real_ })
  vals
}
# slope b of (yc ~ xc + plate) within a condition
slope_plate <- function(d, xc, yc) {
  if (nrow(d) < 5) return(NA_real_)
  f <- if (uniqueN(d$plate) > 1) reformulate(c(xc,"plate"), yc) else reformulate(xc, yc)
  coef(lm(f, data = d))[[xc]]
}
# well-cluster bootstrap CI of partial_r (valid only for many-well conditions); resample wells, pool cells
boot_pcor_ci <- function(d, xc, yc, cond, B = 800) {
  key <- paste(cond, xc, yc, sep="|")
  if (!is.null(.boot_cache[[key]])) return(.boot_cache[[key]])
  wl <- split(seq_len(nrow(d)), d$well_id); wells <- names(wl)
  v <- replicate(B, { rows <- unlist(wl[sample(wells, length(wells), replace = TRUE)], use.names = FALSE)
                      pcor_plate(d[rows], xc, yc) })
  ci <- as.numeric(quantile(v, c(.025,.975), na.rm = TRUE))
  .boot_cache[[key]] <- ci; ci
}

MIN_WELLS_CI <- 8L   # plan §2: bootstrap CI only when a condition has >= 8 distinct wells

# ============================ Analysis 2 + 3: per-contrast treatment screen & coupling ============================
# morph_var_ecc_resid = symmetric (median+area)-corrected morph dispersion (review P0).
# The pair atp_var_resid x morph_var_ecc_resid is the honest symmetric primary coupling.
PAIRS <- CJ(atp = c(ATP_PRIMARY, ATP_HET), morph = c(MORPH_PRIMARY, "morph_var_ecc_resid", "morph_med_ecc"), sorted = FALSE)

screen_rows <- list(); coup_rows <- list(); med_rows <- list()
for (ctr in CONTRASTS) {
  dctr <- make_contrast_dt(ctr$base, ctr$point)
  db <- dctr[cond_idx == ctr$base]; dp <- dctr[cond_idx == ctr$point]
  nb_w <- uniqueN(db$well_id); np_w <- uniqueN(dp$well_id)
  surv_pt <- survfrac_vs(ctr$base, ctr$point)
  # review (Codex): propagate the atp_var_resid extrapolation flag to the contrast-level outputs,
  # not just coupling_by_dose. Frac of POINT cells whose atp_mean is outside the CONTRAST-baseline
  # 5-95% atp_mean support band -> where atp_var_resid is an out-of-support nuisance prediction.
  base_atp_q  <- as.numeric(quantile(db$atp_mean, c(.05, .95), na.rm = TRUE))
  frac_out_pt <- mean(dp$atp_mean < base_atp_q[1] | dp$atp_mean > base_atp_q[2], na.rm = TRUE)

  # ---- Analysis 2: per-plate treatment effect, standardized by CELL-LEVEL baseline SD (frozen) ----
  for (m in unique(c(ATP_PRIMARY, ATP_HET, MORPH_PRIMARY, "morph_med_ecc"))) {
    bsd <- sd(db[[m]]); bmean_overall <- mean(db[[m]])
    perplate <- sapply(c("DST1","DST2","DST3"), function(p){
      bm <- mean(db[plate==p][[m]]); pm <- mean(dp[plate==p][[m]]); (pm - bm)/bsd })
    raw_diff <- mean(dp[[m]]) - bmean_overall
    screen_rows[[length(screen_rows)+1]] <- data.table(
      drug=ctr$drug, base_idx=ctr$base, point_idx=ctr$point, metric=m,
      base_cell_sd=bsd, raw_diff=raw_diff,
      DST1=perplate[["DST1"]], DST2=perplate[["DST2"]], DST3=perplate[["DST3"]],
      mean_std_diff=mean(perplate), range_std=diff(range(perplate)),
      sign_consistent = all(sign(perplate)==sign(perplate[1])),
      point_atp_frac_outside_baseline = frac_out_pt,
      resid_extrapolated = (m == ATP_HET) & frac_out_pt > 0.5)
  }

  # ---- Analysis 3: cell-level coupling within base and within point condition ----
  for (k in seq_len(nrow(PAIRS))) {
    xa <- PAIRS$atp[k]; ym <- PAIRS$morph[k]
    for (cc in list(list(role="baseline", idx=ctr$base, d=db, nw=nb_w),
                    list(role="point",    idx=ctr$point, d=dp, nw=np_w))) {
      d <- cc$d
      pr  <- pcor_plate(d, xa, ym)
      ppr <- perplate_r(d, xa, ym)
      ci  <- if (cc$nw >= MIN_WELLS_CI) boot_pcor_ci(d, xa, ym, cc$idx) else c(NA_real_, NA_real_)
      uses_resid <- xa == ATP_HET || ym == "morph_var_ecc_resid"
      coup_rows[[length(coup_rows)+1]] <- data.table(
        drug=ctr$drug, contrast=sprintf("%d->%d", ctr$base, ctr$point), role=cc$role, cond_idx=cc$idx,
        atp=xa, morph=ym, n_cells=nrow(d), n_wells=cc$nw,
        partial_r=pr, pr_DST1=ppr[1], pr_DST2=ppr[2], pr_DST3=ppr[3],
        pr_plate_mean=mean(ppr, na.rm=TRUE), pr_plate_range=diff(range(ppr, na.rm=TRUE)),
        b_morph_on_atp=slope_plate(d, xa, ym), b_atp_on_morph=slope_plate(d, ym, xa),
        ci_lo=ci[1], ci_hi=ci[2],
        ci_valid = cc$nw >= MIN_WELLS_CI,
        atp_frac_outside_baseline = if (cc$role == "point") frac_out_pt else 0,
        resid_extrapolated = uses_resid & cc$role == "point" & frac_out_pt > 0.5)
    }

    # ---- Analysis 4: between-well mediation NOMINATION, both directions (point + 3-plate range) ----
    # standardize by cell-level baseline mean/sd (frozen), apply to well means
    well <- dctr[cond_idx %in% c(ctr$base, ctr$point),
               .(M_atp=mean(get(xa)), M_mor=mean(get(ym))), by=.(well_id, plate, cond_idx)]
    well[, Tx := as.integer(cond_idx == ctr$point)]
    zA <- function(v) (v - mean(db[[xa]]))/sd(db[[xa]]); zM <- function(v) (v - mean(db[[ym]]))/sd(db[[ym]])
    well[, `:=`(zatp = zA(M_atp), zmor = zM(M_mor))]
    for (dir in c("ATP_to_Morph","Morph_to_ATP")) {
      med <- if (dir=="ATP_to_Morph") "zatp" else "zmor"; out <- if (dir=="ATP_to_Morph") "zmor" else "zatp"
      # a per plate (point well-mean minus baseline well-mean, in mediator), 3 values
      a_pp <- sapply(c("DST1","DST2","DST3"), function(p){
        bw <- well[plate==p & Tx==0]; pw <- well[plate==p & Tx==1]
        if (!nrow(bw) || !nrow(pw)) NA_real_ else mean(pw[[med]]) - mean(bw[[med]]) })
      a <- mean(a_pp, na.rm=TRUE)
      bo <- coef(lm(reformulate(c(med,"Tx","plate"), out), data=well))
      b <- bo[[med]]; direct <- bo[["Tx"]]; indirect <- a*b; total <- direct + indirect
      prop <- NA_real_   # plan §2: no calibrated total at 3 wells -> prop_mediated is not reportable
      b_resid_df <- (nb_w + np_w) - 5L               # well-level model params: intercept+med+Tx+2 plate dummies
      med_rows[[length(med_rows)+1]] <- data.table(
        drug=ctr$drug, contrast=sprintf("%d->%d", ctr$base, ctr$point), direction=dir,
        atp=xa, morph=ym, n_base_wells=nb_w, n_point_wells=np_w, b_resid_df=b_resid_df,
        survival_baseline_idx=ctr$base, surv_point=surv_pt,
        a=a, a_DST1=a_pp[1], a_DST2=a_pp[2], a_DST3=a_pp[3], a_range=diff(range(a_pp,na.rm=TRUE)),
        b_between=b, direct=direct, indirect=indirect, total=total, prop_mediated=prop,
        note=if (b_resid_df <= 2L) "DEGENERATE: 3-well baseline, b residual df<=1 -> read as co-movement vector only"
             else "a-path 3-well (nomination); b estimable; no CI")
    }
  }
}
screen <- rbindlist(screen_rows); coup <- rbindlist(coup_rows); med <- rbindlist(med_rows)
fwrite(screen, file.path(OUT, "treatment_effect_screen.csv"))
fwrite(coup,   file.path(OUT, "coupling_results.csv"))
fwrite(med,    file.path(OUT, "mediation_nominations.csv"))

# ===== Analysis 5: coupling across the FULL dose series, per condition (incl 0.3 µM + intermediates) =====
cbd <- rbindlist(lapply(names(FAM), function(f) {
  rbindlist(lapply(names(FAM[[f]]), function(ci) {
    ci <- as.integer(ci); d <- dt[cond_idx == ci]; if (nrow(d) < 20) return(NULL)
    nw <- uniqueN(d$well_id)
    frac_out <- frac_outside_support(f, d$atp_mean)   # review P1/C3
    rbindlist(lapply(seq_len(nrow(PAIRS)), function(k) {
      xa <- PAIRS$atp[k]; ym <- PAIRS$morph[k]; ppr <- perplate_r(d, xa, ym)
      ci2 <- if (nw >= MIN_WELLS_CI) boot_pcor_ci(d, xa, ym, ci) else c(NA_real_, NA_real_)
      uses_atp_resid <- xa == "atp_var_resid"
      data.table(family = f, cond_idx = ci, dose = dose_of[as.character(ci)], atp = xa, morph = ym,
                 n_cells = nrow(d), n_wells = nw, partial_r = pcor_plate(d, xa, ym),
                 pr_DST1 = ppr[1], pr_DST2 = ppr[2], pr_DST3 = ppr[3],
                 pr_plate_mean = mean(ppr, na.rm = TRUE), pr_plate_range = diff(range(ppr, na.rm = TRUE)),
                 ci_lo = ci2[1], ci_hi = ci2[2], ci_valid = nw >= MIN_WELLS_CI,
                 atp_mean_frac_outside_baseline = frac_out,
                 atp_resid_extrapolated = uses_atp_resid & frac_out > 0.5,
                 resid_extrapolated = uses_atp_resid & frac_out > 0.5)
    }))
  }))
}))
setorder(cbd, family, atp, morph, dose)
fwrite(cbd, file.path(OUT, "coupling_by_dose.csv"))

# ============================ console digest ============================
cat("== seed", SEED, "| conditions:", nrow(cond_n), "| cells:", nrow(dt), "==\n\n")
cat("--- treatment screen (primary metrics, per-plate standardized diffs) ---\n")
print(screen[metric %in% c(ATP_PRIMARY, MORPH_PRIMARY),
             .(drug, metric, DST1=round(DST1,2), DST2=round(DST2,2), DST3=round(DST3,2),
               mean=round(mean_std_diff,2), consistent=sign_consistent)])
cat("\n--- coupling partial_r (ATP_primary vs morph_var_ecc), per condition ---\n")
print(coup[atp==ATP_PRIMARY & morph==MORPH_PRIMARY,
           .(drug, role, cond_idx, n_wells, partial_r=round(partial_r,3),
             plate_range=round(pr_plate_range,3), CI=ifelse(ci_valid, paste0("[",round(ci_lo,2),",",round(ci_hi,2),"]"), "3-well: range only"))])
cat("\n--- mediation nominations (ATP_primary x morph_var_ecc) ---\n")
print(med[atp==ATP_PRIMARY & morph==MORPH_PRIMARY,
          .(drug, direction, a=round(a,3), a_range=round(a_range,3), b=round(b_between,3),
            indirect=round(indirect,3), prop=round(prop_mediated,3))])
cat("\n== wrote heterogeneity_landscape / treatment_effect_screen / coupling_results / mediation_nominations .csv ==\n")

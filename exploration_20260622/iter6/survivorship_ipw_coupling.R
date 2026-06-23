#!/usr/bin/env Rscript
# iter6 — Survivorship-explicit collider modeling via inverse-probability-of-retention
# weighting (IPW), to test whether the high-dose ATP<->morph coupling RISE survives
# correction for the survivorship collider — and to produce a *collider-corrected* bound
# instead of yet another "the collider exists" diagnosis.
#
# WHY this is the next move (prior arc): iter1-5 diagnosed that the only place the per-cell
# coupling is non-zero (COH/FCCP high dose, retention ~0.32-0.36) is exactly where the
# survivorship collider acts, and the pre-cliff regime is null. Every round *detected* the
# collider; none *removed* it. The menu's "survivorship-explicit modeling (IPW)" is untried.
#
# IDENTIFYING IDEA — the design gives a SHARED UNSELECTED POOL.
# We never observe dead cells, so P(survive | cell) is not directly estimable. BUT under
# chronic toxicity the surviving high-dose cells are a SELECTED SUBSAMPLE of the *same kind
# of cells* that, untreated, populate the DMSO/low-dose pool (retention ~1). If we treat the
# baseline pool as a proxy for the pre-selection marginal of (ATP, morph, area), we can fit a
# selection/propensity model:  s(x) = P(cell is a high-dose SURVIVOR | ATP, morph, area)
# via a "survivor vs baseline-pool" classifier, then IPW-reweight the survivors by 1/s(x) to
# push their (ATP, morph, area) marginal back toward the unselected baseline marginal. The
# within-well partial r recomputed on the reweighted survivors asks: once the cells are
# reweighted so their *marginals* match the unselected pool, does the ATP<->morph coupling
# RISE persist (=> real edge) or collapse to the baseline floor (=> pure collider on observed
# axes)?  CRITICAL CAVEAT, tested in PART E: IPW only corrects selection on the OBSERVED
# (ATP, morph, area). If survivors are co-selected on a LATENT mito-state (delta-Psi_m) that
# *also* drives both ATP and morph, IPW cannot remove that — so we bound the residual via a
# latent-selection sensitivity sim. This is the honest limit and the reason a delta-Psi_m
# channel is the decisive experiment.
#
# Outputs (exploration_20260622/iter6/): ipw_coupling.csv, selection_model_diag.csv,
#   generative_ipw_validation.csv, latent_selection_sensitivity.csv, ipw_dose_series.csv,
#   summary.rds. No canonical script or results/ file is touched.

suppressPackageStartupMessages({ library(data.table) })
Sys.setenv(OPENBLAS_NUM_THREADS="2", OMP_NUM_THREADS="2", MKL_NUM_THREADS="2")
RNGkind("L'Ecuyer-CMRG"); SEED <- 20260622L; set.seed(SEED)

ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
META <- file.path(ROOT, "MetaData")
OUT  <- file.path(ROOT, "exploration_20260622/iter6"); dir.create(OUT, showWarnings=FALSE, recursive=TRUE)

CLEAN <- c("well_id","cell_id","frame","timestamp","folder","plate_idx","cond_idx",
           "morph_med_fiberlen","morph_mad_fiberlen","morph_med_ecc","morph_mad_ecc",
           "morph_var_fiberlen","morph_var_ecc","cell_ecc","cell_area",
           "atp_median","atp_mean","atp_mad","atp_var")
FAM <- list(
  FCCP = c(`1`=0, `37`=0.09, `11`=0.15, `145`=0.3, `215`=0.5, `71`=1, `64`=1.5, `183`=3, `186`=5, `201`=10),
  COH  = c(`82`=0.09, `195`=0.15, `87`=0.3, `28`=0.5, `8`=1, `166`=1.5, `204`=3, `160`=5, `178`=10),
  MIC  = c(`83`=0.15, `101`=0.3, `61`=0.5, `91`=1, `181`=1.5, `67`=3, `98`=5, `15`=10),
  Doxa = c(`53`=0.09, `151`=0.15, `188`=0.3, `130`=0.5, `114`=1, `50`=1.5, `38`=3, `196`=5, `34`=10))
DMSO <- 3L
dose_of <- setNames(as.numeric(unlist(FAM)), as.character(as.integer(unlist(lapply(FAM, names)))))
fam_of  <- setNames(rep(names(FAM), lengths(FAM)), as.character(as.integer(unlist(lapply(FAM, names)))))
NEEDED  <- sort(unique(c(DMSO, as.integer(unlist(lapply(FAM, names))))))

# ============================ load ============================
obj <- fread(file.path(META, "chronic-single-cell_objects.csv"), showProgress=FALSE)
setnames(obj, CLEAN)
dt <- obj[cond_idx %in% NEEDED]
dt[, plate := factor(plate_idx, levels=1:3, labels=c("DST1","DST2","DST3"))]
dt <- dt[is.finite(atp_median) & is.finite(atp_mean) & is.finite(morph_med_ecc) & is.finite(cell_area)]

# matched per-well retention (point cpw / baseline cpw, same plate, averaged over plates)
ppw <- dt[, .(cpw=.N/uniqueN(well_id)), by=.(cond_idx, plate)]
retention_vs <- function(point_idx, base_idx) {
  st <- merge(ppw[cond_idx==point_idx, .(plate, p=cpw)], ppw[cond_idx==base_idx, .(plate, b=cpw)], by="plate")
  if (!nrow(st)) return(NA_real_); mean(st$p/st$b)
}

# within-well partial r of (xc, yc): plate-mean centre removes plate; well-mean centre removes
# both plate AND well/batch/focus + the between-well survivorship axis -> WITHIN-well per-cell r.
within_well_r <- function(d, xc, yc) {
  if (nrow(d) < 10 || uniqueN(d$well_id) < 1) return(NA_real_)
  x <- d[[xc]]; y <- d[[yc]]; w <- d$well_id
  rx <- x - ave(x, w); ry <- y - ave(y, w)
  s <- sd(rx)*sd(ry); if (!is.finite(s) || s==0) return(NA_real_); cor(rx, ry)
}
# weighted within-well partial r (weights ww), centring by WEIGHTED well means
within_well_r_w <- function(d, xc, yc, ww) {
  if (nrow(d) < 10) return(NA_real_)
  x <- d[[xc]]; y <- d[[yc]]; w <- d$well_id
  wm_x <- ave(ww*x, w)/ave(ww, w); wm_y <- ave(ww*y, w)/ave(ww, w)
  rx <- x - wm_x; ry <- y - wm_y
  sw <- ww/sum(ww)
  cx <- sum(sw*rx); cy <- sum(sw*ry)
  num <- sum(sw*(rx-cx)*(ry-cy)); den <- sqrt(sum(sw*(rx-cx)^2)*sum(sw*(ry-cy)^2))
  if (!is.finite(den) || den==0) return(NA_real_); num/den
}

# ===================== PART A: fit the SELECTION (propensity) model =====================
# For a given high-dose POINT condition, build a survivor-vs-baseline-pool classifier on the
# observed cell features (z-scored atp_median, morph_med_ecc, morph_var_ecc, cell_area + plate).
# s_hat = P(survivor | x). The IPW weight for a survivor is 1/s_hat clipped (stabilized) so that
# reweighted survivors approximate the baseline (pre-selection) marginal of x.
ATPL <- "atp_median"; MECC <- "morph_med_ecc"; MVAR <- "morph_var_ecc"; AREA <- "cell_area"
FEATS <- c(ATPL, MECC, MVAR, AREA)

fit_selection <- function(point_idx, base_idx) {
  dp <- dt[cond_idx==point_idx]; db <- dt[cond_idx==base_idx]
  if (nrow(dp) < 30 || nrow(db) < 200) return(NULL)
  # z-score features on the POOLED (base+point) scale so the logistic is well conditioned
  pool <- rbind(dp[, c(FEATS,"plate"), with=FALSE], db[, c(FEATS,"plate"), with=FALSE])
  mu <- sapply(FEATS, function(f) mean(pool[[f]])); sg <- sapply(FEATS, function(f) sd(pool[[f]]))
  zf <- function(D) { Z <- copy(D); for (f in FEATS) Z[[f]] <- (D[[f]]-mu[[f]])/sg[[f]]; Z }
  dpz <- zf(dp); dbz <- zf(db)
  trn <- rbind(cbind(dpz[, c(FEATS,"plate"), with=FALSE], surv=1L),
               cbind(dbz[, c(FEATS,"plate"), with=FALSE], surv=0L))
  # quadratic+interaction features for a flexible selection surface
  form <- as.formula(paste0("surv ~ (", paste(FEATS, collapse="+"), ")^2 + ",
                            paste(sprintf("I(%s^2)", FEATS), collapse="+"), " + plate"))
  fit <- suppressWarnings(glm(form, data=trn, family=binomial()))
  # s_hat on the SURVIVOR (point) cells = P(surv) given x.  Stabilized IPW = pi/s_hat where
  # pi = base survivor prevalence; clip at [q01,q99] of weights to tame extremes.
  s_hat <- as.numeric(predict(fit, newdata=dpz, type="response"))
  s_hat <- pmin(pmax(s_hat, 1e-4), 1-1e-4)
  pi0 <- mean(trn$surv)
  w_raw <- (pi0)/s_hat
  cl <- quantile(w_raw, c(.01,.99), na.rm=TRUE); w <- pmin(pmax(w_raw, cl[1]), cl[2])
  list(dp=dp, db=db, w=w, s_hat=s_hat, fit=fit, mu=mu, sg=sg, pi0=pi0,
       auc=tryCatch({
         pr <- predict(fit, type="response"); yy <- trn$surv
         # fast AUC via rank
         r <- rank(pr); n1 <- sum(yy==1); n0 <- sum(yy==0)
         (sum(r[yy==1]) - n1*(n1+1)/2)/(n1*n0)
       }, error=function(e) NA_real_))
}

# Effective sample size of the weights (Kish) -> how much info IPW retains
kish_ess <- function(w) sum(w)^2/sum(w^2)

# ===================== PART B: IPW-corrected coupling on the high-dose conditions =====================
# For each collider-exposed point (COH 1.5/3/5, FCCP 3/5/10) + control + pre-cliff refs:
#   - within_r_raw  (no weights)
#   - within_r_ipw  (1/s_hat weights -> marginal matched to baseline pool)
#   - baseline within_r (floor) and a "marginal-match check": did IPW actually move the
#     survivor mean(ATP), mean(morph) toward baseline? (effective only if yes)
POINTS <- list(
  list(drug="COH 1.5", pt=166L,  base=DMSO),
  list(drug="COH 3",   pt=204L,  base=DMSO),
  list(drug="COH 5",   pt=160L,  base=DMSO),
  list(drug="COH 10",  pt=178L,  base=DMSO),
  list(drug="FCCP 1.5",pt=64L,   base=DMSO),
  list(drug="FCCP 3",  pt=183L,  base=DMSO),
  list(drug="FCCP 5",  pt=186L,  base=DMSO),
  list(drug="FCCP 10", pt=201L,  base=DMSO),
  list(drug="MIC 10",  pt=15L,   base=DMSO),
  list(drug="Doxa 10", pt=34L,   base=DMSO),
  # pre-cliff (retention>0.6) negative controls: IPW should be a near-no-op here
  list(drug="COH 0.3 (pre)", pt=87L, base=DMSO),
  list(drug="COH 1 (pre)",   pt=8L,  base=DMSO)
)
PAIR <- list(c(ATPL, MECC))   # the LEVEL pair where dCor/iter5 signal lives

base_floor <- within_well_r(dt[cond_idx==DMSO], ATPL, MECC)

ipw_rows <- list(); seldiag_rows <- list()
for (P in POINTS) {
  sel <- fit_selection(P$pt, P$base)
  ret <- retention_vs(P$pt, P$base)
  if (is.null(sel)) next
  dp <- sel$dp; w <- sel$w
  r_raw <- within_well_r(dp, ATPL, MECC)
  r_ipw <- within_well_r_w(dp, ATPL, MECC, w)
  # marginal-match diagnostic: survivor mean vs baseline mean vs IPW-reweighted survivor mean
  bm_atp <- mean(sel$db[[ATPL]]); bm_ecc <- mean(sel$db[[MECC]])
  rawm_atp <- mean(dp[[ATPL]]); rawm_ecc <- mean(dp[[MECC]])
  wm_atp <- sum(w*dp[[ATPL]])/sum(w); wm_ecc <- sum(w*dp[[MECC]])/sum(w)
  # fraction of the survivor->baseline mean gap that IPW closed (1 = fully matched, 0 = no move)
  close_atp <- if (abs(rawm_atp-bm_atp)>1e-9) (rawm_atp - wm_atp)/(rawm_atp - bm_atp) else NA_real_
  close_ecc <- if (abs(rawm_ecc-bm_ecc)>1e-9) (rawm_ecc - wm_ecc)/(rawm_ecc - bm_ecc) else NA_real_
  ess <- kish_ess(w)
  ipw_rows[[length(ipw_rows)+1]] <- data.table(
    drug=P$drug, point_idx=P$pt, retention=ret, n_cells=nrow(dp), n_wells=uniqueN(dp$well_id),
    within_r_raw=r_raw, within_r_ipw=r_ipw, base_floor=base_floor,
    excess_raw=r_raw-base_floor, excess_ipw=r_ipw-base_floor,
    ipw_minus_raw=r_ipw-r_raw,
    close_frac_atp=close_atp, close_frac_ecc=close_ecc,
    kish_ess=ess, ess_frac=ess/nrow(dp), auc_sel=sel$auc,
    w_max=max(w), w_med=median(w))
  seldiag_rows[[length(seldiag_rows)+1]] <- data.table(
    drug=P$drug, point_idx=P$pt, retention=ret, auc=sel$auc,
    surv_prevalence=sel$pi0, base_mean_atp=bm_atp, surv_mean_atp=rawm_atp, ipw_mean_atp=wm_atp,
    base_mean_ecc=bm_ecc, surv_mean_ecc=rawm_ecc, ipw_mean_ecc=wm_ecc)
}
ipw <- rbindlist(ipw_rows); seldiag <- rbindlist(seldiag_rows)
fwrite(ipw, file.path(OUT, "ipw_coupling.csv"))
fwrite(seldiag, file.path(OUT, "selection_model_diag.csv"))

# ===================== PART C: well-cluster bootstrap CI on excess_ipw (collider-exposed pts) ===========
# resample wells within the point condition; refit selection (cheap: reuse baseline propensity
# model coefficients is invalid under resampling, so refit per draw on the resampled survivors).
boot_excess_ipw <- function(point_idx, base_idx, B=300) {
  db <- dt[cond_idx==base_idx]
  dp0 <- dt[cond_idx==point_idx]
  wl <- split(seq_len(nrow(dp0)), dp0$well_id); wells <- names(wl)
  pool_mu <- NULL
  out <- replicate(B, {
    rows <- unlist(wl[sample(wells, length(wells), replace=TRUE)], use.names=FALSE)
    dpb <- dp0[rows]
    # refit selection vs the (fixed) baseline pool — baseline is many wells, treat as fixed reference
    pool <- rbind(dpb[, c(FEATS,"plate"), with=FALSE], db[, c(FEATS,"plate"), with=FALSE])
    mu <- sapply(FEATS, function(f) mean(pool[[f]])); sg <- sapply(FEATS, function(f) sd(pool[[f]]))
    zf <- function(D){ Z<-copy(D); for (f in FEATS) Z[[f]]<-(D[[f]]-mu[[f]])/sg[[f]]; Z }
    dpz <- zf(dpb); dbz <- zf(db)
    trn <- rbind(cbind(dpz[, c(FEATS,"plate"),with=FALSE], surv=1L),
                 cbind(dbz[, c(FEATS,"plate"),with=FALSE], surv=0L))
    form <- as.formula(paste0("surv ~ (", paste(FEATS,collapse="+"),")^2 + ",
                              paste(sprintf("I(%s^2)",FEATS),collapse="+")," + plate"))
    fit <- tryCatch(suppressWarnings(glm(form, data=trn, family=binomial())), error=function(e) NULL)
    if (is.null(fit)) return(NA_real_)
    s_hat <- pmin(pmax(as.numeric(predict(fit, newdata=dpz, type="response")),1e-4),1-1e-4)
    wv <- mean(trn$surv)/s_hat; cl <- quantile(wv,c(.01,.99),na.rm=TRUE); wv <- pmin(pmax(wv,cl[1]),cl[2])
    within_well_r_w(dpb, ATPL, MECC, wv) - base_floor
  })
  as.numeric(quantile(out, c(.025,.5,.975), na.rm=TRUE))
}
ci_rows <- list()
for (P in POINTS[c(1,2,3,4,8)]) {  # COH 1.5/3/5/10 + FCCP 10 (the collider-exposed risers)
  ci <- boot_excess_ipw(P$pt, P$base, B=300)
  ci_rows[[length(ci_rows)+1]] <- data.table(drug=P$drug, point_idx=P$pt,
                                              excess_ipw_lo=ci[1], excess_ipw_med=ci[2], excess_ipw_hi=ci[3])
}
ipw_ci <- rbindlist(ci_rows)
fwrite(ipw_ci, file.path(OUT, "ipw_excess_bootstrap_ci.csv"))

# ===================== PART D: GENERATIVE VALIDATION that IPW does what we claim =====================
# Build a known baseline pool and a known high-dose survivor pool under 3 generators, each with
# a real survivorship selection on observed (ATP, morph), then check IPW behaviour:
#   G0 NO-EDGE + collider: ATP,morph ~ common latent C (no direct edge); survive if observed
#       score high -> induces spurious within r. IPW (correctly modelling selection on obs)
#       should REMOVE the induced r back to ~0.
#   G1 TRUE EDGE + collider: add a direct ATP->morph edge; IPW should PRESERVE the edge r.
#   G2 NO-EDGE + LATENT-only collider: survive on the LATENT C (which IPW cannot observe);
#       IPW on observed (ATP,morph) should FAIL to remove the induced r -> demonstrates the
#       honest limit (selection on an unobserved shared driver is non-correctable).
sim_one <- function(generator, n_base=4000, ret=0.35, edge=0.0, nwell=3, seed=1) {
  set.seed(seed)
  # baseline: ATP,morph as noisy indicators of latent C (no selection)
  gen_pool <- function(n) {
    C <- rnorm(n)
    atp <- 0.8*C + rnorm(n, 0, 0.8)
    morph <- 0.8*C + edge*atp + rnorm(n, 0, 0.8)
    data.table(C=C, atp=atp, morph=morph)
  }
  base <- gen_pool(n_base)
  # candidate high-dose cells (large pool), then SELECT survivors to hit retention `ret`
  cand <- gen_pool(round(n_base/ret))
  if (generator=="G0") {            # selection on observed score (ATP up, morph fragmented)
    score <- 0.9*scale(cand$atp) + 0.9*scale(cand$morph)
  } else if (generator=="G1") {     # same observed selection, but edge>0 set by caller
    score <- 0.9*scale(cand$atp) + 0.9*scale(cand$morph)
  } else if (generator=="G2") {     # selection on the LATENT C only (unobservable)
    score <- 1.6*scale(cand$C)
  }
  thr <- quantile(score, 1-ret)
  surv <- cand[as.numeric(score) >= thr]
  surv[, well := sample(seq_len(nwell), .N, replace=TRUE)]
  base[, well := sample(seq_len(nwell), .N, replace=TRUE)]
  # fit selection model: survivor vs baseline on OBSERVED atp,morph (+ quad/interaction)
  trn <- rbind(data.table(atp=surv$atp, morph=surv$morph, s=1L),
               data.table(atp=base$atp, morph=base$morph, s=0L))
  fit <- suppressWarnings(glm(s ~ (atp+morph)^2 + I(atp^2)+I(morph^2), data=trn, family=binomial()))
  sh <- pmin(pmax(predict(fit, newdata=surv, type="response"),1e-4),1-1e-4)
  w <- mean(trn$s)/sh; cl <- quantile(w,c(.01,.99)); w <- pmin(pmax(w,cl[1]),cl[2])
  wwr <- function(d, ww=NULL){
    x<-d$atp; y<-d$morph; g<-d$well
    if (is.null(ww)) { rx<-x-ave(x,g); ry<-y-ave(y,g); return(cor(rx,ry)) }
    wmx<-ave(ww*x,g)/ave(ww,g); wmy<-ave(ww*y,g)/ave(ww,g); rx<-x-wmx; ry<-y-wmy
    sw<-ww/sum(ww); cx<-sum(sw*rx); cy<-sum(sw*ry)
    sum(sw*(rx-cx)*(ry-cy))/sqrt(sum(sw*(rx-cx)^2)*sum(sw*(ry-cy)^2))
  }
  data.table(generator=generator, edge=edge, ret=ret,
             base_r=wwr(base), surv_r_raw=wwr(surv), surv_r_ipw=wwr(surv, w),
             auc=tryCatch({pr<-predict(fit,type="response");yy<-trn$s
               r<-rank(pr);n1<-sum(yy==1);n0<-sum(yy==0);(sum(r[yy==1])-n1*(n1+1)/2)/(n1*n0)},error=function(e)NA))
}
sim_rows <- list()
for (s in 1:20) {
  sim_rows[[length(sim_rows)+1]] <- sim_one("G0", edge=0.0,  ret=0.35, seed=s)
  sim_rows[[length(sim_rows)+1]] <- sim_one("G1", edge=0.5,  ret=0.35, seed=100+s)
  sim_rows[[length(sim_rows)+1]] <- sim_one("G2", edge=0.0,  ret=0.35, seed=200+s)
}
sim <- rbindlist(sim_rows)
sim_summary <- sim[, .(base_r=mean(base_r), surv_r_raw=mean(surv_r_raw), surv_r_ipw=mean(surv_r_ipw),
                       ipw_removed=mean(surv_r_raw-surv_r_ipw), auc=mean(auc)), by=.(generator,edge)]
fwrite(sim_summary, file.path(OUT, "generative_ipw_validation.csv"))

# ===================== PART E: LATENT-SELECTION SENSITIVITY (the honest limit) =====================
# Sweep the fraction of selection that acts on the LATENT C (unobservable to IPW) vs the
# OBSERVED axes, at the empirical retention ~0.35, with NO real edge. Report the residual
# within-r that IPW leaves -> the maximum spurious coupling that survives correction is set by
# how much of the kill is on the unmeasured mito-state. This bounds what a delta-Psi_m channel
# must instrument.
sim_latent <- function(lat_frac, ret=0.35, n_base=4000, seed=1) {
  set.seed(seed)
  gen <- function(n){ C<-rnorm(n); data.table(C=C, atp=0.8*C+rnorm(n,0,0.8), morph=0.8*C+rnorm(n,0,0.8)) }
  base<-gen(n_base); cand<-gen(round(n_base/ret))
  obs_score <- 0.9*scale(cand$atp)+0.9*scale(cand$morph); lat_score <- 1.6*scale(cand$C)
  score <- (1-lat_frac)*as.numeric(scale(obs_score)) + lat_frac*as.numeric(scale(lat_score))
  thr<-quantile(score,1-ret); surv<-cand[score>=thr]
  trn<-rbind(data.table(atp=surv$atp,morph=surv$morph,s=1L),data.table(atp=base$atp,morph=base$morph,s=0L))
  fit<-suppressWarnings(glm(s~(atp+morph)^2+I(atp^2)+I(morph^2),data=trn,family=binomial()))
  sh<-pmin(pmax(predict(fit,newdata=surv,type="response"),1e-4),1-1e-4)
  w<-mean(trn$s)/sh; cl<-quantile(w,c(.01,.99)); w<-pmin(pmax(w,cl[1]),cl[2])
  rraw<-cor(surv$atp,surv$morph)
  sw<-w/sum(w); cx<-sum(sw*surv$atp); cy<-sum(sw*surv$morph)
  ripw<-sum(sw*(surv$atp-cx)*(surv$morph-cy))/sqrt(sum(sw*(surv$atp-cx)^2)*sum(sw*(surv$morph-cy)^2))
  data.table(lat_frac=lat_frac, surv_r_raw=rraw, surv_r_ipw=ripw)
}
lat_rows<-list()
for (lf in c(0,0.25,0.5,0.75,1.0)) {
  rr<-rbindlist(lapply(1:15, function(s) sim_latent(lf, seed=300+s)))
  lat_rows[[length(lat_rows)+1]]<-data.table(lat_frac=lf, surv_r_raw=mean(rr$surv_r_raw),
                                             surv_r_ipw=mean(rr$surv_r_ipw),
                                             ipw_residual=mean(rr$surv_r_ipw))
}
latent_sens <- rbindlist(lat_rows)
fwrite(latent_sens, file.path(OUT, "latent_selection_sensitivity.csv"))

# ===================== PART F: IPW across the full COH dose series (collider-corrected curve) ==========
coh_ids <- as.integer(names(FAM$COH))
ds_rows<-list()
for (ci in coh_ids) {
  sel <- fit_selection(ci, DMSO); ret <- retention_vs(ci, DMSO)
  dp <- dt[cond_idx==ci]
  r_raw <- within_well_r(dp, ATPL, MECC)
  r_ipw <- if (!is.null(sel)) within_well_r_w(sel$dp, ATPL, MECC, sel$w) else NA_real_
  ds_rows[[length(ds_rows)+1]] <- data.table(family="COH", cond_idx=ci, dose=dose_of[as.character(ci)],
    retention=ret, n_cells=nrow(dp), within_r_raw=r_raw, within_r_ipw=r_ipw,
    excess_raw=r_raw-base_floor, excess_ipw=r_ipw-base_floor)
}
ipw_dose <- rbindlist(ds_rows)[order(dose)]
fwrite(ipw_dose, file.path(OUT, "ipw_dose_series.csv"))

# ============================ save + console digest ============================
summary_list <- list(base_floor=base_floor, ipw=ipw, seldiag=seldiag, ipw_ci=ipw_ci,
                     sim_summary=sim_summary, latent_sens=latent_sens, ipw_dose=ipw_dose, seed=SEED)
saveRDS(summary_list, file.path(OUT, "summary.rds"))

cat("== iter6 survivorship IPW | seed", SEED, "| base within-well floor r =", round(base_floor,4), "==\n\n")
cat("--- IPW-corrected within-well coupling (LEVEL pair atp_median x morph_med_ecc) ---\n")
print(ipw[, .(drug, retention=round(retention,2), n=n_cells,
              r_raw=round(within_r_raw,3), r_ipw=round(within_r_ipw,3),
              excess_ipw=round(excess_ipw,3), close_atp=round(close_frac_atp,2),
              ess_frac=round(ess_frac,2), auc=round(auc_sel,2))])
cat("\n--- bootstrap CI on excess_ipw (collider-exposed risers) ---\n")
print(ipw_ci[, .(drug, lo=round(excess_ipw_lo,3), med=round(excess_ipw_med,3), hi=round(excess_ipw_hi,3))])
cat("\n--- GENERATIVE VALIDATION (does IPW do what we claim?) ---\n")
print(sim_summary[, .(generator, edge, base_r=round(base_r,3), raw=round(surv_r_raw,3),
                      ipw=round(surv_r_ipw,3), removed=round(ipw_removed,3), auc=round(auc,2))])
cat("\n--- LATENT-selection sensitivity (residual IPW r vs fraction of kill on unobserved C) ---\n")
print(latent_sens[, .(lat_frac, raw=round(surv_r_raw,3), ipw_residual=round(ipw_residual,3))])
cat("\n--- IPW across COH dose series ---\n")
print(ipw_dose[, .(dose, retention=round(retention,2), raw=round(within_r_raw,3),
                   ipw=round(within_r_ipw,3), excess_ipw=round(excess_ipw,3))])
cat("\n== wrote ipw_coupling / selection_model_diag / ipw_excess_bootstrap_ci /",
    "generative_ipw_validation / latent_selection_sensitivity / ipw_dose_series .csv ==\n")

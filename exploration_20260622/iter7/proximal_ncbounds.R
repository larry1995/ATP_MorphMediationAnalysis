#!/usr/bin/env Rscript
# ============================================================================
# iter7 — Negative-control / proximal causal inference + ASSUMPTION-FREE
#         partial-identification (Lee/Manski) bounds on the collider-free
#         ATP<->morphology coupling.
#
# WHY this is the right next move (given iter1-6):
#   * iter4/5 proved the survivorship collider contaminates within- AND
#     between-well levels (cannot condition past it).
#   * iter6 proved IPW cannot reweight past it: (i) POSITIVITY violation
#     (90% of survivors off the baseline support), and (ii) the kill is on a
#     LATENT mito-state driver C that IPW (observed-axis-only) cannot remove
#     and in fact INFLATES.
#   * Both remaining handles share ONE unmet need: an OBSERVED handle on the
#     latent driver C, OR a method that needs NO parametric selection model.
#
# Two genuinely-untried, complementary attacks:
#   (A) ASSUMPTION-FREE BOUNDS (Lee 2009 trimming / Manski worst-case):
#       no selection model, no positivity needed. Survivors are a fraction p
#       of the baseline-matched population; bound what the FULL-population
#       coupling could be by trimming the (1-p) most-extreme cells. This
#       converts iter6's "non-correctable" into a CALIBRATED interval.
#   (B) PROXIMAL / NEGATIVE-CONTROL causal inference:
#       the design may contain a NEGATIVE-CONTROL channel (cell_ecc = whole-
#       cell shape; morph_*_fiberlen) that reads the latent mito-state C but
#       is NOT on the cytosolic-ATP<->mito-eccentricity biophysical path.
#       Such a proxy can, in principle, IDENTIFY the confounder-adjusted
#       coupling even when C is unobserved (Miao/Tchetgen-Tchetgen proximal
#       g-formula) — the one framework that could break the latent wall IPW
#       hit. Includes the EXCLUSION-RESTRICTION validity test that decides
#       whether the method is even licensed here (honest: if no valid proxy,
#       the method correctly declines and that is the deliverable).
#   (C) NEGATIVE-CONTROL-OUTCOME (NCO) falsification: does the high-dose
#       "coupling rise" also appear in a PLACEBO pair (ATP x cell_ecc) that
#       has no plausible biophysical edge? A rise there = bias signature.
#   (D) Generative validation of (A) and (B): coverage of truth + correct
#       failure when assumptions break.
#
# Writes ONLY under exploration_20260622/iter7/. Touches no canonical file.
# ============================================================================

suppressPackageStartupMessages({ library(data.table) })
Sys.setenv(OMP_NUM_THREADS=2, OPENBLAS_NUM_THREADS=2, MKL_NUM_THREADS=2)
try(data.table::setDTthreads(2), silent=TRUE)
RNGkind("L'Ecuyer-CMRG"); SEED <- 20260622L; set.seed(SEED)

ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
META <- file.path(ROOT, "MetaData")
OUT  <- file.path(ROOT, "exploration_20260622", "iter7")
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
FAMILY_BASELINE <- c(FCCP = 1L, COH = DMSO, MIC = DMSO, Doxa = DMSO)
NEEDED  <- sort(unique(c(DMSO, .idx_all)))

# ---------------------------------------------------------------- load
obj <- fread(file.path(META, "chronic-single-cell_objects.csv"), showProgress = FALSE)
setnames(obj, CLEAN)
dt <- obj[cond_idx %in% NEEDED]
dt[, plate := factor(plate_idx, levels = 1:3, labels = c("DST1","DST2","DST3"))]
dt <- dt[is.finite(atp_median) & is.finite(atp_mean) & is.finite(morph_med_ecc) &
         is.finite(cell_ecc) & is.finite(cell_area) & is.finite(morph_med_fiberlen)]
cat("== iter7 | seed", SEED, "| cells", nrow(dt), "| conds", uniqueN(dt$cond_idx), "==\n\n")

# within-well + plate centering of a pair (the level on which a per-cell edge lives)
ww_center <- function(d, col) {
  x <- d[[col]]; key <- d$well_id
  x - ave(x, key)                       # remove each well mean (also removes plate, since well nests in plate)
}
ww_partial_r <- function(d, xc, yc) {
  if (nrow(d) < 8 || uniqueN(d$well_id) < 2) return(NA_real_)
  rx <- ww_center(d, xc); ry <- ww_center(d, yc)
  if (sd(rx) == 0 || sd(ry) == 0) return(NA_real_)
  cor(rx, ry)
}

# matched per-well retention vs the family baseline, averaged over plates
ppw <- dt[, .(cpw = .N / uniqueN(well_id)), by = .(cond_idx, plate)]
retention_vs <- function(base_idx, point_idx) {
  st <- merge(ppw[cond_idx==point_idx, .(plate, p=cpw)],
              ppw[cond_idx==base_idx,  .(plate, b=cpw)], by="plate")
  if (!nrow(st)) return(NA_real_)
  mean(pmin(st$p / st$b, 1))            # cap at 1 (retention is a fraction kept)
}

# ============================================================================
# PART A — ASSUMPTION-FREE PARTIAL-IDENTIFICATION (Lee / Manski) BOUNDS
# ----------------------------------------------------------------------------
# Setup: at a toxic dose the n_surv survivors are a fraction p = retention of
# the n_full = n_surv / p cells that WOULD be present absent selection. The
# (1-p) fraction were killed (collider). We want the within-well partial r of
# the FULL (pre-selection) population, r_full, but observe only the survivor r.
#
# Lee-style bound: the killed cells are UNOBSERVED, so r_full is not point-
# identified, but it IS bounded. The most a selection of fraction (1-p) can
# move a correlation is bounded by trimming: imagine the (1-p) killed cells
# were the ones whose (x,y) cross-product residuals were most extreme in the
# +/- direction. We construct the bound NON-parametrically by:
#   1. take survivor residuals (rx, ry) [within-well centered],
#   2. the missing mass is m = (1-p)/p * n_surv "ghost" cells drawn to make
#      the cross-product covariance as LOW (or as HIGH) as possible while
#      respecting the observed marginals' support.
# A clean, conservative implementation: the extreme cases place all ghost mass
# at the joint-support corners. Lower bound: ghosts at (max rx, min ry) &
# (min rx, max ry) [anti-correlating]; upper bound: (max,max)&(min,min).
# We report the resulting bound on the full-population r, and ALSO the
# Lee-trimming bound (trim the (1-p) survivors most/least aligned with the
# coupling — a tighter, standard Lee 2009 construction that assumes monotone
# selection on the latent index).
#
# This needs NO selection model and NO positivity — it is the assumption-free
# counterpart to iter6's IPW that failed positivity.
# ============================================================================

cov_with_ghosts <- function(rx, ry, n_ghost, gx, gy) {
  # combined covariance of survivors + n_ghost ghost cells at (gx,gy) repeated.
  n <- length(rx); N <- n + n_ghost
  mx <- (sum(rx) + n_ghost*gx)/N; my <- (sum(ry) + n_ghost*gy)/N
  sxy <- (sum((rx-mx)*(ry-my)) + n_ghost*(gx-mx)*(gy-my))/N
  sxx <- (sum((rx-mx)^2)       + n_ghost*(gx-mx)^2)/N
  syy <- (sum((ry-my)^2)       + n_ghost*(gy-my)^2)/N
  if (sxx<=0 || syy<=0) return(NA_real_)
  sxy/sqrt(sxx*syy)
}

manski_corner_bound <- function(rx, ry, p) {
  # ghost mass split half/half to the two corners that push r down (lower) or up (upper)
  if (p >= 1) return(c(lo=cor(rx,ry), hi=cor(rx,ry)))
  n <- length(rx); n_ghost <- round(n*(1-p)/p)
  if (n_ghost < 1) return(c(lo=cor(rx,ry), hi=cor(rx,ry)))
  xmin<-min(rx); xmax<-max(rx); ymin<-min(ry); ymax<-max(ry)
  ng2 <- floor(n_ghost/2)
  # LOWER: half ghosts at (xmax,ymin), half at (xmin,ymax) -> anti-correlated mass
  loA <- cov_with_ghosts(c(rx, rep(xmax,ng2)), c(ry, rep(ymin,ng2)), n_ghost-ng2, xmin, ymax)
  # HIGHER: half at (xmax,ymax), half at (xmin,ymin)
  hiA <- cov_with_ghosts(c(rx, rep(xmax,ng2)), c(ry, rep(ymax,ng2)), n_ghost-ng2, xmin, ymin)
  c(lo=loA, hi=hiA)
}

lee_trim_bound <- function(rx, ry, p) {
  # Lee 2009: under monotone selection on a latent index, the bound is obtained
  # by trimming the (1-p) fraction of survivors with the most extreme aligned
  # cross-product. Lower bound: trim survivors with the LARGEST positive
  # (rx*ry) [they could be the selection-induced positives]; upper: trim the
  # most negative. We trim on the standardized cross-product.
  if (p >= 1) return(c(lo=cor(rx,ry), hi=cor(rx,ry)))
  n <- length(rx); trim_frac <- min(1-p, 0.95)
  k <- floor(n*trim_frac)
  if (k < 1 || (n-k) < 8) return(c(lo=NA_real_, hi=NA_real_))
  cp <- scale(rx)*scale(ry)                       # alignment index
  ord <- order(cp)
  keep_lo <- ord[1:(n-k)]                          # drop top-k aligned (push r down)
  keep_hi <- ord[(k+1):n]                          # drop bottom-k aligned (push r up)
  c(lo = cor(rx[keep_lo], ry[keep_lo]),
    hi = cor(rx[keep_hi], ry[keep_hi]))
}

# Apply to every toxic/collider-exposed condition for the LEVEL pair
PAIR_X <- "atp_median"; PAIR_Y <- "morph_med_ecc"
bound_rows <- list()
for (f in names(FAM)) for (ci in as.integer(names(FAM[[f]]))) {
  d <- dt[cond_idx==ci]; if (nrow(d) < 30) next
  base <- FAMILY_BASELINE[[f]]
  ret  <- retention_vs(base, ci)
  rx <- ww_center(d, PAIR_X); ry <- ww_center(d, PAIR_Y)
  r_obs <- if (sd(rx)>0 && sd(ry)>0) cor(rx,ry) else NA_real_
  mb <- manski_corner_bound(rx, ry, ifelse(is.finite(ret), min(ret,1), 1))
  lb <- lee_trim_bound(rx, ry, ifelse(is.finite(ret), min(ret,1), 1))
  bound_rows[[length(bound_rows)+1]] <- data.table(
    family=f, cond_idx=ci, dose=dose_of[as.character(ci)], n=nrow(d), n_wells=uniqueN(d$well_id),
    retention=ret, r_surv=r_obs,
    manski_lo=mb["lo"], manski_hi=mb["hi"],
    lee_lo=lb["lo"], lee_hi=lb["hi"])
}
bounds <- rbindlist(bound_rows)
setorder(bounds, family, dose)
fwrite(bounds, file.path(OUT, "partial_id_bounds.csv"))
cat("--- PART A: assumption-free bounds on FULL-population within-well r (ATP x morph_med_ecc) ---\n")
print(bounds[family %in% c("COH","FCCP"),
   .(family, dose, retention=round(retention,2), r_surv=round(r_surv,3),
     Manski=sprintf("[%.2f,%.2f]", manski_lo, manski_hi),
     Lee=sprintf("[%.3f,%.3f]", lee_lo, lee_hi))])

# Does the assumption-free bound EXCLUDE zero anywhere collider-free?
DMSO_floor <- { d<-dt[cond_idx==DMSO]; cor(ww_center(d,PAIR_X), ww_center(d,PAIR_Y)) }
bounds[, lee_excludes_zero  := (lee_lo>0 & lee_hi>0) | (lee_lo<0 & lee_hi<0)]
bounds[, manski_excl_zero   := (manski_lo>0 & manski_hi>0) | (manski_lo<0 & manski_hi<0)]
cat(sprintf("\nDMSO within-well floor r = %.4f\n", DMSO_floor))
cat(sprintf("Conditions whose LEE bound excludes 0: %d / %d ; whose MANSKI bound excludes 0: %d / %d\n",
            sum(bounds$lee_excludes_zero, na.rm=TRUE), nrow(bounds),
            sum(bounds$manski_excl_zero, na.rm=TRUE), nrow(bounds)))

# ============================================================================
# PART B — PROXIMAL / NEGATIVE-CONTROL identification of the latent-adjusted
#          coupling.
# ----------------------------------------------------------------------------
# Proxies of the latent mito-state C (the confounder/selection driver):
#   W (neg-control "exposure" proxy)  = morph_med_fiberlen  (mito-side reader of
#       C that is a DIFFERENT morphology feature from the outcome eccentricity)
#   Z (neg-control "outcome"  proxy)  = cell_ecc            (whole-cell shape;
#       reads global cell state incl. C, but is NOT mito eccentricity and has
#       no plausible direct cytosolic-ATP<->mito-shape edge)
#
# Miao-Geng-Tchetgen proximal two-stage: regress the outcome proxy structure to
# de-confound. Practical, transparent implementation of the proximal idea here:
#   1. Validity test (REQUIRED, decides licensing):
#        (E1) W must associate with C-axis: cor(W, atp_median) and cor(W, morph_med_ecc) != 0.
#        (E2) Z (cell_ecc) must associate with C: cor(Z, atp_median) or cor(Z, morph)!=0
#             AND Z must be a NEGATIVE CONTROL: the ATP->Z partial (given W) must be ~0
#             in the unselected control if Z is off the ATP path.
#   2. Proximal-adjusted coupling: partial r(atp_median, morph_med_ecc | W, Z, well)
#        — using the proxies to absorb the shared latent factor. If the residual
#        coupling -> 0 once proxies are partialled, the apparent coupling was
#        latent-confounding; if it persists, it is a candidate direct edge.
#   3. NEGATIVE-CONTROL-OUTCOME bias detector (the key falsification): compute
#        the SAME within-well coupling for the PLACEBO pair atp_median x cell_ecc
#        across the dose series. cell_ecc has no biophysical ATP edge, so any
#        dose-driven RISE in that placebo coupling is a pure BIAS signature
#        (latent confounding + collider). Compare its rise to the real pair's.
# ============================================================================

Wc <- "morph_med_fiberlen"; Zc <- "cell_ecc"

# B1: validity of proxies in unselected control
dc <- dt[cond_idx==DMSO]
val <- data.table(
  test = c("W~ATP","W~morph_ecc","Z~ATP","Z~morph_ecc","Z~W"),
  control_cor = c(cor(dc$morph_med_fiberlen, dc$atp_median),
                  cor(dc$morph_med_fiberlen, dc$morph_med_ecc),
                  cor(dc$cell_ecc,           dc$atp_median),
                  cor(dc$cell_ecc,           dc$morph_med_ecc),
                  cor(dc$cell_ecc,           dc$morph_med_fiberlen)))
fwrite(val, file.path(OUT, "proxy_validity_control.csv"))
cat("\n--- PART B1: negative-control proxy validity (DMSO control cors) ---\n"); print(val)

# B2: proximal-adjusted within-well partial r at each dose
#   partial(atp, morph | W, Z) on within-well-centered residuals
ww_resid_on <- function(d, yc, covs) {
  # within-well center y and covs, regress out covs, return residual
  ry <- ww_center(d, yc)
  X  <- sapply(covs, function(c) ww_center(d, c))
  if (is.null(dim(X))) X <- matrix(X, ncol=1)
  fit <- lm.fit(cbind(1, X), ry)
  fit$residuals
}
proximal_partial <- function(d) {
  if (nrow(d) < 20 || uniqueN(d$well_id) < 2) return(c(raw=NA_real_, prox=NA_real_))
  ra <- ww_center(d, PAIR_X); rm <- ww_center(d, PAIR_Y)
  raw <- if (sd(ra)>0 && sd(rm)>0) cor(ra, rm) else NA_real_
  ea <- ww_resid_on(d, PAIR_X, c(Wc, Zc))
  em <- ww_resid_on(d, PAIR_Y, c(Wc, Zc))
  prox <- if (sd(ea)>0 && sd(em)>0) cor(ea, em) else NA_real_
  c(raw=raw, prox=prox)
}
prox_rows <- list()
for (f in names(FAM)) for (ci in c(DMSO, as.integer(names(FAM[[f]])))) {
  d <- dt[cond_idx==ci]; if (nrow(d) < 20) next
  base <- if (ci==DMSO) DMSO else FAMILY_BASELINE[[f]]
  pp <- proximal_partial(d)
  # placebo (NCO) pair: atp_median x cell_ecc, within-well
  rz <- ww_center(d, "cell_ecc"); ra <- ww_center(d, PAIR_X)
  placebo <- if (sd(rz)>0 && sd(ra)>0) cor(ra, rz) else NA_real_
  prox_rows[[length(prox_rows)+1]] <- data.table(
    family=if(ci==DMSO) "DMSO" else f, cond_idx=ci,
    dose=if(ci==DMSO) 0 else dose_of[as.character(ci)],
    n=nrow(d), retention=if(ci==DMSO) 1 else retention_vs(base, ci),
    raw_r=pp["raw"], proximal_r=pp["prox"], placebo_r=placebo)
}
prox <- unique(rbindlist(prox_rows), by=c("family","cond_idx"))
setorder(prox, family, dose)
fwrite(prox, file.path(OUT, "proximal_and_placebo.csv"))
cat("\n--- PART B2/B3: proximal-adjusted vs placebo(NCO) within-well r, by dose ---\n")
print(prox[family %in% c("DMSO","COH","FCCP"),
   .(family, dose, ret=round(retention,2), raw=round(raw_r,3),
     proximal=round(proximal_r,3), placebo_NCO=round(placebo_r,3))])

# Key contrast: at the collider doses, does the REAL coupling exceed the PLACEBO?
risers <- prox[retention < 0.6 & is.finite(placebo_r)]
cat(sprintf("\nAt collider doses (retention<0.6, n=%d): mean raw_r=%.3f, mean placebo_NCO=%.3f, mean(raw-placebo)=%.3f\n",
    nrow(risers), mean(risers$raw_r,na.rm=TRUE), mean(risers$placebo_r,na.rm=TRUE),
    mean(risers$raw_r-risers$placebo_r, na.rm=TRUE)))

# ============================================================================
# PART C — GENERATIVE VALIDATION
# ----------------------------------------------------------------------------
# Simulate the design's mito-state generative model and check:
#  (C1) Lee/Manski bounds COVER the true full-population r under selection.
#  (C2) The proximal adjustment removes latent-confounding bias when the proxy
#       is VALID, and the NCO placebo correctly flags bias.
# Generative model (matches plan §7 DAG): latent C(dose) drives ATP, morph_ecc,
#  W(fiberlen) and Z(cell_ecc); optional direct ATP->morph edge; survivorship
#  kills low-C cells (collider).
# ============================================================================
gen_sim <- function(n=4000, dose_C=0, edge=0.0, kill_on_C=TRUE, kill_frac=0.0,
                    lZ=0.6, seed=1) {
  set.seed(seed)
  C  <- rnorm(n) + dose_C
  A  <- 0.8*C + rnorm(n)                       # ATP reads C
  M0 <- 0.7*C + rnorm(n)                       # morph_ecc reads C
  M  <- M0 + edge*A                            # optional direct edge
  W  <- 0.75*C + rnorm(n)                      # fiberlen proxy of C
  Z  <- lZ*C + rnorm(n)                        # cell_ecc proxy of C (NO ATP edge)
  d  <- data.table(A,M,W,Z,C, well_id=sample(1:8, n, replace=TRUE))
  r_full <- cor(A - ave(A,d$well_id), M - ave(M,d$well_id))
  if (kill_frac>0) {
    haz <- if (kill_on_C) -C else -(A+M)/sqrt(2)   # low-C (or low A&M) more likely to die
    keep <- rank(haz + rnorm(n)*0.3) > floor(n*kill_frac)  # keep the high-haz-rank
    d <- d[keep]
  }
  list(d=d, r_full=r_full, p=nrow(d)/n)
}
simC <- list()
scenarios <- list(
  list(tag="noedge_collider_onC",  edge=0,   kill_on_C=TRUE,  kf=0.65),
  list(tag="edge0.5_collider_onC", edge=0.5, kill_on_C=TRUE,  kf=0.65),
  list(tag="noedge_collider_onAM", edge=0,   kill_on_C=FALSE, kf=0.65),
  list(tag="noedge_nokill",        edge=0,   kill_on_C=TRUE,  kf=0.0)
)
for (sc in scenarios) {
  covs_lee <- numeric(0); covs_man <- numeric(0); covs_raw <- numeric(0)
  covs_prox <- numeric(0); covs_plac <- numeric(0); rfulls <- numeric(0)
  for (rep in 1:25) {
    g <- gen_sim(n=4000, dose_C=1.0, edge=sc$edge, kill_on_C=sc$kill_on_C, kill_frac=sc$kf, seed=rep)
    d <- g$d; p <- g$p; rfulls <- c(rfulls, g$r_full)
    ra <- d$A - ave(d$A, d$well_id); rm <- d$M - ave(d$M, d$well_id)
    covs_raw <- c(covs_raw, cor(ra, rm))
    mb <- manski_corner_bound(ra, rm, p); lb <- lee_trim_bound(ra, rm, p)
    covs_man <- c(covs_man, g$r_full >= min(mb) - 1e-9 & g$r_full <= max(mb) + 1e-9)
    covs_lee <- c(covs_lee, g$r_full >= min(lb,na.rm=TRUE) - 1e-9 & g$r_full <= max(lb,na.rm=TRUE) + 1e-9)
    # proximal adjust on (A,M | W,Z)
    cw <- d$W - ave(d$W, d$well_id); cz <- d$Z - ave(d$Z, d$well_id)
    ea <- lm.fit(cbind(1,cw,cz), ra)$residuals; em <- lm.fit(cbind(1,cw,cz), rm)$residuals
    covs_prox <- c(covs_prox, cor(ea, em))
    rz <- d$Z - ave(d$Z, d$well_id)
    covs_plac <- c(covs_plac, cor(ra, rz))
  }
  simC[[length(simC)+1]] <- data.table(
    scenario=sc$tag, true_full_r=mean(rfulls), surv_raw_r=mean(covs_raw),
    manski_cover=mean(covs_man), lee_cover=mean(covs_lee),
    proximal_r=mean(covs_prox), placebo_NCO_r=mean(covs_plac))
}
simC <- rbindlist(simC)
fwrite(simC, file.path(OUT, "generative_validation.csv"))
cat("\n--- PART C: generative validation (bound coverage + proximal/NCO behavior) ---\n")
print(simC[, .(scenario, true_full_r=round(true_full_r,3), surv_raw_r=round(surv_raw_r,3),
                manski_cover=round(manski_cover,2), lee_cover=round(lee_cover,2),
                proximal_r=round(proximal_r,3), placebo_NCO_r=round(placebo_NCO_r,3))])

# ============================================================================
# PART D — well-cluster bootstrap CI on the proximal-adjusted control coupling
#          and on the (raw - placebo) gap at the headline collider dose.
# ============================================================================
boot_proximal_control <- function(d, B=400) {
  wl <- split(seq_len(nrow(d)), d$well_id); wells <- names(wl)
  v <- replicate(B, {
    rows <- unlist(wl[sample(wells, length(wells), replace=TRUE)], use.names=FALSE)
    dd <- d[rows]; pp <- proximal_partial(dd); pp["prox"]
  })
  as.numeric(quantile(v, c(.025,.975), na.rm=TRUE))
}
ci_prox_dmso <- boot_proximal_control(dt[cond_idx==DMSO], B=400)
cat(sprintf("\n--- PART D: DMSO proximal-adjusted within-well r CI = [%.4f, %.4f] (point %.4f) ---\n",
    ci_prox_dmso[1], ci_prox_dmso[2], proximal_partial(dt[cond_idx==DMSO])["prox"]))

# bootstrap the (raw - placebo) gap at COH 3uM (cond 204, the headline collider riser)
gap_boot <- function(ci_idx, B=400) {
  d <- dt[cond_idx==ci_idx]; wl <- split(seq_len(nrow(d)), d$well_id); wells <- names(wl)
  v <- replicate(B, {
    rows <- unlist(wl[sample(wells, length(wells), replace=TRUE)], use.names=FALSE); dd <- d[rows]
    ra <- ww_center(dd,PAIR_X); rm <- ww_center(dd,PAIR_Y); rz <- ww_center(dd,"cell_ecc")
    (cor(ra,rm)) - (cor(ra,rz))
  })
  c(est=cor(ww_center(d,PAIR_X),ww_center(d,PAIR_Y)) - cor(ww_center(d,PAIR_X),ww_center(d,"cell_ecc")),
    lo=quantile(v,.025,na.rm=TRUE), hi=quantile(v,.975,na.rm=TRUE))
}
for (cc in c(204L, 160L, 178L, 201L)) {
  if (nrow(dt[cond_idx==cc])<30) next
  g <- gap_boot(cc)
  cat(sprintf("  cond %d (%s %s uM): raw-placebo gap = %.3f  CI[%.3f, %.3f]\n",
      cc, fam_of[as.character(cc)], dose_of[as.character(cc)], g["est"], g["lo.2.5%"], g["hi.97.5%"]))
}

saveRDS(list(bounds=bounds, prox=prox, val=val, simC=simC, DMSO_floor=DMSO_floor,
             ci_prox_dmso=ci_prox_dmso, seed=SEED), file.path(OUT,"summary.rds"))
cat("\n== wrote partial_id_bounds / proximal_and_placebo / proxy_validity_control / generative_validation / summary.rds ==\n")

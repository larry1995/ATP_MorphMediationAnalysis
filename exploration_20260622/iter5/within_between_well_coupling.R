#!/usr/bin/env Rscript
# iter5: WITHIN- vs BETWEEN-WELL variance decomposition of the ATP<->morphology coupling.
#
# WHY THIS IS NEW (vs iter1-4): every prior coupling estimate POOLED all cells in a condition
# into a single (plate-centered) partial r. That pooled r mixes two structurally different
# covariances:
#   (i)  WITHIN-WELL covariance: cells in the SAME well (same drug, same dose, same plate,
#        same field-of-view, same imaging session) -> the only level at which a genuine
#        PER-CELL biophysical ATP<->morph edge can live. If low-ATP cells fragment their mito,
#        that shows up as cells within a well co-varying.
#   (ii) BETWEEN-WELL covariance: whole wells differ in mean ATP and mean morphology. This level
#        is dominated by (a) well/batch nuisance (focus, seeding density, plate-position) and
#        (b) the SURVIVORSHIP COLLIDER, which acts partly between wells (wells that lost more
#        cells are shifted in BOTH mean ATP and mean morph -> a between-well correlation with
#        NO per-cell edge).
#
# A real cell-level edge MUST appear within-well. A collider/batch artifact contaminates the
# between-well level. So decomposing the coupling cleanly SEPARATES the identifying signal
# (within) from the dominant confound (between) -- something a single pooled r cannot do.
#
# DESIGN:
#  - DMSO control: 66 wells x ~900 cells = the unselected, collider-free reference. The within-well
#    coupling here is the cleanest possible estimate of a per-cell edge floor.
#  - Pre-cliff COH/Doxa/MIC doses (retention>0.6): test whether ANY within-well coupling EXCESS
#    over the control floor survives where the collider sim says |induced r|<0.1.
#  - Post-cliff COH high doses (retention<0.45): demonstrate that the within-well coupling does
#    NOT inflate the way the pooled r did -> attributing the iter4 high-dose "signal" to between.
#
# CALIBRATION / FALSIFICATION:
#  - well-cluster bootstrap CI on within-well r AND between-well r (B=2000) for DMSO.
#  - within-plate well-label PERMUTATION null (shuffle which cell belongs to which well, within
#    plate) -> destroys any real within-well structure, gives the H0 for within-well r.
#  - generative sim: (a) pure per-cell edge (no batch) -> within>0, between~edge-driven;
#    (b) pure between-well batch confound (no edge) -> within~0, between>0;
#    (c) survivorship collider (edge=0, opposite-sign hazard at retention 0.35) -> shows where
#        the induced coupling lands (within vs between).
#  - sensor saturation guard (desat <2.9) and area/mean leakage (use both LEVEL and residual pairs).
#
# Decisive claim attempted: if the per-cell edge is real, within-well r > 0 in the collider-free
# control and STABLE across pre-cliff doses; the between-well r carries the artifact. If within-well
# r ~ 0 in control, that BOUNDS the maximum collider-free per-cell coupling at the within level.

suppressPackageStartupMessages({ library(data.table) })
RNGkind("L'Ecuyer-CMRG"); SEED <- 20260622L; set.seed(SEED)
Sys.setenv(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2")

ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
META <- file.path(ROOT, "MetaData"); OUT <- file.path(ROOT, "exploration_20260622/iter5")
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
NEEDED  <- sort(unique(c(DMSO, .idx_all)))
SAT_CEIL <- 2.9
FAMILY_BASELINE <- c(FCCP = 1L, COH = DMSO, MIC = DMSO, Doxa = DMSO)

# ============================ load ============================
obj <- fread(file.path(META, "chronic-single-cell_objects.csv"), showProgress = FALSE)
setnames(obj, CLEAN)
dt <- obj[cond_idx %in% NEEDED]
dt[, plate := factor(plate_idx, levels = 1:3, labels = c("DST1","DST2","DST3"))]
dt <- dt[is.finite(atp_median) & is.finite(atp_mean) & is.finite(morph_med_ecc) &
         is.finite(morph_var_ecc) & is.finite(cell_area)]

# Residualize within each family's matched baseline (same recipe as canonical script 04).
dt[, atp_var_resid := NA_real_]
dt[, morph_var_ecc_resid := NA_real_]
for (f in names(FAM)) {
  bdat <- dt[cond_idx == FAMILY_BASELINE[[f]]]
  fit  <- lm(atp_var ~ atp_mean + cell_area, data = bdat)
  mfit <- lm(morph_var_ecc ~ morph_med_ecc + cell_area, data = bdat)
  ids <- as.integer(names(FAM[[f]]))
  dt[cond_idx %in% ids, atp_var_resid := atp_var - predict(fit, newdata = .SD), .SDcols=c("atp_mean","cell_area")]
  dt[cond_idx %in% ids, morph_var_ecc_resid := morph_var_ecc - predict(mfit, newdata=.SD), .SDcols=c("morph_med_ecc","cell_area")]
}
# DMSO baseline residuals (its own baseline = itself)
{
  bdat <- dt[cond_idx == DMSO]
  fit  <- lm(atp_var ~ atp_mean + cell_area, data = bdat)
  mfit <- lm(morph_var_ecc ~ morph_med_ecc + cell_area, data = bdat)
  dt[cond_idx == DMSO, atp_var_resid := atp_var - predict(fit, newdata=.SD), .SDcols=c("atp_mean","cell_area")]
  dt[cond_idx == DMSO, morph_var_ecc_resid := morph_var_ecc - predict(mfit, newdata=.SD), .SDcols=c("morph_med_ecc","cell_area")]
}
dt[, atp_desat := ifelse(atp_median >= SAT_CEIL, NA_real_, atp_median)]

# retention per condition (matched per-well, vs its family baseline, avg over plates)
ppw <- dt[, .(cpw = .N / uniqueN(well_id)), by = .(cond_idx, plate)]
retention_of <- function(ci) {
  f <- if (ci == DMSO) "COH" else fam_of[as.character(ci)]
  bi <- FAMILY_BASELINE[[f]]
  if (ci == bi) return(1.0)
  st <- merge(ppw[cond_idx==ci, .(plate, p=cpw)], ppw[cond_idx==bi, .(plate, b=cpw)], by="plate")
  if (!nrow(st)) return(NA_real_); mean(st$p / st$b)
}

# ====================================================================================
# CORE: within-well vs between-well decomposition of cor(x,y) within a condition.
# Group-mean decomposition of the cross-product (ANOVA-style):
#   total_cov  = cov(x,y)                              [pooled, = what iter1-4 used after plate-centering]
#   between_cov= cov(wellmean_x, wellmean_y) weighted by well n   (variation of well MEANS)
#   within_cov = mean over wells of within-well cov(x,y)          (variation AROUND well means)
# and analogously for variances -> within_r and between_r are honest correlations at each level.
# We plate-center FIRST (remove plate main effect, as canonical), then decompose by well.
# ====================================================================================
decomp_coupling <- function(d, xc, yc, desat = FALSE) {
  d <- d[is.finite(get(xc)) & is.finite(get(yc))]
  if (desat) d <- d[is.finite(get(xc))]  # xc already desat NA-handled by caller
  if (nrow(d) < 30 || uniqueN(d$well_id) < 2) return(NULL)
  x <- d[[xc]]; y <- d[[yc]]; p <- d$plate; w <- d$well_id
  # plate-center (exact removal of plate main effect)
  if (uniqueN(p) > 1) { x <- x - ave(x, p); y <- y - ave(y, p) }
  D <- data.table(x=x, y=y, w=w)
  # well-level means (after plate-centering)
  wm <- D[, .(mx=mean(x), my=mean(y), n=.N,
              wcxy=if (.N>2) sum((x-mean(x))*(y-mean(y))) else 0,
              wcxx=if (.N>2) sum((x-mean(x))^2) else 0,
              wcyy=if (.N>2) sum((y-mean(y))^2) else 0), by=w]
  N <- nrow(D)
  # WITHIN: pooled within-well sums of squares/products -> pooled within-well correlation
  Wxy <- sum(wm$wcxy); Wxx <- sum(wm$wcxx); Wyy <- sum(wm$wcyy)
  within_r <- if (Wxx>0 && Wyy>0) Wxy / sqrt(Wxx*Wyy) else NA_real_
  # BETWEEN: n-weighted covariance of well means
  gmx <- sum(wm$mx*wm$n)/N; gmy <- sum(wm$my*wm$n)/N
  Bxy <- sum(wm$n*(wm$mx-gmx)*(wm$my-gmy))
  Bxx <- sum(wm$n*(wm$mx-gmx)^2); Byy <- sum(wm$n*(wm$my-gmy)^2)
  between_r <- if (Bxx>0 && Byy>0) Bxy / sqrt(Bxx*Byy) else NA_real_
  # POOLED (sanity: total cov = within + between sums)
  pooled_r <- (Wxy+Bxy)/sqrt((Wxx+Bxx)*(Wyy+Byy))
  list(within_r=within_r, between_r=between_r, pooled_r=pooled_r,
       n=N, nwells=nrow(wm),
       within_frac_xvar=Wxx/(Wxx+Bxx), within_frac_yvar=Wyy/(Wyy+Byy),
       well_means=wm)
}

# ============================ Part A: DMSO control decomposition (collider-free reference) ============================
PAIRS <- list(
  list(x="atp_median",        y="morph_med_ecc",       desat=FALSE, tag="ATPlevel_x_morphMedEcc"),
  list(x="atp_desat",         y="morph_med_ecc",       desat=TRUE,  tag="ATPdesat_x_morphMedEcc"),
  list(x="atp_var_resid",     y="morph_var_ecc_resid", desat=FALSE, tag="ATPvarResid_x_morphVarEccResid"),
  list(x="atp_median",        y="morph_var_ecc",       desat=FALSE, tag="ATPlevel_x_morphVarEcc")
)
ctrl <- dt[cond_idx == DMSO]
A_rows <- list()
ctrl_decomp_cache <- list()
for (pr in PAIRS) {
  dd <- if (pr$desat) ctrl[is.finite(atp_desat)] else ctrl
  xc <- if (pr$desat) "atp_desat" else pr$x
  res <- decomp_coupling(dd, xc, pr$y)
  ctrl_decomp_cache[[pr$tag]] <- res
  A_rows[[pr$tag]] <- data.table(pair=pr$tag, within_r=res$within_r, between_r=res$between_r,
                                 pooled_r=res$pooled_r, n=res$n, nwells=res$nwells,
                                 within_frac_xvar=res$within_frac_xvar, within_frac_yvar=res$within_frac_yvar)
}
A <- rbindlist(A_rows)
fwrite(A, file.path(OUT, "dmso_decomposition.csv"))

# ---- well-cluster bootstrap CI for the headline pair (resample wells with replacement) ----
boot_decomp_ci <- function(d, xc, yc, B=2000) {
  wl <- split(seq_len(nrow(d)), d$well_id); wells <- names(wl)
  wr <- br <- pr <- numeric(B)
  for (b in seq_len(B)) {
    rows <- unlist(wl[sample(wells, length(wells), replace=TRUE)], use.names=FALSE)
    r <- decomp_coupling(d[rows], xc, yc)
    wr[b] <- if (is.null(r)) NA_real_ else r$within_r
    br[b] <- if (is.null(r)) NA_real_ else r$between_r
    pr[b] <- if (is.null(r)) NA_real_ else r$pooled_r
  }
  list(within=quantile(wr, c(.025,.5,.975), na.rm=TRUE),
       between=quantile(br, c(.025,.5,.975), na.rm=TRUE),
       pooled=quantile(pr, c(.025,.5,.975), na.rm=TRUE))
}
ci_head <- boot_decomp_ci(ctrl, "atp_median", "morph_med_ecc", B=2000)
ci_disp <- boot_decomp_ci(ctrl, "atp_var_resid", "morph_var_ecc_resid", B=2000)
CI <- rbindlist(list(
  data.table(pair="ATPlevel_x_morphMedEcc", level="within",  lo=ci_head$within[1], med=ci_head$within[2], hi=ci_head$within[3]),
  data.table(pair="ATPlevel_x_morphMedEcc", level="between", lo=ci_head$between[1], med=ci_head$between[2], hi=ci_head$between[3]),
  data.table(pair="ATPlevel_x_morphMedEcc", level="pooled",  lo=ci_head$pooled[1], med=ci_head$pooled[2], hi=ci_head$pooled[3]),
  data.table(pair="ATPvarResid_x_morphVarEccResid", level="within",  lo=ci_disp$within[1], med=ci_disp$within[2], hi=ci_disp$within[3]),
  data.table(pair="ATPvarResid_x_morphVarEccResid", level="between", lo=ci_disp$between[1], med=ci_disp$between[2], hi=ci_disp$between[3]),
  data.table(pair="ATPvarResid_x_morphVarEccResid", level="pooled",  lo=ci_disp$pooled[1], med=ci_disp$pooled[2], hi=ci_disp$pooled[3])
))
fwrite(CI, file.path(OUT, "dmso_bootstrap_ci.csv"))

# ---- within-plate well-label permutation null on within-well r (destroy real within-well structure) ----
# Shuffle the well_id labels among cells WITHIN each plate -> wells become random cell groups of the
# same sizes, so any genuine within-well co-structure is destroyed; H0 for within_r.
perm_within_null <- function(d, xc, yc, B=500) {
  d <- d[is.finite(get(xc)) & is.finite(get(yc))]
  obs <- decomp_coupling(d, xc, yc)$within_r
  null_w <- numeric(B)
  for (b in seq_len(B)) {
    dp <- copy(d)
    # proper within-plate shuffle of well labels: permute well_id among cells inside each plate.
    # ave() applies sample() within each plate group, returning a same-length reshuffled vector.
    dp[, well_id := ave(well_id, plate, FUN=function(v) sample(v))]
    r <- decomp_coupling(dp, xc, yc)
    null_w[b] <- if (is.null(r)) NA_real_ else r$within_r
  }
  list(obs=obs, null_mean=mean(null_w, na.rm=TRUE), null_sd=sd(null_w, na.rm=TRUE),
       p_two=mean(abs(null_w) >= abs(obs), na.rm=TRUE))
}
pn_head <- perm_within_null(ctrl, "atp_median", "morph_med_ecc", B=500)
pn_disp <- perm_within_null(ctrl, "atp_var_resid", "morph_var_ecc_resid", B=500)
PN <- rbindlist(list(
  data.table(pair="ATPlevel_x_morphMedEcc", obs_within_r=pn_head$obs, null_mean=pn_head$null_mean, null_sd=pn_head$null_sd, perm_p=pn_head$p_two),
  data.table(pair="ATPvarResid_x_morphVarEccResid", obs_within_r=pn_disp$obs, null_mean=pn_disp$null_mean, null_sd=pn_disp$null_sd, perm_p=pn_disp$p_two)
))
fwrite(PN, file.path(OUT, "within_well_permutation_null.csv"))

# ============================ Part B: dose-resolved within vs between (all families) ============================
B_rows <- list()
for (ci in NEEDED) {
  if (ci == DMSO) { fam <- "DMSO"; dose <- 0 } else { fam <- fam_of[as.character(ci)]; dose <- dose_of[as.character(ci)] }
  d <- dt[cond_idx == ci]
  if (nrow(d) < 30) next
  ret <- retention_of(ci)
  for (pr in PAIRS) {
    dd <- if (pr$desat) d[is.finite(atp_desat)] else d
    xc <- if (pr$desat) "atp_desat" else pr$x
    res <- decomp_coupling(dd, xc, pr$y)
    if (is.null(res)) next
    B_rows[[length(B_rows)+1]] <- data.table(
      cond_idx=ci, family=fam, dose=dose, pair=pr$tag,
      n=res$n, nwells=res$nwells, retention=ret,
      within_r=res$within_r, between_r=res$between_r, pooled_r=res$pooled_r,
      within_frac_xvar=res$within_frac_xvar)
  }
}
Bdt <- rbindlist(B_rows)
setorder(Bdt, pair, family, dose)
fwrite(Bdt, file.path(OUT, "dose_resolved_decomposition.csv"))

# Collider diagnostic: regress |within_r| and |between_r| on 1/retention across stressed conditions.
# If the high-dose coupling is a between-well collider, |between_r| ~ 1/retention strongly while
# |within_r| stays flat. If a real per-cell edge, within_r tracks dose independent of retention.
collider_level_test <- function(Bdt, tag) {
  s <- Bdt[pair==tag & is.finite(retention) & retention>0]
  s[, invret := 1/retention]
  fw <- lm(abs(within_r) ~ invret, data=s); fb <- lm(abs(between_r) ~ invret, data=s)
  data.table(pair=tag,
             within_slope_invret=coef(fw)[2], within_p=summary(fw)$coefficients[2,4], within_R2=summary(fw)$r.squared,
             between_slope_invret=coef(fb)[2], between_p=summary(fb)$coefficients[2,4], between_R2=summary(fb)$r.squared,
             cor_within_invret=cor(abs(s$within_r), s$invret), cor_between_invret=cor(abs(s$between_r), s$invret))
}
CL <- rbindlist(lapply(c("ATPlevel_x_morphMedEcc","ATPvarResid_x_morphVarEccResid"), function(t) collider_level_test(Bdt, t)))
fwrite(CL, file.path(OUT, "collider_level_attribution.csv"))

# Pre-cliff bound: among retention>0.6 conditions, what is the max within-well coupling EXCESS
# over the DMSO within-well floor? (the collider-free direct-edge bound)
precliff_bound <- function(Bdt, tag) {
  floor_w <- Bdt[pair==tag & family=="DMSO", within_r]
  s <- Bdt[pair==tag & retention>0.6 & family!="DMSO"]
  data.table(pair=tag, dmso_within_floor=floor_w,
             n_precliff_conds=nrow(s),
             max_within_excess=max(s$within_r - floor_w, na.rm=TRUE),
             mean_within_excess=mean(s$within_r - floor_w, na.rm=TRUE),
             max_abs_within=max(abs(s$within_r), na.rm=TRUE))
}
PB <- rbindlist(lapply(c("ATPlevel_x_morphMedEcc","ATPvarResid_x_morphVarEccResid"), function(t) precliff_bound(Bdt, t)))
fwrite(PB, file.path(OUT, "precliff_within_bound.csv"))

# ============================ Part C: generative validation ============================
# Simulate cells in 66 wells x ~900 cells/well under 3 generators; verify the decomposition
# distinguishes them. Latent mito-state C_cell ~ N(0,1) per cell; ATP=lA*C+eA, M=lM*C+eM (common
# cause, NO direct edge => within_r set by lA*lM/(...) shared per-cell factor, between_r set by
# well-level shifts). Then add the three structures:
#   G_edge : add a DIRECT per-cell edge M += beta*ATP_noise component (within-well co-structure NOT
#            via the shared latent) -> elevates within_r ABOVE the common-cause floor.
#   G_batch: add a WELL-level shared shift to both ATP and M (focus/seeding) -> elevates between_r
#            with within_r unchanged.
#   G_collider: edge=0, opposite-sign hazard (keep cells with high (lowATP OR fragmented)=die),
#            retention 0.35 -> see which LEVEL the induced coupling lands on.
sim_one <- function(nwell=66, ncell=900, lA=0.8, lM=-0.8, beta_edge=0, batch_sd=0, collider=FALSE, keep=1.0) {
  well <- rep(seq_len(nwell), each=ncell)
  Ccell <- rnorm(nwell*ncell)
  eA <- rnorm(nwell*ncell, sd=0.6); eM <- rnorm(nwell*ncell, sd=0.6)
  ATP <- lA*Ccell + eA
  Mraw <- lM*Ccell + eM
  # direct per-cell edge: M depends on the cell's PRIVATE ATP noise (eA), not via shared C
  M <- Mraw + beta_edge*eA
  if (batch_sd>0) {
    wsA <- rnorm(nwell, sd=batch_sd)[well]; wsM <- rnorm(nwell, sd=batch_sd)[well]
    ATP <- ATP + wsA; M <- M + wsM
  }
  d <- data.table(well_id=paste0("w",well), plate=factor("DST1"), x=ATP, y=M)
  if (collider) {
    # opposite-sign hazard: cells with low ATP OR high M (fragmented) more likely to die
    haz <- (-ATP) + (M)            # large => more likely die
    pr_keep <- plogis(-(haz - quantile(haz, 1-keep))/sd(haz))  # tune to ~keep fraction
    d <- d[runif(.N) < pr_keep]
  }
  decomp_coupling(d, "x", "y")
}
set.seed(20260622L)
sim_rows <- list()
reps <- 40
for (g in c("common_cause","direct_edge","batch_confound","collider")) {
  wr <- br <- pr <- numeric(reps)
  for (i in seq_len(reps)) {
    r <- switch(g,
      common_cause   = sim_one(beta_edge=0,   batch_sd=0),
      direct_edge    = sim_one(beta_edge=0.5, batch_sd=0),
      batch_confound = sim_one(beta_edge=0,   batch_sd=0.5),
      collider       = sim_one(beta_edge=0,   batch_sd=0, collider=TRUE, keep=0.35))
    wr[i] <- r$within_r; br[i] <- r$between_r; pr[i] <- r$pooled_r
  }
  sim_rows[[g]] <- data.table(generator=g,
    within_r=mean(wr), within_sd=sd(wr),
    between_r=mean(br), between_sd=sd(br),
    pooled_r=mean(pr), pooled_sd=sd(pr))
}
SIM <- rbindlist(sim_rows)
fwrite(SIM, file.path(OUT, "generative_validation.csv"))

# ============================ summary ============================
summary <- list(
  dmso_decomp=A, dmso_ci=CI, perm_null=PN,
  dose_decomp=Bdt, collider_attrib=CL, precliff_bound=PB, sim=SIM,
  seed=SEED)
saveRDS(summary, file.path(OUT, "summary.rds"))

cat("\n================ DMSO CONTROL DECOMPOSITION ================\n"); print(A)
cat("\n---- bootstrap CIs (DMSO) ----\n"); print(CI)
cat("\n---- within-well permutation null ----\n"); print(PN)
cat("\n================ COLLIDER LEVEL ATTRIBUTION ================\n"); print(CL)
cat("\n================ PRE-CLIFF WITHIN-WELL BOUND ==============\n"); print(PB)
cat("\n================ GENERATIVE VALIDATION ====================\n"); print(SIM)
cat("\n---- dose-resolved (headline level pair) ----\n")
print(Bdt[pair=="ATPlevel_x_morphMedEcc", .(family,dose,retention,within_r,between_r,pooled_r,nwells)])
cat("\n---- dose-resolved (dispersion-resid pair) ----\n")
print(Bdt[pair=="ATPvarResid_x_morphVarEccResid", .(family,dose,retention,within_r,between_r,pooled_r,nwells)])
cat("\nDONE iter5\n")

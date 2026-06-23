#!/usr/bin/env Rscript
# ============================================================================
# ROUND 1 — Subpopulation / mixture coupling
# ----------------------------------------------------------------------------
# HYPOTHESIS: the weak BULK control coupling (symmetric partial r ~ 0.067,
# r^2 < 0.5%) is a *diluted average*. If ATP<->morphology coupling is a
# property of a STRESSED subpopulation (low ATP level, fragmented/high-ecc-
# variance mito) and absent in healthy cells, then a single bulk Pearson r
# under-states it. Test: cluster DMSO control cells, measure within-cluster
# partial r(atp_var_resid, morph_var_ecc_resid | plate). Does any cluster
# carry markedly stronger coupling than bulk?
#
# RUTHLESS CONTROLS (a localized signal is worthless if it is an artifact):
#   (A) Sensor saturation: is the "coupled" cluster just near-ceiling ATP cells
#       (atp_median >= 2.9)? Re-test with saturated cells removed.
#   (B) Size/mean leakage: residuals already remove atp_mean+cell_area &
#       morph_med_ecc+cell_area on the BASELINE fit; verify cluster coupling
#       is not driven by residual mean/area gradients WITHIN the cluster
#       (refit residuals within-cluster as a stricter check).
#   (C) Survivorship/collider: DMSO control = unselected (high survival), so a
#       within-control subpopulation signal is NOT collider-induced. Confirm by
#       also running the analysis on a high-survival drug point for replication.
#   (D) Overfitting / cluster-count fishing: pre-commit to k in {2,3,4}; report
#       ALL; bootstrap (well-cluster) the strongest within-cluster r to see if
#       its separation from bulk survives resampling. Permutation null: shuffle
#       morph residuals across cells within plate, recompute the max within-
#       cluster |r| over k -> calibrated "is any cluster coupling beyond chance".
#   (E) Mixture-induced spurious r: clustering on variables correlated with the
#       coupling pair can manufacture within-cluster correlation. Guard: cluster
#       on a SEPARATE feature set (cell_area, atp_median level, morph_med_ecc
#       level, fiber length) NOT on the residual pair being correlated.
# ============================================================================

suppressPackageStartupMessages({ library(data.table) })
RNGkind("L'Ecuyer-CMRG"); SEED <- 20260622L; set.seed(SEED)

ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
META <- file.path(ROOT, "MetaData")
OUT  <- file.path(ROOT, "exploration_20260622", "iter1")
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
SAT_CEIL <- 2.9

# ------------------------------------------------------------------ load
obj <- fread(file.path(META, "chronic-single-cell_objects.csv"), showProgress = FALSE)
setnames(obj, CLEAN)
obj[, plate := factor(plate_idx, levels = 1:3, labels = c("DST1","DST2","DST3"))]
obj <- obj[is.finite(atp_median) & is.finite(atp_mean) & is.finite(atp_var) &
           is.finite(morph_var_ecc) & is.finite(morph_med_ecc) & is.finite(cell_area)]

# residualize helper: fit nuisance on a 'fit_dat', predict residuals on 'dat'
add_resid <- function(dat, fit_dat) {
  fA <- lm(atp_var ~ atp_mean + cell_area, data = fit_dat)
  fM <- lm(morph_var_ecc ~ morph_med_ecc + cell_area, data = fit_dat)
  dat <- copy(dat)
  dat[, atp_var_resid := atp_var - predict(fA, newdata = .SD), .SDcols = c("atp_mean","cell_area")]
  dat[, morph_var_ecc_resid := morph_var_ecc - predict(fM, newdata = .SD),
      .SDcols = c("morph_med_ecc","cell_area")]
  dat
}

# plate-controlled partial correlation
pcor_plate <- function(d, xc, yc) {
  if (nrow(d) < 5) return(NA_real_)
  x <- d[[xc]]; y <- d[[yc]]; p <- d$plate
  if (uniqueN(p) > 1) { rx <- x - ave(x, p); ry <- y - ave(y, p) } else { rx <- x - mean(x); ry <- y - mean(y) }
  if (sd(rx) == 0 || sd(ry) == 0) return(NA_real_)
  cor(rx, ry)
}

# ============================================================================
# PART 1 — control (DMSO, cond_idx 3): bulk vs within-cluster coupling
# ============================================================================
ctrl <- obj[cond_idx == DMSO]
ctrl <- add_resid(ctrl, ctrl)                 # baseline-internal residuals (honest within-DMSO)
cat(sprintf("DMSO control: %d cells, %d wells\n", nrow(ctrl), uniqueN(ctrl$well_id)))

XA <- "atp_var_resid"; YM <- "morph_var_ecc_resid"
bulk_r <- pcor_plate(ctrl, XA, YM)
# also the raw (uncorrected) coupling for reference
bulk_r_raw <- pcor_plate(ctrl, "atp_var", "morph_var_ecc")
cat(sprintf("BULK control partial r (symmetric resid): %.4f  (r^2=%.4f%%)\n",
            bulk_r, 100*bulk_r^2))
cat(sprintf("BULK control partial r (RAW var x var):    %.4f\n", bulk_r_raw))

# --- cluster on a SEPARATE feature set (levels + size + fiber length), NOT the residual pair.
clust_feats <- c("atp_median","morph_med_ecc","cell_area","morph_med_fiberlen","cell_ecc")
# z-score features (robust: subtract median, divide by mad) within plate to avoid plate driving clusters
Z <- ctrl[, lapply(.SD, function(v){ m <- ave(v, plate, FUN = median); s <- ave(v, plate, FUN = mad)
                                     s[s==0] <- 1; (v - m)/s }), .SDcols = clust_feats]
Zmat <- as.matrix(Z)

cluster_report <- list()
for (k in c(2,3,4)) {
  set.seed(SEED + k)
  km <- kmeans(Zmat, centers = k, nstart = 25, iter.max = 100)
  ctrl[[paste0("cl", k)]] <- km$cluster
  for (cl in seq_len(k)) {
    dcl <- ctrl[get(paste0("cl", k)) == cl]
    r_cl <- pcor_plate(dcl, XA, YM)
    # within-cluster STRICT residuals: refit nuisance inside the cluster (controls B)
    dcl2 <- add_resid(dcl, dcl)
    r_cl_strict <- pcor_plate(dcl2, XA, YM)
    # de-saturated re-test (control A)
    dns <- dcl[atp_median < SAT_CEIL]
    r_cl_nosat <- if (nrow(dns) > 20) pcor_plate(add_resid(dns, dns), XA, YM) else NA_real_
    cluster_report[[length(cluster_report)+1]] <- data.table(
      k = k, cluster = cl, n = nrow(dcl), n_wells = uniqueN(dcl$well_id),
      atp_median_mean = mean(dcl$atp_median),
      morph_var_ecc_mean = mean(dcl$morph_var_ecc),
      morph_med_ecc_mean = mean(dcl$morph_med_ecc),
      cell_area_mean = mean(dcl$cell_area),
      sat_frac = mean(dcl$atp_median >= SAT_CEIL),
      r_within = r_cl, r_within_strict = r_cl_strict, r_within_nosat = r_cl_nosat)
  }
}
cluster_dt <- rbindlist(cluster_report)
cluster_dt[, abs_r := abs(r_within)]
setorder(cluster_dt, k, -abs_r)
fwrite(cluster_dt, file.path(OUT, "control_cluster_coupling.csv"))
cat("\n--- control within-cluster coupling (sep-feature clustering) ---\n")
print(cluster_dt[, .(k, cluster, n, atp=round(atp_median_mean,2),
                     morphVar=round(morph_var_ecc_mean,4), satF=round(sat_frac,3),
                     r=round(r_within,4), r_strict=round(r_within_strict,4),
                     r_nosat=round(r_within_nosat,4))])

# ============================================================================
# PART 2 — is the strongest cluster coupling beyond chance? (control D)
# Permutation (RESTRICTED, respecting well clustering): within each WELL shuffle
# morph_var_ecc_resid across that well's cells, recompute the MAX |within-cluster r|
# over the k=3 partition. 500 perms. (Shuffling by=plate would also destroy well-level
# covariation -> anti-conservative null -> spurious significance, since cells nest in wells.)
# ============================================================================
k_perm <- 3
ctrl[, clP := get(paste0("cl", k_perm))]
obs_max <- max(sapply(seq_len(k_perm), function(cl)
  abs(pcor_plate(ctrl[clP==cl], XA, YM))), na.rm = TRUE)

perm_max <- function() {
  cc <- copy(ctrl)
  cc[, ym_perm := sample(get(YM)), by = well_id]   # restricted: break the WITHIN-WELL ATP-morph link while preserving each well's morph + the between-well structure (by=plate would be anti-conservative for nested cells)
  # SAME statistic as obs_max: max over clusters of ABS(within-cluster r).
  # (Bug fixed: previously took |max(signed r)| -> a different, anti-conservative
  #  statistic that misses strong NEGATIVE within-cluster couplings.)
  max(sapply(seq_len(k_perm), function(cl){
    d <- cc[clP==cl]; abs(pcor_plate(d, XA, "ym_perm")) }), na.rm = TRUE)
}
NPERM <- 500
perm_dist <- replicate(NPERM, perm_max())
p_perm <- (1 + sum(perm_dist >= obs_max)) / (NPERM + 1)
cat(sprintf("\nPermutation (k=3): observed max|within-cluster r| = %.4f ; perm null 95th pct = %.4f ; p = %.4f\n",
            obs_max, quantile(perm_dist, .95), p_perm))

# ============================================================================
# PART 3 — well-cluster bootstrap of the gap (strongest cluster r minus bulk r)
# Resample wells with replacement (control D: cluster-robust uncertainty),
# re-derive k=3 clusters, recompute strongest |r| and bulk r, report the GAP.
# ============================================================================
wl <- split(seq_len(nrow(ctrl)), ctrl$well_id); wells <- names(wl)
boot_gap <- function() {
  rows <- unlist(wl[sample(wells, length(wells), replace = TRUE)], use.names = FALSE)
  bb <- ctrl[rows]
  bb <- add_resid(bb, bb)
  Zb <- bb[, lapply(.SD, function(v){ m <- ave(v, plate, FUN = median); s <- ave(v, plate, FUN = mad)
                                      s[s==0] <- 1; (v - m)/s }), .SDcols = clust_feats]
  km <- tryCatch(kmeans(as.matrix(Zb), centers = 3, nstart = 5, iter.max = 50), error=function(e) NULL)
  if (is.null(km)) return(c(NA,NA,NA))
  bb[, clb := km$cluster]
  rs <- sapply(1:3, function(cl) pcor_plate(bb[clb==cl], XA, YM))
  bulk <- pcor_plate(bb, XA, YM)
  strongest <- rs[which.max(abs(rs))]
  c(strongest = strongest, bulk = bulk, gap = abs(strongest) - abs(bulk))
}
NB <- 300
bm <- t(replicate(NB, boot_gap()))
bm <- bm[is.finite(bm[,3]), , drop = FALSE]
gap_ci <- quantile(bm[,3], c(.025,.5,.975), na.rm = TRUE)
strong_ci <- quantile(abs(bm[,1]), c(.025,.5,.975), na.rm = TRUE)
cat(sprintf("\nBootstrap (%d well-resamples): strongest |r| median=%.4f CI[%.4f,%.4f]\n",
            nrow(bm), strong_ci[2], strong_ci[1], strong_ci[3]))
cat(sprintf("Bootstrap GAP (strongest - bulk) median=%.4f CI[%.4f,%.4f]  (excludes 0? %s)\n",
            gap_ci[2], gap_ci[1], gap_ci[3], gap_ci[1] > 0))

# ============================================================================
# PART 4 — replication on a HIGH-survival drug point (control C: not collider)
# Use COH-SR4 0.3 uM (cond 87, survival ~0.98) and a low-survival point
# (COH 3 uM cond 204, survival ~0.35) to see if subpop coupling appears only
# under selection (=> collider) or is present without selection (=> real-ish).
# ============================================================================
rep_targets <- list(
  list(name="COH_0.3uM_highsurv", idx=87L),
  list(name="COH_1uM",            idx=8L),
  list(name="COH_3uM_lowsurv",    idx=204L),
  list(name="MIC_top_10uM",       idx=15L)
)
rep_rows <- list()
for (rt in rep_targets) {
  d <- obj[cond_idx == rt$idx]
  if (nrow(d) < 60) next
  d <- add_resid(d, d)
  Zd <- d[, lapply(.SD, function(v){ m <- ave(v, plate, FUN = median); s <- ave(v, plate, FUN = mad)
                                     s[s==0] <- 1; (v - m)/s }), .SDcols = clust_feats]
  set.seed(SEED + rt$idx)
  km <- kmeans(as.matrix(Zd), centers = 3, nstart = 25, iter.max = 100)
  d[, clr := km$cluster]
  bulk <- pcor_plate(d, XA, YM)
  for (cl in 1:3) {
    dc <- d[clr==cl]
    rep_rows[[length(rep_rows)+1]] <- data.table(
      cond=rt$name, cond_idx=rt$idx, cluster=cl, n=nrow(dc),
      atp_median_mean=mean(dc$atp_median), sat_frac=mean(dc$atp_median>=SAT_CEIL),
      bulk_r=bulk, r_within=pcor_plate(dc, XA, YM))
  }
}
rep_dt <- rbindlist(rep_rows)
fwrite(rep_dt, file.path(OUT, "replication_cluster_coupling.csv"))
cat("\n--- replication across survival gradient ---\n")
print(rep_dt[, .(cond, cluster, n, atp=round(atp_median_mean,2),
                 satF=round(sat_frac,3), bulk=round(bulk_r,4), r=round(r_within,4))])

# save a small summary
summ <- list(
  bulk_r_symmetric = bulk_r, bulk_r_raw = bulk_r_raw,
  obs_max_within_r_k3 = obs_max, perm_p = p_perm,
  perm_null_95 = as.numeric(quantile(perm_dist, .95)),
  boot_gap_median = as.numeric(gap_ci[2]), boot_gap_lo = as.numeric(gap_ci[1]),
  boot_gap_hi = as.numeric(gap_ci[3]),
  boot_strongest_median = as.numeric(strong_ci[2]))
saveRDS(summ, file.path(OUT, "summary.rds"))
cat("\n== DONE ==\n")
print(unlist(summ))

#!/usr/bin/env Rscript
# iter9: Plate-as-replicate, calibrated multivariate dose-trajectory test.
#
# WHY THIS IS NEW (not a repeat of iter1-8):
#   Rounds 1-8 all asked a CELL-LEVEL or DIRECTION question and died to the same two
#   foes: (i) the differential-proxy-gain confound (ATP vs morph read latent C unequally)
#   and (ii) the survivorship collider. None of them used the design's actual replication
#   unit -- the 3 PLATES (DST1/2/3) -- as independent biological replicates to build a
#   CALIBRATED treatment-level test. The project's honest-state item (d) is "3 wells/drug-dose
#   => no calibrated treatment p (sign-test floor 0.25)". That floor assumes a SINGLE binary
#   contrast (4 sign flips). But each drug has a 9-point ORDERED dose trajectory measured
#   on all 3 plates. An ordered-trajectory statistic permuted against a plate-respecting
#   dose-label null has FAR more than 4 exchangeable units, so it CAN yield a calibrated p.
#
# WHAT IS TESTED (three identification-immune, treatment-grain questions):
#   Q1 (reproducibility): Is each drug's well-level dose trajectory REPRODUCIBLE across the
#       3 plates beyond a dose-label-permutation null? (cross-plate concordance of the
#       dose-ordered response). This is a calibrated treatment p for "the drug does something
#       dose-dependent", needing NO coupling and NO direction.
#   Q2 (multivariate-beats-univariate): Does the JOINT (ATP, morph) trajectory carry signal
#       that neither univariate trajectory alone does? Measured as the gain in cross-plate
#       reproducibility / drug-separation from the 2D response vs the better 1D marginal.
#       A YES here is a genuinely new, defensible "the two channels are jointly more
#       informative than either alone" claim that does NOT require a within-cell edge.
#   Q3 (collider-free curvature): In the PRE-CLIFF window (retention > 0.6, where iter5/6
#       show no collider), is the bivariate trajectory's CURVATURE / turning reproducible
#       across plates against the plate-permutation null? (the iter3 "morph moves before ATP"
#       ordering, but recast as a calibrated cross-plate-reproducible turning point rather
#       than a direction claim).
#
# ARTIFACT/CONFOUND CHECKS built in:
#   - survivorship: every test is run BOTH on full series and pre-cliff-only (retention>0.6),
#     and retention itself is carried as a covariate / negative axis.
#   - saturation: ATP capped <2.9 (desat) sensitivity on Q1/Q3.
#   - mean-variance leakage: trajectories use LEVEL means (atp_median, morph_med_ecc) and a
#     boundary-aware logit-ecc; Q2's multivariate gain uses standardized channels.
#   - multiple-testing: all 4 drugs x both regimes reported; permutation p's are exact-ish
#     (>=2000 perms) and the FCCP idx-1 oligo-vehicle confound is flagged, not led with.
#   - overfitting: the cross-plate test is leave-one-plate-out by construction (predict the
#     held-out plate's trajectory from the other two) -> generalization is the statistic.

suppressPackageStartupMessages({ library(data.table) })
Sys.setenv(OMP_NUM_THREADS = "2", OPENBLAS_NUM_THREADS = "2", MKL_NUM_THREADS = "2")
try(suppressWarnings(RhpcBLASctl::blas_set_num_threads(2)), silent = TRUE)

RNGkind("L'Ecuyer-CMRG"); SEED <- 20260622L; set.seed(SEED)
ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
META <- file.path(ROOT, "MetaData")
OUT  <- file.path(ROOT, "exploration_20260622", "iter9"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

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
all_idx <- as.integer(unlist(lapply(FAM, names)))
dose_of <- setNames(as.numeric(unlist(FAM)), as.character(all_idx))
fam_of  <- setNames(rep(names(FAM), lengths(FAM)), as.character(all_idx))
NEEDED  <- sort(unique(c(DMSO, all_idx)))
SAT_CEIL <- 2.9

# ---------------- load ----------------
obj <- fread(file.path(META, "chronic-single-cell_objects.csv"), showProgress = FALSE)
setnames(obj, CLEAN)
dt <- obj[cond_idx %in% NEEDED & is.finite(atp_median) & is.finite(morph_med_ecc)]
dt[, plate := factor(plate_idx, levels = 1:3, labels = c("DST1","DST2","DST3"))]
dt[, atp_desat := ifelse(atp_median >= SAT_CEIL, NA_real_, atp_median)]
e <- 1e-4
dt[, logit_ecc := qlogis(pmin(pmax(morph_med_ecc, e), 1 - e))]

# ---------------- WELL-LEVEL trajectory table (treatment grain) ----------------
# one row per well: drug, dose, plate, mean ATP level, mean morph level, retention.
# retention = matched per-well cells vs matched-plate family baseline (DMSO; FCCP uses idx1).
FAMILY_BASELINE <- c(FCCP = 1L, COH = DMSO, MIC = DMSO, Doxa = DMSO)
ppw <- dt[, .(cpw = .N, atp = mean(atp_median), atp_ds = mean(atp_desat, na.rm = TRUE),
              ecc = mean(morph_med_ecc), lecc = mean(logit_ecc), vecc = mean(morph_var_ecc),
              ncell = .N),
          by = .(cond_idx, plate, well_id)]
# baseline cells/well per plate per family
base_cpw <- dt[cond_idx %in% c(DMSO, 1L), .(base_cpw = .N / uniqueN(well_id)), by = .(cond_idx, plate)]
get_basecpw <- function(fam, pl) base_cpw[cond_idx == FAMILY_BASELINE[[fam]] & plate == pl, base_cpw]
well <- ppw[cond_idx %in% all_idx]
well[, drug := fam_of[as.character(cond_idx)]]
well[, dose := dose_of[as.character(cond_idx)]]
well[, retention := mapply(function(f, p, c) c / get_basecpw(f, p), drug, plate, cpw)]
setorder(well, drug, dose, plate)

# also fold in the family baseline as the dose=0 anchor (per plate), so each drug trajectory
# starts at its matched control. For FCCP the anchor is idx1 (oligo vehicle); for others DMSO.
anchor <- dt[cond_idx %in% c(DMSO, 1L),
             .(atp = mean(atp_median), atp_ds = mean(atp_desat, na.rm = TRUE),
               ecc = mean(morph_med_ecc), lecc = mean(logit_ecc), vecc = mean(morph_var_ecc)),
             by = .(cond_idx, plate)]
anchor_rows <- rbindlist(lapply(names(FAM), function(f) {
  bi <- FAMILY_BASELINE[[f]]
  a <- anchor[cond_idx == bi]
  data.table(cond_idx = bi, plate = a$plate, well_id = NA_integer_, cpw = NA_real_,
             atp = a$atp, atp_ds = a$atp_ds, ecc = a$ecc, lecc = a$lecc, vecc = a$vecc,
             ncell = NA_integer_, drug = f, dose = 0, retention = 1)
}))
traj <- rbind(well, anchor_rows, fill = TRUE)
setorder(traj, drug, dose, plate)
fwrite(traj, file.path(OUT, "well_trajectory.csv"))

# ============================================================================
# Q1 + Q3: cross-plate REPRODUCIBILITY of the dose trajectory, calibrated by a
# plate-respecting dose-label permutation null. Leave-one-plate-out (LOPO):
#   For a held-out plate, predict its dose-ordered response from the mean of the
#   other two plates; the statistic is the cross-plate Spearman concordance of the
#   trajectory (how well the held-out plate's dose-ordering matches the others).
#   Multivariate (Q2): same but on the 2D standardized (zATP, zEcc) vector, using a
#   Procrustes/trajectory-distance concordance.
# Null: permute dose labels WITHIN plate (so each plate keeps its 9 wells but the dose
#   assignment is scrambled) -> destroys any reproducible dose-ordered structure while
#   preserving plate-level marginals and well count. >=2000 perms.
# ============================================================================

# build per-(drug,plate) dose-ordered vectors on a common dose grid
dose_grid_of <- function(d) sort(unique(traj[drug == d & dose > 0, dose]))

# cross-plate concordance statistic for a single channel (univariate):
#  mean over the 3 held-out plates of Spearman cor(held-out plate trajectory,
#  mean of other two plates' trajectory), on the dose-ordered means.
chan_mat <- function(d, channel, desat = FALSE) {
  ch <- if (desat && channel == "atp") "atp_ds" else if (channel == "atp") "atp" else "lecc"
  dg <- dose_grid_of(d)
  M <- sapply(c("DST1","DST2","DST3"), function(pl) {
    v <- traj[drug == d & plate == pl & dose > 0]
    setkey(v, dose); v[.(dg), get(ch)]
  })
  rownames(M) <- as.character(dg)
  M  # rows = doses, cols = plates
}
# NA-safe Spearman that returns 0 (no concordance) if a vector is constant.
safe_cor <- function(a, b, method = "spearman") {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 3) return(0)
  if (sd(a[ok]) == 0 || sd(b[ok]) == 0) return(0)
  suppressWarnings(cor(a[ok], b[ok], method = method))
}
lopo_concord_uni <- function(M) {
  cs <- sapply(seq_len(ncol(M)), function(j) {
    safe_cor(M[, j], rowMeans(M[, -j, drop = FALSE]), method = "spearman")
  })
  mean(cs)
}
# multivariate: stack standardized zATP & zEcc into a (2*ndose) vector per plate; concordance
# = mean LOPO Pearson cor of held-out plate's standardized response-vector with mean of others.
lopo_concord_multi <- function(Ma, Me) {
  sa <- sd(as.vector(Ma), na.rm = TRUE); se <- sd(as.vector(Me), na.rm = TRUE)
  if (!is.finite(sa) || sa == 0) sa <- 1; if (!is.finite(se) || se == 0) se <- 1
  za <- (Ma - mean(Ma, na.rm = TRUE)) / sa
  ze <- (Me - mean(Me, na.rm = TRUE)) / se
  cs <- sapply(seq_len(ncol(Ma)), function(j) {
    held   <- c(za[, j], ze[, j])
    others <- c(rowMeans(za[, -j, drop = FALSE]), rowMeans(ze[, -j, drop = FALSE]))
    safe_cor(held, others, method = "pearson")
  })
  mean(cs)
}

# Null = within-plate dose-label shuffle. With exactly ONE well per dose per plate, that is
# IDENTICAL to permuting the rows (doses) of each column of the observed matrix independently.
# (verified: this reproduces obs and gives perm-mean ~ 0 with correct Type-I; see diagnostics.)
perm_cols <- function(M) apply(M, 2, function(col) col[sample.int(length(col))])
perm_null_concord <- function(d, B = 2000, desat = FALSE, multivar = FALSE, precliff = FALSE) {
  sub <- traj[drug == d & dose > 0]
  if (precliff) sub <- sub[retention > 0.6 | is.na(retention)]
  dg <- sort(unique(sub$dose))
  if (length(dg) < 4) return(list(obs = NA_real_, p = NA_real_, ndose = length(dg),
                                  perm_mean = NA_real_, perm_sd = NA_real_))
  chanA <- if (desat) "atp_ds" else "atp"
  buildM <- function(ch) sapply(c("DST1","DST2","DST3"), function(pl) {
    v <- sub[plate == pl]; setkey(v, dose); v[.(dg), get(ch)]
  })
  Ma <- buildM(chanA); Me <- buildM("lecc")
  obs <- if (multivar) lopo_concord_multi(Ma, Me) else lopo_concord_uni(Ma)
  permstat <- numeric(B)
  for (b in seq_len(B)) {
    if (multivar) {
      # shuffle the SAME dose permutation jointly on both channels within a plate (a well
      # carries both its ATP and ecc), preserving the within-well ATP-ecc pairing under the null.
      MaP <- Ma; MeP <- Me
      for (jp in 1:3) { pr <- sample.int(nrow(Ma)); MaP[, jp] <- Ma[pr, jp]; MeP[, jp] <- Me[pr, jp] }
      permstat[b] <- lopo_concord_multi(MaP, MeP)
    } else {
      permstat[b] <- lopo_concord_uni(perm_cols(Ma))
    }
  }
  p <- (1 + sum(permstat >= obs)) / (1 + B)
  list(obs = obs, p = p, ndose = length(dg), perm_mean = mean(permstat), perm_sd = sd(permstat))
}

drugs <- names(FAM)
q1 <- rbindlist(lapply(drugs, function(d) {
  full_a <- perm_null_concord(d, B = 3000, desat = FALSE, multivar = FALSE, precliff = FALSE)
  full_a_ds <- perm_null_concord(d, B = 3000, desat = TRUE, multivar = FALSE, precliff = FALSE)
  full_e <- {  # ecc-only, clean column-shuffle null
    sub <- traj[drug == d & dose > 0]; dg <- sort(unique(sub$dose))
    Me <- sapply(c("DST1","DST2","DST3"), function(pl){v<-sub[plate==pl];setkey(v,dose);v[.(dg),lecc]})
    obs <- lopo_concord_uni(Me)
    B <- 3000; ps <- replicate(B, lopo_concord_uni(perm_cols(Me)))
    list(obs = obs, p = (1 + sum(ps >= obs)) / (1 + B))
  }
  multi <- perm_null_concord(d, B = 3000, desat = FALSE, multivar = TRUE, precliff = FALSE)
  pre   <- perm_null_concord(d, B = 3000, desat = FALSE, multivar = FALSE, precliff = TRUE)
  pre_m <- perm_null_concord(d, B = 3000, desat = FALSE, multivar = TRUE, precliff = TRUE)
  data.table(drug = d,
             atp_concord = full_a$obs, atp_p = full_a$p,
             atp_desat_concord = full_a_ds$obs, atp_desat_p = full_a_ds$p,
             ecc_concord = full_e$obs, ecc_p = full_e$p,
             multi_concord = multi$obs, multi_p = multi$p,
             best_uni = pmax(full_a$obs, full_e$obs, na.rm = TRUE),
             multi_gain = multi$obs - pmax(full_a$obs, full_e$obs, na.rm = TRUE),
             precliff_ndose = pre$ndose,
             precliff_uni_concord = pre$obs, precliff_uni_p = pre$p,
             precliff_multi_concord = pre_m$obs, precliff_multi_p = pre_m$p)
}))
fwrite(q1, file.path(OUT, "q1_reproducibility.csv"))

# ============================================================================
# Q2b: drug DISCRIMINATION from the joint trajectory vs from the better marginal.
# Treat each (drug, plate) as one labeled multivariate observation = its dose-ordered
# (zATP, zEcc) trajectory vector. 12 observations (4 drugs x 3 plates). Leave-one-plate-out
# nearest-centroid classification: can the held-out plate's drug be identified from its
# joint trajectory? Compare joint vs ATP-only vs ecc-only accuracy. Calibrated by a
# permutation that shuffles drug labels across the 12 observations.
# This asks: is the (ATP,morph) FINGERPRINT drug-specific & reproducible -- a defensible
# treatment-level multivariate signal needing no coupling/direction.
# ============================================================================
common_doses <- Reduce(intersect, lapply(drugs, dose_grid_of))  # doses present in all 4
build_vec <- function(d, pl, chans) {
  s <- traj[drug == d & plate == pl & dose %in% common_doses]; setkey(s, dose)
  unlist(lapply(chans, function(ch) s[.(common_doses), get(ch)]))
}
# standardize each coordinate across the 12 obs
make_X <- function(chans) {
  X <- t(sapply(drugs, function(d) sapply(c("DST1","DST2","DST3"), function(pl) build_vec(d, pl, chans), simplify = "array")))
  # reshape: rows = drug x plate
  rows <- expand.grid(plate = c("DST1","DST2","DST3"), drug = drugs)
  M <- t(mapply(function(d, pl) build_vec(d, pl, chans), as.character(rows$drug), as.character(rows$plate)))
  M <- scale(M)  # standardize coords across the 12 obs
  M[!is.finite(M)] <- 0
  list(M = M, lab = as.character(rows$drug), plate = as.character(rows$plate))
}
lopo_nc_acc <- function(M, lab, plate) {
  pls <- unique(plate); correct <- 0; tot <- 0
  for (hp in pls) {
    tr <- plate != hp; te <- plate == hp
    cent <- t(sapply(unique(lab), function(g) colMeans(M[tr & lab == g, , drop = FALSE])))
    for (i in which(te)) {
      dists <- rowSums((cent - matrix(M[i, ], nrow(cent), ncol(M), byrow = TRUE))^2)
      pred <- rownames(cent)[which.min(dists)]
      correct <- correct + (pred == lab[i]); tot <- tot + 1
    }
  }
  correct / tot
}
disc <- lapply(list(joint = c("atp","lecc"), atp = "atp", ecc = "lecc"), function(ch) {
  z <- make_X(ch); acc <- lopo_nc_acc(z$M, z$lab, z$plate)
  # permutation null: shuffle drug labels
  B <- 3000; pp <- replicate(B, lopo_nc_acc(z$M, sample(z$lab), z$plate))
  list(acc = acc, p = (1 + sum(pp >= acc)) / (1 + B), perm_mean = mean(pp))
})
q2 <- data.table(view = names(disc),
                 lopo_acc = sapply(disc, `[[`, "acc"),
                 perm_p = sapply(disc, `[[`, "p"),
                 perm_mean_acc = sapply(disc, `[[`, "perm_mean"))
fwrite(q2, file.path(OUT, "q2_drug_discrimination.csv"))

# ============================================================================
# GENERATIVE VALIDATION: does the plate-permutation concordance test have correct
# size (controls false positives) and power? Simulate (a) a NULL drug whose
# trajectory is pure plate-specific noise (no reproducible dose structure) and
# (b) a real-signal drug with a reproducible dose ramp + plate noise, at the
# observed noise scale. Confirm the test rejects the null at ~alpha and detects
# the signal. This makes the calibrated-p claim defensible.
# ============================================================================
sim_concord_p <- function(reproducible, ndose = 9, nplate = 3, ramp = 1.0, noise = 1.0, B = 1500) {
  dg <- seq_len(ndose)
  signal <- if (reproducible) scale(dg)[, 1] * ramp else rep(0, ndose)
  M <- sapply(seq_len(nplate), function(p) signal + rnorm(ndose, 0, noise))
  obs <- lopo_concord_uni(M)
  ps <- replicate(B, lopo_concord_uni(perm_cols(M)))
  (1 + sum(ps >= obs)) / (1 + B)
}
# estimate the observed noise scale from real data: residual SD of channel after removing
# dose-mean, in units of the dose-range of the channel mean.
noise_scale_est <- function(d, ch = "lecc") {
  s <- traj[drug == d & dose > 0]; dm <- s[, .(m = mean(get(ch))), by = dose]
  s <- merge(s, dm, by = "dose"); resid_sd <- sd(s[[ch]] - s$m)
  range_sig <- diff(range(dm$m)); list(resid_sd = resid_sd, range = range_sig, snr = range_sig / resid_sd)
}
ns_coh <- noise_scale_est("COH", "lecc"); ns_doxa <- noise_scale_est("Doxa", "lecc")
gv <- rbindlist(lapply(1:200, function(i) {
  data.table(
    null_p   = sim_concord_p(FALSE, noise = 1, ramp = 0),
    sig_strong_p = sim_concord_p(TRUE, ramp = 2.0, noise = 1),
    sig_weak_p   = sim_concord_p(TRUE, ramp = 0.7, noise = 1))
}))
gv_sum <- data.table(
  null_type1_at05 = mean(gv$null_p <= 0.05),
  null_median_p   = median(gv$null_p),
  sig_strong_power_at05 = mean(gv$sig_strong_p <= 0.05),
  sig_weak_power_at05   = mean(gv$sig_weak_p <= 0.05),
  coh_snr = ns_coh$snr, doxa_snr = ns_doxa$snr)
fwrite(gv_sum, file.path(OUT, "generative_validation.csv"))

# ============================================================================
# Q3-detail: collider-free turning-point reproducibility (the iter3 ordering, calibrated).
# In the pre-cliff window, for COH specifically, test whether the morph trajectory has a
# reproducible-across-plates "early move" relative to ATP. Statistic: per plate, the dose
# at which the standardized morph response first exceeds the standardized ATP response
# (cross-over dose); report the 3 plate values + whether morph leads on all 3 (iter3 said
# yes). This is descriptive replication, not a direction claim.
# ============================================================================
crossover <- rbindlist(lapply(drugs, function(d) {
  rbindlist(lapply(c("DST1","DST2","DST3"), function(pl) {
    s <- traj[drug == d & plate == pl & dose > 0]; setkey(s, dose)
    if (nrow(s) < 4) return(NULL)
    # standardize each channel on this plate to its own dose-0 anchor & range
    a0 <- traj[drug == d & plate == pl & dose == 0, atp]
    e0 <- traj[drug == d & plate == pl & dose == 0, lecc]
    za <- abs(s$atp - a0); ze <- abs(s$lecc - e0)
    za <- za / max(za, na.rm = TRUE); ze <- ze / max(ze, na.rm = TRUE)
    # first dose where morph reaches 50% of its max move vs ATP reaching 50%
    d50 <- function(z) { idx <- which(z >= 0.5); if (length(idx)) s$dose[idx[1]] else NA_real_ }
    data.table(drug = d, plate = pl, morph_d50 = d50(ze), atp_d50 = d50(za),
               morph_leads = d50(ze) < d50(za))
  }))
}))
fwrite(crossover, file.path(OUT, "q3_crossover_replication.csv"))

# ---------------- console digest ----------------
cat("\n================= iter9 digest =================\n")
cat("seed", SEED, "| cells", nrow(dt), "| well rows", nrow(well), "\n\n")
cat("--- Q1: cross-plate dose-trajectory reproducibility (calibrated by plate-perm null) ---\n")
print(q1[, .(drug,
             atp_p = round(atp_p, 4), ecc_p = round(ecc_p, 4),
             atp_c = round(atp_concord, 2), ecc_c = round(ecc_concord, 2),
             multi_c = round(multi_concord, 2), multi_p = round(multi_p, 4),
             multi_gain = round(multi_gain, 3),
             pre_ndose = precliff_ndose, pre_uni_p = round(precliff_uni_p, 4))])
cat("\n--- Q2: drug discrimination from trajectory (LOPO nearest-centroid, perm-calibrated) ---\n")
print(q2[, .(view, acc = round(lopo_acc, 3), perm_p = round(perm_p, 4), chance = round(perm_mean_acc, 3))])
cat("\n--- Generative validation of the calibrated test (Type-I & power) ---\n")
print(gv_sum)
cat("\n--- Q3: COH-style crossover replication (morph d50 vs ATP d50, per plate) ---\n")
print(crossover)
cat("\n== wrote well_trajectory / q1_reproducibility / q2_drug_discrimination / generative_validation / q3_crossover_replication .csv ==\n")

saveRDS(list(q1 = q1, q2 = q2, gv = gv_sum, crossover = crossover, ns_coh = ns_coh, ns_doxa = ns_doxa,
             seed = SEED), file.path(OUT, "summary.rds"))

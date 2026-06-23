#!/usr/bin/env Rscript
# ============================================================================
# iter2: Direction via Additive-Noise-Model (ANM) asymmetry + non-linear
#        distance correlation on LEVEL variables + conditional-independence
#        asymmetry.  Attacks the central unsolved problem: ATP->Morph vs
#        Morph->ATP, which linear partial-r declares non-identifiable.
#
# CORE IDEA: linear Pearson/partial-r IS symmetric (r_xy == r_yx), which is why
#   prior rounds called direction non-identifiable. But under a TRUE additive
#   noise model  Y = f(X) + N, N _||_ X , the *reverse* fit X = g(Y) + N'
#   generically leaves N' DEPENDENT on Y unless (X,Y) are jointly Gaussian with
#   linear f. So if the ATP<->morph relation is even mildly non-linear / non-
#   Gaussian, the residual-independence is ASYMMETRIC and that asymmetry points
#   at the cause.  (Hoyer 2009 / Mooij 2016 ANM-HSIC.)
#
# HONEST POSTURE: ANM identifiability REQUIRES (i) no hidden common cause and
#   (ii) the noise is genuinely additive on the native scale.  Both are
#   DOUBTFUL here (plan §7: T->Deltapsi_m->{ATP,Morph} common-cause DAG;
#   ATeam saturates ~2.96; ecc bounded 0-1 -> noise is multiplicative/bounded,
#   NOT additive).  So we DO NOT trust a raw ANM verdict.  Instead we run a
#   FALSIFICATION protocol: any direction we find must SURVIVE
#     (a) a measurement-scale artifact control: re-run on rank/Gaussianized and
#         on de-saturated/un-bounded (logit-ecc) variables -> a direction that
#         flips under monotone reparam is a SCALE artifact, not causal.
#     (b) a common-cause simulation: simulate T->C->{ATP,Morph} (no direct
#         ATP-morph edge) matched to the data; if the ANM test "finds" a
#         spurious direction there too, the test cannot distinguish mediation
#         from confounding here -> direction stays non-identifiable.
#     (c) a permutation null on the asymmetry statistic.
#
# OUTPUTS (exploration_20260622/iter2/):
#   anm_control.csv          ANM both-direction HSIC on DMSO control, all scales
#   anm_doses.csv            ANM across the COH/MIC/FCCP dose series
#   ci_asymmetry.csv         conditional-independence asymmetry vs continuous dose
#   scale_artifact.csv       does the verdict flip under monotone reparam?
#   common_cause_sim.csv     does the test fake a direction under pure confounding?
#   summary.rds
# ============================================================================
suppressPackageStartupMessages({ library(data.table); library(energy); library(splines) })
RNGkind("L'Ecuyer-CMRG"); set.seed(20260622L)

ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
META <- file.path(ROOT, "MetaData"); OUT <- file.path(ROOT, "exploration_20260622/iter2")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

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
SAT_CEIL <- 2.9

# ---- load ----
obj <- fread(file.path(META, "chronic-single-cell_objects.csv"), showProgress = FALSE)
setnames(obj, CLEAN)
obj[, plate := factor(plate_idx, levels = 1:3, labels = c("DST1","DST2","DST3"))]
obj <- obj[is.finite(atp_median) & is.finite(atp_mean) & is.finite(morph_med_ecc) & is.finite(morph_var_ecc)]

# ============================================================================
# helpers
# ============================================================================
# Gaussian-kernel HSIC (biased V-statistic), median heuristic bandwidth.
# FAST: kernel on a fixed kernel-subsample (KN cells). Permutation reuses the
# SAME cached centered cause-kernel and only re-centers a permuted effect kernel,
# but since the GAM residual depends on the fit we cache per-(cause,effect) and
# keep KN small (600) + nperm modest. Returns nHSIC ~[0,1].
KN <- 400L           # kernel-subsample size (O(KN^2) per HSIC); 400 keeps perm null affordable
gk <- function(z) { d <- as.matrix(dist(z)); s <- median(d[upper.tri(d)]); if (s==0||is.na(s)) s <- 1; exp(-(d^2)/(2*s^2)) }
hsic_nhsic <- function(x, y) {
  n <- length(x); H <- diag(n) - 1/n
  Kxc <- H %*% gk(x) %*% H; Kyc <- H %*% gk(y) %*% H
  hxy <- sum(Kxc * Kyc); hxx <- sum(Kxc * Kxc); hyy <- sum(Kyc * Kyc)
  hxy / sqrt(hxx * hyy)
}
# ANM in one direction: regress effect on cause (fast fixed-knot natural cubic
# spline via lm; df=7 ~ matches mgcv s(,k=8) flexibility but ~100x faster), test
# resid _||_ cause via HSIC on a KN-subsample. Smaller resid-cause dependence =>
# that direction more ANM-consistent. lm() refit cost is what makes the
# permutation null affordable.
anm_dir <- function(cause, effect, idx) {
  # guard: ns() needs interior-knot variation; fall back to lm if degenerate
  fit <- tryCatch(lm(effect ~ ns(cause, df = 7)),
                  error = function(e) lm(effect ~ cause))
  r <- residuals(fit)
  ss_tot <- sum((effect - mean(effect))^2)
  dev <- if (ss_tot > 0) 1 - sum(r^2)/ss_tot else NA_real_
  list(nhsic = hsic_nhsic(cause[idx], r[idx]), resid = r, dev_expl = dev)
}
sub <- function(d, n = 4000L) if (nrow(d) <= n) d else d[sample(.N, n)]
gaussianize <- function(v) qnorm((rank(v, ties.method="average") - 0.5)/length(v))
logit_b <- function(v, e=1e-4) qlogis(pmin(pmax(v, e), 1-e))

# Full ANM both-direction test. GAM fits on ALL passed rows (cheap); HSIC on KN subsample.
# delta = nhsic_reverse - nhsic_forward ; >0 => forward (ATP->morph) more ANM-consistent.
run_anm <- function(d, xcol, ycol, scale = "native", nperm = 150L) {
  x <- d[[xcol]]; y <- d[[ycol]]
  if (scale == "rank")  { x <- gaussianize(x); y <- gaussianize(y) }
  if (scale == "logit_y") { y <- logit_b(d[[ycol]]) }            # ecc only
  if (scale == "desat")  { keep <- d[[xcol]] < SAT_CEIL; x <- x[keep]; y <- y[keep] }
  n <- length(x); idx <- if (n <= KN) seq_len(n) else sample(n, KN)
  fwd <- anm_dir(x, y, idx)   # nhsic(ATP, resid_morph)
  rev <- anm_dir(y, x, idx)   # nhsic(morph, resid_ATP)
  delta <- rev$nhsic - fwd$nhsic
  perm_delta <- replicate(nperm, {
    ys <- sample(y); jdx <- if (n <= KN) seq_len(n) else sample(n, KN)
    anm_dir(ys, x, jdx)$nhsic - anm_dir(x, ys, jdx)$nhsic
  })
  p_perm <- (1 + sum(abs(perm_delta) >= abs(delta))) / (nperm + 1)  # +1 correction: a permutation p must never be exactly 0
  data.table(scale = scale, n = n,
             nhsic_fwd_ATPtoMorph = fwd$nhsic, nhsic_rev_MorphtoATP = rev$nhsic,
             delta = delta, dir = ifelse(delta > 0, "ATP->Morph", "Morph->ATP"),
             dev_fwd = fwd$dev_expl, dev_rev = rev$dev_expl,
             perm_delta_sd = sd(perm_delta), p_perm = p_perm)
}

# ============================================================================
# A. distance correlation on LEVEL variables (round-1 refinement direction 1)
#    Does a monotone-but-non-Pearson / non-linear ATP<->morph link exist that
#    partial-r missed?  Compare dCor to Pearson |r| on control LEVELS.
# ============================================================================
ctrl <- obj[cond_idx == DMSO]
set.seed(101); cs <- sub(ctrl, 2000L)
dcor_rows <- rbindlist(lapply(list(
    c("atp_median","morph_med_ecc"), c("atp_median","morph_var_ecc"),
    c("atp_median","morph_med_fiberlen"), c("atp_var","morph_var_ecc")),
  function(pr){
    x <- cs[[pr[1]]]; y <- cs[[pr[2]]]
    dc <- energy::dcor(x, y)
    pe <- abs(cor(x, y))
    sp <- abs(cor(x, y, method="spearman"))
    # bias-corrected distance correlation test (energy::dcorT.test) p-value
    pt <- tryCatch(energy::dcorT.test(x, y)$p.value, error=function(e) NA_real_)
    data.table(pair=paste(pr, collapse=" ~ "), n=length(x), dcor=dc, pearson_abs=pe,
               spearman_abs=sp, dcor_gt_pearson = dc - pe, dcorT_p = pt)
  }))
fwrite(dcor_rows, file.path(OUT, "dcor_levels.csv"))

# ============================================================================
# B. ANM direction on CONTROL across measurement scales (artifact falsification)
#    The decisive check: does the ANM direction verdict SURVIVE monotone
#    reparameterization?  If native says "ATP->Morph" but rank/logit flip it,
#    the "direction" is a SCALE artifact (bounded ecc / saturating ATP), and
#    direction remains non-identifiable.
# ============================================================================
set.seed(202)
anm_ctrl <- rbindlist(lapply(c("native","rank","logit_y","desat"), function(sc){
  d <- sub(ctrl, 4000L)
  out <- run_anm(d, "atp_median", "morph_med_ecc", scale = sc, nperm = 120L)
  out
}), fill = TRUE)
fwrite(anm_ctrl, file.path(OUT, "anm_control.csv"))

# repeat on the within-cell dispersion pair (the prior 'primary' coupling) for completeness
set.seed(203)
anm_ctrl_var <- rbindlist(lapply(c("native","rank"), function(sc){
  run_anm(sub(ctrl,4000L), "atp_var", "morph_var_ecc", scale = sc, nperm = 120L)
}), fill = TRUE)
anm_ctrl_var[, pairset := "atp_var~morph_var_ecc"]
fwrite(anm_ctrl_var, file.path(OUT, "anm_control_var.csv"))

# ============================================================================
# C. ANM across the dose series (does direction depend on dose / stress?)
#    Use the LEVEL pair atp_median ~ morph_med_ecc on each dose of each family.
#    Track scale-stability (native vs rank) per dose.
# ============================================================================
dose_rows <- list()
for (f in names(FAM)) {
  for (ci in as.integer(names(FAM[[f]]))) {
    d <- obj[cond_idx == ci]
    if (nrow(d) < 120) next
    surv <- nrow(d)
    sat  <- mean(d$atp_median >= SAT_CEIL)
    for (sc in c("native","rank")) {
      r <- tryCatch(run_anm(sub(d,3000L), "atp_median", "morph_med_ecc", scale = sc, nperm = 60L),
                    error=function(e) NULL)
      if (is.null(r)) next
      r[, `:=`(family=f, cond_idx=ci, dose=FAM[[f]][as.character(ci)],
               n_cells=nrow(d), sat_frac=sat)]
      dose_rows[[length(dose_rows)+1]] <- r
    }
  }
}
anm_doses <- rbindlist(dose_rows, fill = TRUE)
# scale-stability flag: did native & rank agree on direction within a dose?
stab <- anm_doses[, .(native_dir = dir[scale=="native"][1], rank_dir = dir[scale=="rank"][1]),
                  by=.(family,cond_idx,dose,sat_frac,n_cells)]
stab[, scale_stable := native_dir == rank_dir]
fwrite(anm_doses, file.path(OUT, "anm_doses.csv"))
fwrite(stab, file.path(OUT, "anm_dose_stability.csv"))

# ============================================================================
# D. Conditional-independence ASYMMETRY against continuous dose as T.
#    If T->ATP->Morph, then Morph _||_ T | ATP should hold BETTER than
#    ATP _||_ T | Morph (controlling for the mediator screens off T).
#    Measure via partial distance correlation pdcor(T, effect | mediator).
#    Done within each family (T = log dose), pooling doses, plate-centered.
# ============================================================================
ci_rows <- list()
for (f in names(FAM)) {
  ids <- as.integer(names(FAM[[f]]))
  d <- obj[cond_idx %in% ids]
  d[, lT := log10(pmax(FAM[[f]][as.character(cond_idx)], 0.045))]
  d <- d[is.finite(lT)]
  # plate-center each variable to remove plate batch
  pc <- function(v) v - ave(v, d$plate)
  d[, `:=`(zT = pc(lT), zA = pc(atp_median), zM = pc(morph_med_ecc))]
  ds <- sub(d, 2000L)
  # pdcor(T, M | A): is dose still linked to morph after conditioning on ATP?
  pd_M_given_A <- tryCatch(energy::pdcor(ds$zT, ds$zM, ds$zA), error=function(e) NA_real_)
  pd_A_given_M <- tryCatch(energy::pdcor(ds$zT, ds$zA, ds$zM), error=function(e) NA_real_)
  # interpretation: if T->A->M, conditioning on A kills T~M => pd_M_given_A ~ 0,
  #   while T->A survives conditioning on M => pd_A_given_M > 0.
  ci_rows[[length(ci_rows)+1]] <- data.table(
    family=f, n=nrow(ds),
    dcor_T_A = energy::dcor(ds$zT, ds$zA), dcor_T_M = energy::dcor(ds$zT, ds$zM),
    dcor_A_M = energy::dcor(ds$zA, ds$zM),
    pdcor_T_M_given_A = pd_M_given_A, pdcor_T_A_given_M = pd_A_given_M,
    asym = pd_A_given_M - pd_M_given_A,
    favors = ifelse(pd_A_given_M > pd_M_given_A, "T->ATP->Morph", "T->Morph->ATP"))
}
ci_asym <- rbindlist(ci_rows, fill=TRUE)
fwrite(ci_asym, file.path(OUT, "ci_asymmetry.csv"))

# ============================================================================
# E. COMMON-CAUSE SIMULATION (the killer control).
#    Generate T -> C -> {ATP, Morph} with NO direct ATP-morph edge, matched to
#    the control marginals (saturating ATP, bounded ecc). Run the SAME ANM test.
#    If ANM/CI "find" a direction here (where there is none between ATP&Morph),
#    the test is confounding-blind and direction stays non-identifiable.
# ============================================================================
sim_rows <- list()
n_sim <- 1500L
for (rep in 1:6) {
  set.seed(300 + rep)
  C  <- rnorm(n_sim)                                   # latent mito-state (Deltapsi_m)
  # both ATP and morph are NON-LINEAR, NOISY functions of the SAME C (no A->M edge)
  A_lat <- 1.6 + 0.5*C + 0.15*C^2 + rnorm(n_sim, 0, 0.4)
  A <- pmin(A_lat, 2.96)                               # saturating ATeam ceiling
  M_lat <- 0.83 + 0.04*C - 0.01*C^2 + rnorm(n_sim, 0, 0.10)
  M <- pmin(pmax(M_lat, 0.001), 0.999)                 # bounded eccentricity
  dsim <- data.table(atp_median = A, morph_med_ecc = M)
  for (sc in c("native","rank")) {
    r <- run_anm(dsim, "atp_median", "morph_med_ecc", scale = sc, nperm = 80L)
    r[, `:=`(rep=rep, scale_run=sc)]
    sim_rows[[length(sim_rows)+1]] <- r
  }
}
sim <- rbindlist(sim_rows, fill=TRUE)
# how often does the ANM test pick a confident direction under PURE confounding?
sim_summary <- sim[, .(mean_delta = mean(delta), sd_delta = sd(delta),
                        frac_signif = mean(p_perm < 0.05),
                        dir_consistency = max(mean(dir=="ATP->Morph"), mean(dir=="Morph->ATP"))),
                    by = scale]
fwrite(sim, file.path(OUT, "common_cause_sim_raw.csv"))
fwrite(sim_summary, file.path(OUT, "common_cause_sim.csv"))

# ============================================================================
saveRDS(list(dcor=dcor_rows, anm_ctrl=anm_ctrl, anm_ctrl_var=anm_ctrl_var,
             anm_doses=anm_doses, stab=stab, ci_asym=ci_asym,
             sim=sim, sim_summary=sim_summary), file.path(OUT,"summary.rds"))

cat("\n================ iter2 ANM / direction results ================\n")
cat("\n--- A. distance correlation on control LEVELS (dCor vs |Pearson|) ---\n"); print(dcor_rows)
cat("\n--- B. ANM direction on control, by measurement scale ---\n")
print(anm_ctrl[, .(scale,n,nhsic_fwd_ATPtoMorph,nhsic_rev_MorphtoATP,delta,dir,p_perm)])
cat("\n--- B'. ANM on within-cell dispersion pair ---\n")
print(anm_ctrl_var[, .(pairset,scale,delta,dir,p_perm)])
cat("\n--- C. ANM dose-series scale stability (native vs rank agree on dir?) ---\n")
print(stab[order(family,dose)])
cat(sprintf("\n   scale-stable fraction across doses: %.2f (%d/%d)\n",
            mean(stab$scale_stable, na.rm=TRUE), sum(stab$scale_stable,na.rm=TRUE), nrow(stab)))
cat("\n--- D. conditional-independence asymmetry (pdcor) by family ---\n"); print(ci_asym)
cat("\n--- E. COMMON-CAUSE simulation: does ANM fake a direction under pure confounding? ---\n")
print(sim_summary)
cat("\n(If frac_signif is high and dir_consistency ~1 here, the ANM test is confounding-blind.)\n")
cat("\n================ done ================\n")

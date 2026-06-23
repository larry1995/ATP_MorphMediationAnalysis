#!/usr/bin/env Rscript
# iter10 (FINAL): Orthogonal-information / partial-trajectory reproducibility test.
#
# WHY THIS IS NEW (not a repeat of iter1-9):
#   iter9 delivered the project's first CALIBRATED treatment-level p (plate-as-replicate
#   ordered-trajectory permutation test: FCCP/COH/MIC each have a reproducible, survivorship-
#   robust dose effect; Doxa correctly null). iter9 also tested the JOINT (ATP,morph) trajectory
#   vs the better MARGINAL ("multivariate gain") and found it NULL -- but that statistic
#   (concordance-improvement of a 2D Procrustes vector) is the WRONG construct for the
#   redundant-vs-complementary question: it is saturated (COH concord already 0.96, ceiling)
#   and it measures whether the joint vector is MORE reproducible, not whether either channel
#   carries UNIQUE dose information. The discrimination test was 100% ATP-saturated, so it too
#   could not see a morph-unique signal.
#
#   The genuinely UNTRIED, identification-relevant question is the TREATMENT-GRAIN PARTIAL
#   test (the well-mean analog of partial correlation, which all 8 cell-level rounds did but
#   under the collider): regress one channel's dose-ordered trajectory on the OTHER channel
#   WITHIN plate (preserving the within-well ATP-morph pairing), then ask whether the RESIDUAL
#   channel STILL reproducibly tracks dose across the 3 plates against the within-plate dose-
#   label permutation null. Concretely:
#     R_morph|atp  -- does morphology carry dose-ordered treatment info ORTHOGONAL to ATP?
#     R_atp|morph  -- does ATP carry dose-ordered treatment info orthogonal to morphology?
#   A reproducible R_morph|atp would be a DEFENSIBLE "morphology is a COMPLEMENTARY (not
#   redundant) chronic-stress readout" claim that:
#     (i) is COLLIDER-IMMUNE: it lives at the well-mean/plate-replicate grain, and is re-run
#         pre-cliff (retention>0.6 AND >0.8); it never touches cell-level survivor coupling;
#     (ii) is PROXY-STRENGTH-IMMUNE: it is a residual-REPRODUCIBILITY test (does the residual
#         track dose across plates), NOT a direction/asymmetry test -- the iter2/3/7/8 confound
#         (which channel reads latent C more cleanly) cannot manufacture cross-plate
#         reproducibility of a residual; a permutation null calibrates that directly;
#     (iii) is a CLEANER multivariate-complementarity test than iter9's saturated concordance
#         gain, because partialling REMOVES the shared-driver component before asking the
#         reproducibility question -- exactly the redundant-vs-complementary decomposition.
#   The honest A/B asymmetry (R_morph|atp vs R_atp|morph) is reported as DESCRIPTIVE only
#   (which channel retains more unique signal), NOT as a causal direction -- consistent with
#   the 9-round non-identifiability thesis.
#
# WHAT IS TESTED:
#   Q1  Per drug: cross-plate LOPO reproducibility of the ATP-PARTIALLED morphology residual
#       trajectory (R_morph|atp) and the morph-partialled ATP residual (R_atp|morph),
#       calibrated by the within-plate dose-label permutation null (B=3000), on FULL series
#       and PRE-CLIFF (retention>0.6, >0.8). Partialling is per-plate OLS of the dose-ordered
#       channel on the other, refit inside every permutation (so the null is exact).
#   Q2  Complementarity verdict: is R_morph|atp reproducible (p<.05) for any drug? Is the
#       morph-unique residual reproducibility ABOVE the iter9 marginal (does partialling find
#       signal the raw trajectory and the concordance-gain missed)?
#   GEN Generative validation: 4 scenarios on a 1-factor latent-C(dose) model with KNOWN
#       structure -- (S0) both channels = pure noisy proxies of shared C, NO morph-unique
#       dose signal; (S1) morph carries a TRUE dose component orthogonal to C; (S2) ATP-unique;
#       (S3) shared-only + plate noise (Type-I). Confirms the test (a) is calibrated (S0/S3 ~5%
#       false positive on the residual) and (b) recovers a true orthogonal signal (S1/S2 power).
#       This is the decisive check: if S0 (shared-only) fires R_morph|atp, the real-data hit is
#       an artifact; if S0 is null and real-data fires, it is a genuine complementary signal.
#
# ARTIFACT/CONFOUND CHECKS:
#   - survivorship/collider: well-mean grain only; re-run pre-cliff retention>0.6 and >0.8.
#   - saturation/pH: ATP capped <2.9 (atp_ds) sensitivity arm on the partial.
#   - mean-variance leakage: LEVEL means (atp_median, boundary-aware logit-ecc); no dispersion
#     ratios; partialling is on the dose-ordered LEVEL trajectory.
#   - multiple-testing: all 4 drugs x both residual directions x 3 retention regimes reported;
#     exact-ish permutation p (B=3000); Doxa (inert) is the built-in negative control; FCCP
#     idx-1 oligo-vehicle confound flagged.
#   - overfitting: LOPO cross-plate (predict held-out plate from other two) IS the statistic;
#     the generative S0/S3 nulls bound false positives.
#
# Does NOT modify any canonical script or results/ file. All writes -> exploration_20260622/iter10/.

suppressPackageStartupMessages({ library(data.table) })
Sys.setenv(OMP_NUM_THREADS = "2", OPENBLAS_NUM_THREADS = "2", MKL_NUM_THREADS = "2")
try(suppressWarnings(RhpcBLASctl::blas_set_num_threads(2)), silent = TRUE)

RNGkind("L'Ecuyer-CMRG"); SEED <- 20260622L; set.seed(SEED)
ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
META <- file.path(ROOT, "MetaData")
OUT  <- file.path(ROOT, "exploration_20260622", "iter10"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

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
FAMILY_BASELINE <- c(FCCP = 1L, COH = DMSO, MIC = DMSO, Doxa = DMSO)
ppw <- dt[, .(cpw = .N, atp = mean(atp_median), atp_ds = mean(atp_desat, na.rm = TRUE),
              ecc = mean(morph_med_ecc), lecc = mean(logit_ecc), vecc = mean(morph_var_ecc)),
          by = .(cond_idx, plate, well_id)]
base_cpw <- dt[cond_idx %in% c(DMSO, 1L), .(base_cpw = .N / uniqueN(well_id)), by = .(cond_idx, plate)]
get_basecpw <- function(fam, pl) base_cpw[cond_idx == FAMILY_BASELINE[[fam]] & plate == pl, base_cpw]
well <- ppw[cond_idx %in% all_idx]
well[, drug := fam_of[as.character(cond_idx)]]
well[, dose := dose_of[as.character(cond_idx)]]
well[, retention := mapply(function(f, p, c) c / get_basecpw(f, p), drug, plate, cpw)]

anchor <- dt[cond_idx %in% c(DMSO, 1L),
             .(atp = mean(atp_median), atp_ds = mean(atp_desat, na.rm = TRUE),
               ecc = mean(morph_med_ecc), lecc = mean(logit_ecc), vecc = mean(morph_var_ecc)),
             by = .(cond_idx, plate)]
anchor_rows <- rbindlist(lapply(names(FAM), function(f) {
  bi <- FAMILY_BASELINE[[f]]; a <- anchor[cond_idx == bi]
  data.table(cond_idx = bi, plate = a$plate, well_id = NA_integer_, cpw = NA_real_,
             atp = a$atp, atp_ds = a$atp_ds, ecc = a$ecc, lecc = a$lecc, vecc = a$vecc,
             drug = f, dose = 0, retention = 1)
}))
traj <- rbind(well, anchor_rows, fill = TRUE)
setorder(traj, drug, dose, plate)
fwrite(traj, file.path(OUT, "well_trajectory.csv"))

drugs <- names(FAM)

# ============================================================================
# Core machinery: per-(drug) dose x plate matrices for each channel.
# Exactly one well per (drug,dose,plate) (+ the dose=0 anchor) -> a clean
# (ndose x 3) matrix. Partialling is per-COLUMN (per plate) OLS of one channel on
# the other; the residual matrix is then tested for cross-plate LOPO reproducibility.
# ============================================================================
safe_cor <- function(a, b, method = "spearman") {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 3) return(0)
  if (sd(a[ok]) == 0 || sd(b[ok]) == 0) return(0)
  suppressWarnings(cor(a[ok], b[ok], method = method))
}
# LOPO concordance of a (ndose x 3) residual matrix: mean over held-out plates of
# Spearman cor(held-out plate residual trajectory, mean of other two plates' residual).
lopo_concord <- function(M) {
  cs <- sapply(seq_len(ncol(M)), function(j)
    safe_cor(M[, j], rowMeans(M[, -j, drop = FALSE], na.rm = TRUE), method = "spearman"))
  mean(cs, na.rm = TRUE)
}
# per-column residualization of Y-matrix on X-matrix (each column independently):
#   resid_j = Y[,j] - OLS(Y[,j] ~ X[,j]).  This removes, WITHIN each plate, the part of
#   the morph (or ATP) dose-trajectory linearly predictable from the OTHER channel's
#   dose-trajectory on that same plate -> what's left is the orthogonal component.
partial_mat <- function(Y, X) {
  R <- Y
  for (j in seq_len(ncol(Y))) {
    yj <- Y[, j]; xj <- X[, j]; ok <- is.finite(yj) & is.finite(xj)
    if (sum(ok) >= 3 && sd(xj[ok]) > 0) {
      fit <- lm(yj[ok] ~ xj[ok]); R[ok, j] <- residuals(fit); R[!ok, j] <- NA_real_
    }
  }
  R
}

buildM <- function(sub, ch) {
  dg <- sort(unique(sub$dose))
  M <- sapply(c("DST1","DST2","DST3"), function(pl) {
    v <- sub[plate == pl]; setkey(v, dose); v[.(dg), get(ch)]
  })
  rownames(M) <- as.character(dg); M
}

# Permutation null: shuffle dose labels WITHIN plate, applied JOINTLY to BOTH channels
# (a well carries both its ATP and its ecc, so the within-well pairing is preserved under
# the null). Then re-partial and recompute the residual LOPO concordance. This null
# destroys reproducible dose-ordered structure while preserving the ATP<->ecc within-well
# coupling and per-plate marginals -> isolates "is the ORTHOGONAL dose signal reproducible".
partial_repro <- function(d, resid_of = c("morph","atp"), atp_chan = "atp",
                          B = 3000, precliff = NA) {
  resid_of <- match.arg(resid_of)
  sub <- traj[drug == d & dose > 0]
  if (!is.na(precliff)) sub <- sub[retention > precliff | is.na(retention)]
  dg <- sort(unique(sub$dose))
  if (length(dg) < 4) return(data.table(drug=d, resid_of=resid_of, atp_chan=atp_chan,
                                         precliff=ifelse(is.na(precliff),"full",as.character(precliff)),
                                         ndose=length(dg), obs=NA_real_, p=NA_real_,
                                         perm_mean=NA_real_, raw_repro=NA_real_))
  Ma <- buildM(sub, atp_chan); Me <- buildM(sub, "lecc")
  if (resid_of == "morph") { Yobs <- partial_mat(Me, Ma); raw <- lopo_concord(Me) }
  else                     { Yobs <- partial_mat(Ma, Me); raw <- lopo_concord(Ma) }
  obs <- lopo_concord(Yobs)
  ps <- numeric(B)
  for (b in seq_len(B)) {
    MaP <- Ma; MeP <- Me
    for (jp in 1:3) { pr <- sample.int(nrow(Ma)); MaP[, jp] <- Ma[pr, jp]; MeP[, jp] <- Me[pr, jp] }
    Yp <- if (resid_of == "morph") partial_mat(MeP, MaP) else partial_mat(MaP, MeP)
    ps[b] <- lopo_concord(Yp)
  }
  data.table(drug=d, resid_of=resid_of, atp_chan=atp_chan,
             precliff=ifelse(is.na(precliff),"full",as.character(precliff)),
             ndose=length(dg), obs=obs, p=(1+sum(ps>=obs))/(1+B),
             perm_mean=mean(ps), raw_repro=raw)
}

cat("== iter10 orthogonal-information / partial-trajectory reproducibility ==\n")
cat("cells:", nrow(dt), "| drugs:", paste(drugs, collapse=","), "\n\n")

# ---- Q1: real-data partial reproducibility, both residual directions, 3 regimes, +desat ----
res <- list()
for (d in drugs) {
  for (ro in c("morph","atp")) {
    res[[length(res)+1]] <- partial_repro(d, ro, "atp",    B=3000, precliff=NA)
    res[[length(res)+1]] <- partial_repro(d, ro, "atp",    B=3000, precliff=0.6)
    res[[length(res)+1]] <- partial_repro(d, ro, "atp",    B=3000, precliff=0.8)
  }
  # saturation sensitivity: partial morph on the DE-SATURATED ATP (full series only)
  res[[length(res)+1]] <- partial_repro(d, "morph", "atp_ds", B=3000, precliff=NA)
}
res <- rbindlist(res)
fwrite(res, file.path(OUT, "partial_reproducibility.csv"))
cat("--- Q1 partial-trajectory reproducibility (real data) ---\n")
print(res[, .(drug, resid=resid_of, atp=atp_chan, regime=precliff, ndose,
              obs=round(obs,3), raw=round(raw_repro,3), perm0=round(perm_mean,3),
              p=signif(p,3))])

# ============================================================================
# GENERATIVE VALIDATION: 1-factor latent C(dose) measurement model with KNOWN structure.
# C(dose) = monotone latent mito-state. Each well's two channels:
#   ATP_w  = lamA*C(dose) + uniqueA*ascore(dose) + eps_A   (well + plate noise)
#   morph_w= lamM*C(dose) + uniqueM*mscore(dose) + eps_M
# Scenarios:
#   S0 shared-only : uniqueA=uniqueM=0  -> NO channel-unique dose signal (NULL for both residuals)
#   S1 morph-unique: uniqueM>0, uniqueA=0 -> R_morph|atp should fire, R_atp|morph null
#   S2 atp-unique  : uniqueA>0, uniqueM=0 -> R_atp|morph should fire, R_morph|atp null
#   S3 type-I      : C flat (no dose), pure plate+well noise -> both residuals null (~5%)
# 3 plates, 9 doses, 1 well/dose/plate (matches the real design). 200 reps each.
# DECISIVE: S0 must NOT fire R_morph|atp (else real-data morph-unique hits are shared-driver
# artifacts); S1 must fire it (else the test is underpowered and a real-data null is uninformative).
# ============================================================================
sim_partial <- function(scenario, B=600, reps=200, lamA=1.0, lamM=0.8,
                         uniqueA=0, uniqueM=0, plate_sd=0.10, well_sd=0.25) {
  doses <- c(0.09,0.15,0.3,0.5,1,1.5,3,5,10)
  ld <- scale(log10(doses))[,1]               # monotone latent driver shape
  ascore <- scale(sin(seq_along(doses)))[,1]  # ATP-unique dose pattern (orthogonal-ish to ld)
  mscore <- scale(cos(seq_along(doses)))[,1]  # morph-unique dose pattern
  if (scenario == "S3") { ld <- rep(0, length(doses)) } # no dose structure
  hit_m <- 0L; hit_a <- 0L
  for (r in seq_len(reps)) {
    plA <- rnorm(3, 0, plate_sd); plM <- rnorm(3, 0, plate_sd)
    Ma <- sapply(1:3, function(p) lamA*ld + uniqueA*ascore + plA[p] + rnorm(length(doses),0,well_sd))
    Me <- sapply(1:3, function(p) lamM*ld + uniqueM*mscore + plM[p] + rnorm(length(doses),0,well_sd))
    sub_repro <- function(Y, X) {
      R <- partial_mat(Y, X); obs <- lopo_concord(R)
      ps <- replicate(B, { MaP<-X; MeP<-Y
        for (jp in 1:3){pr<-sample.int(nrow(X)); MaP[,jp]<-X[pr,jp]; MeP[,jp]<-Y[pr,jp]}
        lopo_concord(partial_mat(MeP, MaP)) })
      (1+sum(ps>=obs))/(1+B)
    }
    pm <- sub_repro(Me, Ma)   # R_morph|atp
    pa <- sub_repro(Ma, Me)   # R_atp|morph
    hit_m <- hit_m + (pm < 0.05); hit_a <- hit_a + (pa < 0.05)
  }
  data.table(scenario=scenario, uniqueA=uniqueA, uniqueM=uniqueM,
             power_Rmorph_atp=hit_m/reps, power_Ratp_morph=hit_a/reps, reps=reps)
}
cat("\n--- GEN: generative validation (calibration + power of the partial test) ---\n")
gen <- rbindlist(list(
  sim_partial("S0", uniqueA=0,   uniqueM=0,   reps=200),
  sim_partial("S1", uniqueA=0,   uniqueM=0.8, reps=200),
  sim_partial("S2", uniqueA=0.8, uniqueM=0,   reps=200),
  sim_partial("S3", uniqueA=0,   uniqueM=0,   reps=200)
))
fwrite(gen, file.path(OUT, "generative_validation.csv"))
print(gen)

# ---- Q2: complementarity verdict table (compare partial-residual hit vs iter9 raw/marginal) ----
verdict <- res[precliff %in% c("full","0.6") & atp_chan == "atp",
               .(drug, resid_of, regime=precliff, obs=round(obs,3),
                 raw_repro=round(raw_repro,3), p=signif(p,3),
                 sig = p < 0.05,
                 partial_minus_raw = round(obs - raw_repro, 3))]
fwrite(verdict, file.path(OUT, "complementarity_verdict.csv"))
cat("\n--- Q2 complementarity verdict (partial residual vs raw trajectory reproducibility) ---\n")
print(verdict)

summary_obj <- list(
  seed = SEED, n_cells = nrow(dt),
  real = res, generative = gen, verdict = verdict,
  note = paste("Partial = treatment-grain analog of partial correlation on the dose-ordered",
               "well-mean trajectory; collider-immune (well grain, pre-cliff arms) and",
               "proxy-strength-immune (residual REPRODUCIBILITY, not asymmetry).")
)
saveRDS(summary_obj, file.path(OUT, "summary.rds"))
cat("\n== wrote partial_reproducibility / generative_validation / complementarity_verdict / well_trajectory .csv + summary.rds ==\n")

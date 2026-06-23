#!/usr/bin/env Rscript
# CI-asymmetry PROXY-STRENGTH confound test.
# The pdcor asymmetry (section D) "favored" T->ATP->Morph for MIC (asym +0.68) and
# T->Morph->ATP for COH. But pdcor asymmetry is confounded by PROXY STRENGTH: under a
# PURE common-cause T->C->{ATP,Morph} (NO ATP-Morph edge), conditioning on whichever
# variable is the BETTER proxy of the latent driver C screens off T more effectively,
# faking a "mediation through the better proxy."  MIC has dcor(T,ATP)=0.83 vs
# dcor(T,Morph)=0.09 -> ATP is a vastly better proxy of dose, so the test could be
# guaranteed to "find" T->ATP->Morph with NO real edge.
#
# This script simulates exactly that null and asks: does pdcor asymmetry fake the
# observed MIC-like / COH-like verdicts under pure confounding + asymmetric proxy noise?
# If yes, the CI-asymmetry is ALSO non-identifying here.
Sys.setenv(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")
suppressPackageStartupMessages({ library(data.table); library(energy) })
set.seed(20260622L)
OUT <- "/opt/GitHub/ATP_MorphMediationAnalysis/exploration_20260622/iter2"

# scenario generator: T (5 ordered dose levels x reps) -> C (latent) -> ATP, Morph
# noiseA / noiseM set proxy strength; edge_AM adds a TRUE ATP->Morph effect (0 = pure confound)
sim_ci <- function(noiseA, noiseM, edge_AM = 0, satA = TRUE, boundM = TRUE, n_per = 400L, label) {
  Tlev <- rep(seq(-1, 1, length.out = 5), each = n_per)         # ordered dose
  C <- 1.2 * Tlev + rnorm(length(Tlev), 0, 0.5)                  # latent mito-state driven by dose
  A <- 1.6 + 0.6 * C + rnorm(length(Tlev), 0, noiseA)
  if (satA) A <- pmin(A, 2.96)
  M <- 0.83 - 0.05 * C + edge_AM * scale(A)[,1] + rnorm(length(Tlev), 0, noiseM)
  if (boundM) M <- pmin(pmax(M, 0.001), 0.999)
  ds <- data.table(zT = Tlev, zA = A, zM = M)
  if (nrow(ds) > 2000) ds <- ds[sample(.N, 2000)]
  pdMA <- energy::pdcor(ds$zT, ds$zM, ds$zA)   # T,M | A
  pdAM <- energy::pdcor(ds$zT, ds$zA, ds$zM)   # T,A | M
  data.table(scenario = label, edge_AM = edge_AM,
             dcor_T_A = energy::dcor(ds$zT, ds$zA), dcor_T_M = energy::dcor(ds$zT, ds$zM),
             pdcor_T_M_given_A = pdMA, pdcor_T_A_given_M = pdAM,
             asym = pdAM - pdMA, favors = ifelse(pdAM > pdMA, "T->ATP->Morph", "T->Morph->ATP"))
}

reps <- 8L
runs <- rbindlist(lapply(1:reps, function(r){ set.seed(700 + r); rbindlist(list(
  # (1) PURE confound, ATP a MUCH better proxy (low ATP noise, high morph noise) -> MIC-like marginals
  sim_ci(noiseA = 0.15, noiseM = 0.30, edge_AM = 0, label = "pure_confound_ATP_better_proxy"),
  # (2) PURE confound, MORPH a better proxy (high ATP noise, low morph noise) -> COH-like
  sim_ci(noiseA = 0.40, noiseM = 0.05, edge_AM = 0, label = "pure_confound_Morph_better_proxy"),
  # (3) PURE confound, balanced proxies
  sim_ci(noiseA = 0.25, noiseM = 0.25, edge_AM = 0, label = "pure_confound_balanced"),
  # (4) TRUE ATP->Morph edge added on top of confound (does asym get MORE positive than (1)?)
  sim_ci(noiseA = 0.15, noiseM = 0.30, edge_AM = 0.5, label = "true_ATP_to_Morph_edge")
))}))

summ <- runs[, .(mean_asym = mean(asym), sd_asym = sd(asym),
                 mean_dcorTA = mean(dcor_T_A), mean_dcorTM = mean(dcor_T_M),
                 frac_favors_ATPtoMorph = mean(favors == "T->ATP->Morph")),
             by = scenario]
fwrite(runs, file.path(OUT, "ci_confound_raw.csv"))
fwrite(summ, file.path(OUT, "ci_confound_summary.csv"))
cat("=== CI-asymmetry proxy-strength confound test ===\n")
cat("Q: under PURE common-cause (no ATP-Morph edge), does pdcor asym fake a direction\n")
cat("   driven only by which variable is the better proxy of the latent driver?\n\n")
print(summ)
cat("\nINTERPRETATION:\n")
cat(" - If 'pure_confound_ATP_better_proxy' has asym>0 / favors T->ATP->Morph (like real MIC),\n")
cat("   the MIC verdict is explained by ATP being a better dose-proxy, NOT a real ATP->Morph edge.\n")
cat(" - If 'pure_confound_Morph_better_proxy' favors T->Morph->ATP (like real COH), same caveat.\n")
cat(" - Compare 'true_ATP_to_Morph_edge' asym vs 'pure_confound_ATP_better_proxy': only if the\n")
cat("   true-edge asym is clearly LARGER is the asymmetry adding information beyond proxy strength.\n")
cat("=== done ===\n")

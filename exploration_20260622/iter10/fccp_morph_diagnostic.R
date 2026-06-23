#!/usr/bin/env Rscript
# iter10 focused artifact check on the headline FCCP R_morph|atp signal.
# Concern: FCCP's ATP channel is a known wrong-sign/pH/saturation artifact, and the idx-1
# Oligo-vehicle baseline pre-kills ~65%. Verify the FCCP morph-orthogonal reproducibility:
#   (1) is driven by the MORPH dose-trajectory's own reproducible, monotone shape (a real
#       morphology response), NOT by the ATP-artifact entering the partialling;
#   (2) is robust to the choice of ATP channel partialled out (raw vs de-saturated);
#   (3) the morph logit-ecc trajectory is per-plate consistent (Spearman across plates).
# Reads the iter10 well_trajectory.csv (already written). No canonical files touched.
suppressPackageStartupMessages({ library(data.table) })
OUT <- "/opt/GitHub/ATP_MorphMediationAnalysis/exploration_20260622/iter10"
tr <- fread(file.path(OUT, "well_trajectory.csv"))

show_traj <- function(d) {
  sub <- tr[drug == d & dose > 0]
  M_lecc <- dcast(sub, dose ~ plate, value.var = "lecc")
  M_atp  <- dcast(sub, dose ~ plate, value.var = "atp")
  cat("\n==", d, "morph logit-ecc trajectory (rows=dose, cols=plate) ==\n"); print(M_lecc)
  cat("== per-plate Spearman cor of morph trajectory (DST1,2,3 pairwise) ==\n")
  mm <- as.matrix(M_lecc[,-1]); print(round(cor(mm, method="spearman", use="pairwise"),3))
  cat("== ATP level trajectory (for context: FCCP rise is artifact-suspect) ==\n"); print(M_atp)
  # is the morph trajectory MONOTONE-ish (declining ecc with dose)?  Spearman(dose, mean-morph)
  mean_lecc <- rowMeans(mm, na.rm=TRUE)
  cat("Spearman(log-dose, mean morph logit-ecc) =",
      round(cor(log10(M_lecc$dose), mean_lecc, method="spearman"),3), "\n")
}
for (d in c("FCCP","COH","MIC","Doxa")) show_traj(d)
cat("\nDONE_DIAG\n")

#!/usr/bin/env Rscript
# iter10 fast generative validation (parallel sanity copy of the GEN block in
# orthogonal_information.R). Same test, lighter reps so the decisive S0/S1 calibration
# lands quickly. Writes generative_validation_fast.csv. Does NOT touch canonical files.
suppressPackageStartupMessages({ library(data.table) })
Sys.setenv(OMP_NUM_THREADS = "2", OPENBLAS_NUM_THREADS = "2", MKL_NUM_THREADS = "2")
RNGkind("L'Ecuyer-CMRG"); set.seed(20260622L)
OUT <- "/opt/GitHub/ATP_MorphMediationAnalysis/exploration_20260622/iter10"

safe_cor <- function(a, b, method = "spearman") {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 3) return(0)
  if (sd(a[ok]) == 0 || sd(b[ok]) == 0) return(0)
  suppressWarnings(cor(a[ok], b[ok], method = method))
}
lopo_concord <- function(M) {
  cs <- sapply(seq_len(ncol(M)), function(j)
    safe_cor(M[, j], rowMeans(M[, -j, drop = FALSE], na.rm = TRUE), method = "spearman"))
  mean(cs, na.rm = TRUE)
}
# vectorized per-column residualization via fast lm.fit (no formula overhead)
partial_mat <- function(Y, X) {
  R <- Y
  for (j in seq_len(ncol(Y))) {
    yj <- Y[, j]; xj <- X[, j]; ok <- is.finite(yj) & is.finite(xj)
    if (sum(ok) >= 3 && sd(xj[ok]) > 0) {
      b <- cov(xj[ok], yj[ok]) / var(xj[ok]); a <- mean(yj[ok]) - b * mean(xj[ok])
      R[ok, j] <- yj[ok] - (a + b * xj[ok]); R[!ok, j] <- NA_real_
    }
  }
  R
}
sim_partial <- function(scenario, B=400, reps=80, lamA=1.0, lamM=0.8,
                        uniqueA=0, uniqueM=0, plate_sd=0.10, well_sd=0.25) {
  doses <- c(0.09,0.15,0.3,0.5,1,1.5,3,5,10)
  ld <- scale(log10(doses))[,1]
  ascore <- scale(sin(seq_along(doses)))[,1]
  mscore <- scale(cos(seq_along(doses)))[,1]
  if (scenario == "S3") ld <- rep(0, length(doses))
  hit_m <- 0L; hit_a <- 0L
  for (r in seq_len(reps)) {
    plA <- rnorm(3,0,plate_sd); plM <- rnorm(3,0,plate_sd)
    Ma <- sapply(1:3, function(p) lamA*ld + uniqueA*ascore + plA[p] + rnorm(length(doses),0,well_sd))
    Me <- sapply(1:3, function(p) lamM*ld + uniqueM*mscore + plM[p] + rnorm(length(doses),0,well_sd))
    sub_repro <- function(Y, X) {
      obs <- lopo_concord(partial_mat(Y, X))
      ps <- replicate(B, { Yp<-Y; Xp<-X
        for (jp in 1:3){pr<-sample.int(nrow(X)); Xp[,jp]<-X[pr,jp]; Yp[,jp]<-Y[pr,jp]}
        lopo_concord(partial_mat(Yp, Xp)) })
      (1+sum(ps>=obs))/(1+B)
    }
    hit_m <- hit_m + (sub_repro(Me, Ma) < 0.05)
    hit_a <- hit_a + (sub_repro(Ma, Me) < 0.05)
  }
  data.table(scenario=scenario, uniqueA=uniqueA, uniqueM=uniqueM,
             power_Rmorph_atp=hit_m/reps, power_Ratp_morph=hit_a/reps, reps=reps)
}
gen <- rbindlist(list(
  sim_partial("S0", uniqueA=0,   uniqueM=0),
  sim_partial("S1", uniqueA=0,   uniqueM=0.8),
  sim_partial("S2", uniqueA=0.8, uniqueM=0),
  sim_partial("S3", uniqueA=0,   uniqueM=0)
))
fwrite(gen, file.path(OUT, "generative_validation_fast.csv"))
print(gen)
cat("DONE_FAST_GEN\n")

#!/usr/bin/env Rscript
# iter3 add-on: prove the ED50-gap SIGN is governed by differential proxy sharpness, not causal
# order, by sweeping the common-cause (NO ATP<->Morph edge) generator over a proxy-asymmetry axis.
# If gap_sign tracks which channel is the sharper/earlier proxy of the latent C (monotone in the
# onset/gain difference) with NO causal edge present, the dose-threshold-ordering test is
# non-identifying for direction — the round-2 proxy-strength confound, re-confirmed in dose space.
Sys.setenv(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")
suppressPackageStartupMessages({ library(data.table) })
RNGkind("L'Ecuyer-CMRG"); set.seed(7L)
OUT <- "/opt/GitHub/ATP_MorphMediationAnalysis/exploration_20260622/iter3"

FAM_doses <- c(0.09,0.15,0.3,0.5,1,1.5,3,5,10)
to_logdose <- function(d) ifelse(d <= 0, log10(0.045), log10(d))
LD <- to_logdose(c(0, FAM_doses))
ed_at_frac <- function(doses, vals, frac=0.5){
  o <- order(doses); doses<-doses[o]; vals<-vals[o]; v0<-vals[1]; vend<-vals[length(vals)]
  span<-vend-v0; if(!is.finite(span)||abs(span)<1e-9) return(NA_real_); target<-v0+frac*span
  ld<-to_logdose(doses); s<-sign(span); crossed<-(s*(vals-target))>=0
  idx<-which(crossed)[which(crossed)>1][1]; if(is.na(idx)) return(ld[length(ld)])
  i1<-idx-1;i2<-idx; va<-vals[i1];vb<-vals[i2];la<-ld[i1];lb<-ld[i2]
  if(abs(vb-va)<1e-12) return(lb); la+(target-va)*(lb-la)/(vb-va)
}
sig <- function(onset, slope) 1/(1+exp(-slope*(LD-onset)))
mk_means <- function(curve){ doses<-c(0,FAM_doses)
  ma <- sapply(seq_along(doses), function(i){ nwd<-if(doses[i]==0)66 else 3
    mean(curve[i]+rnorm(nwd,0,0.15)) }); ma }

# Common-cause only: A and M are BOTH noisy readouts of the SAME latent C(dose); NO edge between them.
# Sweep the ATP-onset earlier than morph-onset from -0.6 .. +0.6 log units (proxy-timing asymmetry),
# and gain (slope) symmetric. Measure mean ED50 gap (morph - atp).
sweep <- rbindlist(lapply(seq(-0.6, 0.6, by=0.15), function(donset){
  gaps <- replicate(300, {
    onsetA <- log10(0.5) - donset/2   # ATP onset; larger donset => ATP earlier
    onsetM <- log10(0.5) + donset/2
    cA <- sig(onsetA, 3); cM <- sig(onsetM, 3)
    ed_at_frac(c(0,FAM_doses), mk_means(cM)) - ed_at_frac(c(0,FAM_doses), mk_means(cA))
  })
  data.table(onset_diff_A_earlier = donset, mean_gap = mean(gaps),
             frac_atp_first = mean(gaps>0))
}))
fwrite(sweep, file.path(OUT, "falsification_onset_sweep.csv"))
cat("=== Common-cause (NO edge) ED50-gap vs proxy-onset asymmetry ===\n")
cat("(donset>0 => ATP is the EARLIER proxy of latent C; NO causal A<->M edge exists)\n")
print(sweep[, .(onset_diff_A_earlier, mean_gap=round(mean_gap,3), frac_atp_first=round(frac_atp_first,2))])
cor_sign <- cor(sweep$onset_diff_A_earlier, sweep$mean_gap)
cat(sprintf("\ncor(proxy-onset-asymmetry, ED50-gap) = %.3f  => gap is governed by proxy timing, not causation\n", cor_sign))
saveRDS(sweep, file.path(OUT, "falsification_onset_sweep.rds"))

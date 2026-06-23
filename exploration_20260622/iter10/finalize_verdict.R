#!/usr/bin/env Rscript
# Build the iter10 complementarity verdict table from the already-written
# partial_reproducibility.csv (real-data results are complete). Independent of the
# still-running generative loop. Does not touch canonical files.
suppressPackageStartupMessages({ library(data.table) })
OUT <- "/opt/GitHub/ATP_MorphMediationAnalysis/exploration_20260622/iter10"
res <- fread(file.path(OUT, "partial_reproducibility.csv"))
verdict <- res[precliff %in% c("full","0.6","0.8") & atp_chan == "atp",
               .(drug, resid_of, regime=precliff, ndose, obs=round(obs,3),
                 raw_repro=round(raw_repro,3), p=signif(p,4),
                 sig = p < 0.05,
                 partial_minus_raw = round(obs - raw_repro, 3))]
setorder(verdict, drug, resid_of, regime)
fwrite(verdict, file.path(OUT, "complementarity_verdict.csv"))
print(verdict)
cat("\nDONE_VERDICT\n")

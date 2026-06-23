#!/usr/bin/env Rscript
# FAST positivity / overlap diagnostic for the iter6 IPW: quantify WHY IPW fails — the survivor
# and baseline-pool propensity-score distributions barely overlap (positivity violation), so the
# weights are dominated by a handful of cells. This converts "AUC~0.99" into an explicit overlap
# + weight-concentration bound. Reuses fit_selection logic; writes positivity_overlap.csv.
suppressPackageStartupMessages({ library(data.table) })
Sys.setenv(OPENBLAS_NUM_THREADS="2", OMP_NUM_THREADS="2", MKL_NUM_THREADS="2")
RNGkind("L'Ecuyer-CMRG"); set.seed(20260622L)
ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"; OUT <- file.path(ROOT, "exploration_20260622/iter6")
CLEAN <- c("well_id","cell_id","frame","timestamp","folder","plate_idx","cond_idx",
  "morph_med_fiberlen","morph_mad_fiberlen","morph_med_ecc","morph_mad_ecc",
  "morph_var_fiberlen","morph_var_ecc","cell_ecc","cell_area","atp_median","atp_mean","atp_mad","atp_var")
obj <- fread(file.path(ROOT,"MetaData/chronic-single-cell_objects.csv"), showProgress=FALSE); setnames(obj, CLEAN)
DMSO <- 3L
FEATS <- c("atp_median","morph_med_ecc","morph_var_ecc","cell_area")
db_all <- obj[cond_idx==DMSO & is.finite(atp_median)]
PTS <- list(`COH 1.5`=166L,`COH 3`=204L,`COH 5`=160L,`COH 10`=178L,`FCCP 3`=183L,`FCCP 10`=201L,
            `MIC 10`=15L,`Doxa 10`=34L,`COH 0.3 pre`=87L,`COH 1 pre`=8L)
rows <- list()
for (nm in names(PTS)) {
  pt <- PTS[[nm]]; dp <- obj[cond_idx==pt & is.finite(atp_median)]; db <- db_all
  pool <- rbind(dp[,FEATS,with=FALSE], db[,FEATS,with=FALSE])
  mu <- sapply(FEATS, function(f) mean(pool[[f]])); sg <- sapply(FEATS, function(f) sd(pool[[f]]))
  z <- function(D){ Z<-copy(D); for(f in FEATS) Z[[f]]<-(D[[f]]-mu[[f]])/sg[[f]]; Z }
  dpz<-z(dp); dbz<-z(db)
  pl <- factor(c(dp$plate_idx, db$plate_idx))
  trn<-rbind(cbind(dpz[,FEATS,with=FALSE],surv=1L),cbind(dbz[,FEATS,with=FALSE],surv=0L)); trn$pl<-pl
  form<-as.formula(paste0("surv~(",paste(FEATS,collapse="+"),")^2+",paste(sprintf("I(%s^2)",FEATS),collapse="+"),"+pl"))
  fit<-suppressWarnings(glm(form,data=trn,family=binomial()))
  ps_all<-predict(fit,type="response"); ps_surv<-ps_all[trn$surv==1]; ps_base<-ps_all[trn$surv==0]
  # overlap: fraction of survivor PS above the 99th pct of baseline PS (no baseline support there)
  base_q99<-quantile(ps_base,0.99); frac_surv_outside<-mean(ps_surv>base_q99)
  # weights and concentration
  sh<-pmin(pmax(ps_surv,1e-4),1-1e-4); w<-mean(trn$surv)/sh; cl<-quantile(w,c(.01,.99)); w<-pmin(pmax(w,cl[1]),cl[2])
  ess<-sum(w)^2/sum(w^2)
  ws<-sort(w,decreasing=TRUE); top1pct<-ceiling(0.01*length(w)); wt_top1<-sum(ws[seq_len(top1pct)])/sum(w)
  rows[[length(rows)+1]]<-data.table(drug=nm, point_idx=pt, n_surv=nrow(dp),
    auc=tryCatch({r<-rank(ps_all);n1<-sum(trn$surv==1);n0<-sum(trn$surv==0);(sum(r[trn$surv==1])-n1*(n1+1)/2)/(n1*n0)},error=function(e)NA),
    median_ps_surv=median(ps_surv), median_ps_base=median(ps_base),
    frac_surv_PS_outside_baseline_support=frac_surv_outside,
    ess_frac=ess/nrow(dp), weight_in_top1pct_cells=wt_top1)
}
pos<-rbindlist(rows); fwrite(pos, file.path(OUT,"positivity_overlap.csv"))
cat("=== POSITIVITY / OVERLAP DIAGNOSTIC ===\n")
print(pos[,.(drug, auc=round(auc,3), ps_surv=round(median_ps_surv,3), ps_base=round(median_ps_base,4),
  surv_outside_base_support=round(frac_surv_PS_outside_baseline_support,3),
  ess_frac=round(ess_frac,3), wt_top1pct=round(weight_in_top1pct_cells,3))])

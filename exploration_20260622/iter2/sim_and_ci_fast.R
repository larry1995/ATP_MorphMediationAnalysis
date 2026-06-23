#!/usr/bin/env Rscript
# Fast standalone: common-cause simulation (section E) + CI-asymmetry (section D)
# + a fast bootstrap of the control ANM delta. BLAS threads capped to avoid the
# 60-core oversubscription that bogged the main run. Mirrors anm_direction.R logic.
Sys.setenv(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")
suppressPackageStartupMessages({ library(data.table); library(energy); library(splines) })
RNGkind("L'Ecuyer-CMRG"); set.seed(20260622L)
ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
META <- file.path(ROOT, "MetaData"); OUT <- file.path(ROOT, "exploration_20260622/iter2")
CLEAN <- c("well_id","cell_id","frame","timestamp","folder","plate_idx","cond_idx",
           "morph_med_fiberlen","morph_mad_fiberlen","morph_med_ecc","morph_mad_ecc",
           "morph_var_fiberlen","morph_var_ecc","cell_ecc","cell_area",
           "atp_median","atp_mean","atp_mad","atp_var")
FAM <- list(
  FCCP = c(`1`=0, `37`=0.09, `11`=0.15, `145`=0.3, `215`=0.5, `71`=1, `64`=1.5, `183`=3, `186`=5, `201`=10),
  COH  = c(`82`=0.09, `195`=0.15, `87`=0.3, `28`=0.5, `8`=1, `166`=1.5, `204`=3, `160`=5, `178`=10),
  MIC  = c(`83`=0.15, `101`=0.3, `61`=0.5, `91`=1, `181`=1.5, `67`=3, `98`=5, `15`=10),
  Doxa = c(`53`=0.09, `151`=0.15, `188`=0.3, `130`=0.5, `114`=1, `50`=1.5, `38`=3, `196`=5, `34`=10))
DMSO <- 3L; SAT_CEIL <- 2.9; KN <- 400L

gk <- function(z){ d<-as.matrix(dist(z)); s<-median(d[upper.tri(d)]); if(s==0||is.na(s))s<-1; exp(-(d^2)/(2*s^2)) }
hsic_nhsic <- function(x,y){ n<-length(x); H<-diag(n)-1/n; Kxc<-H%*%gk(x)%*%H; Kyc<-H%*%gk(y)%*%H
  hxy<-sum(Kxc*Kyc); hxx<-sum(Kxc*Kxc); hyy<-sum(Kyc*Kyc); hxy/sqrt(hxx*hyy) }
anm_dir <- function(cause,effect,idx){
  fit<-tryCatch(lm(effect~ns(cause,df=7)),error=function(e)lm(effect~cause)); r<-residuals(fit)
  list(nhsic=hsic_nhsic(cause[idx],r[idx]),resid=r) }
gaussianize <- function(v) qnorm((rank(v,ties.method="average")-0.5)/length(v))
run_anm <- function(x,y,scale="native",nperm=120L){
  if(scale=="rank"){x<-gaussianize(x);y<-gaussianize(y)}
  n<-length(x); idx<-if(n<=KN)seq_len(n) else sample(n,KN)
  fwd<-anm_dir(x,y,idx); rev<-anm_dir(y,x,idx); delta<-rev$nhsic-fwd$nhsic
  pd<-replicate(nperm,{ys<-sample(y);j<-if(n<=KN)seq_len(n) else sample(n,KN)
    anm_dir(ys,x,j)$nhsic-anm_dir(x,ys,j)$nhsic})
  data.table(scale=scale,n=n,nhsic_fwd_ATPtoMorph=fwd$nhsic,nhsic_rev_MorphtoATP=rev$nhsic,
             delta=delta,dir=ifelse(delta>0,"ATP->Morph","Morph->ATP"),
             p_perm=(1+sum(abs(pd)>=abs(delta)))/(nperm+1)) }

obj <- fread(file.path(META,"chronic-single-cell_objects.csv"),showProgress=FALSE); setnames(obj,CLEAN)
obj[,plate:=factor(plate_idx,levels=1:3,labels=c("DST1","DST2","DST3"))]
obj <- obj[is.finite(atp_median)&is.finite(morph_med_ecc)&is.finite(morph_var_ecc)&is.finite(atp_var)]

# ---- E. COMMON-CAUSE SIM (decisive control) ----
cat(">> common-cause simulation\n")
sim_rows<-list(); n_sim<-1500L
for(rep in 1:8){ set.seed(300+rep)
  C<-rnorm(n_sim)
  A<-pmin(1.6+0.5*C+0.15*C^2+rnorm(n_sim,0,0.4), 2.96)            # saturating ATP
  M<-pmin(pmax(0.83+0.04*C-0.01*C^2+rnorm(n_sim,0,0.10),0.001),0.999)  # bounded ecc
  for(sc in c("native","rank")){ r<-run_anm(A,M,scale=sc,nperm=80L); r[,`:=`(rep=rep,scale_run=sc)]; sim_rows[[length(sim_rows)+1]]<-r } }
sim<-rbindlist(sim_rows,fill=TRUE)
sim_summary<-sim[,.(mean_delta=mean(delta),sd_delta=sd(delta),frac_dir_ATPtoMorph=mean(dir=="ATP->Morph"),
                    frac_signif=mean(p_perm<0.05),
                    dir_consistency=max(mean(dir=="ATP->Morph"),mean(dir=="Morph->ATP"))),by=scale]
fwrite(sim,file.path(OUT,"common_cause_sim_raw.csv")); fwrite(sim_summary,file.path(OUT,"common_cause_sim.csv"))
cat("   sim_summary:\n"); print(sim_summary)

# ---- E2. REVERSED common-cause: make MORPH the more-saturated/curved one ----
# If the ANM 'ATP->Morph' verdict is just 'pick the more-distorted marginal as effect',
# then swapping which channel carries the curvature+ceiling should FLIP the verdict.
cat(">> reversed-distortion common-cause simulation\n")
sim2_rows<-list()
for(rep in 1:8){ set.seed(400+rep)
  C<-rnorm(n_sim)
  A<-1.6+0.5*C+rnorm(n_sim,0,0.4)                                  # ATP near-linear, unsaturated
  M<-pmin(pmax(0.83+0.04*C+0.03*C^2+rnorm(n_sim,0,0.10),0.001),0.999)  # morph curved+bounded harder
  for(sc in c("native","rank")){ r<-run_anm(A,M,scale=sc,nperm=80L); r[,`:=`(rep=rep,scale_run=sc)]; sim2_rows[[length(sim2_rows)+1]]<-r } }
sim2<-rbindlist(sim2_rows,fill=TRUE)
sim2_summary<-sim2[,.(mean_delta=mean(delta),frac_dir_ATPtoMorph=mean(dir=="ATP->Morph"),
                      frac_signif=mean(p_perm<0.05)),by=scale]
fwrite(sim2,file.path(OUT,"common_cause_sim_reversed_raw.csv")); fwrite(sim2_summary,file.path(OUT,"common_cause_sim_reversed.csv"))
cat("   reversed sim_summary:\n"); print(sim2_summary)

# ---- D. CI-asymmetry (pdcor) per family with continuous dose T ----
cat(">> conditional-independence asymmetry (pdcor)\n")
ci_rows<-list()
for(f in names(FAM)){ ids<-as.integer(names(FAM[[f]])); d<-obj[cond_idx%in%ids]
  d[,lT:=log10(pmax(FAM[[f]][as.character(cond_idx)],0.045))]; d<-d[is.finite(lT)]
  pc<-function(v)v-ave(v,d$plate)
  d[,`:=`(zT=pc(lT),zA=pc(atp_median),zM=pc(morph_med_ecc))]
  ds<-if(nrow(d)<=2000) d else d[sample(.N,2000)]
  pdMA<-tryCatch(energy::pdcor(ds$zT,ds$zM,ds$zA),error=function(e)NA_real_)
  pdAM<-tryCatch(energy::pdcor(ds$zT,ds$zA,ds$zM),error=function(e)NA_real_)
  ci_rows[[length(ci_rows)+1]]<-data.table(family=f,n=nrow(ds),
    dcor_T_A=energy::dcor(ds$zT,ds$zA),dcor_T_M=energy::dcor(ds$zT,ds$zM),dcor_A_M=energy::dcor(ds$zA,ds$zM),
    pdcor_T_M_given_A=pdMA,pdcor_T_A_given_M=pdAM,asym=pdAM-pdMA,
    favors=ifelse(pdAM>pdMA,"T->ATP->Morph","T->Morph->ATP")) }
ci_asym<-rbindlist(ci_rows,fill=TRUE); fwrite(ci_asym,file.path(OUT,"ci_asymmetry.csv"))
cat("   ci_asymmetry:\n"); print(ci_asym)

# ---- F. bootstrap stability of the control-level ANM delta (does dir flip across resamples?) ----
cat(">> bootstrap of control ANM delta (native)\n")
ctrl<-obj[cond_idx==DMSO]; cs<-ctrl[sample(.N,min(.N,4000))]
boot<-rbindlist(lapply(1:30,function(b){ set.seed(500+b)
  bb<-cs[sample(.N,.N,replace=TRUE)]; run_anm(bb$atp_median,bb$morph_med_ecc,scale="native",nperm=1L)[,.(delta,dir)] }))
cat(sprintf("   control native delta: mean %.4f, frac ATP->Morph %.2f (n_boot=30)\n",
            mean(boot$delta),mean(boot$dir=="ATP->Morph")))
fwrite(boot,file.path(OUT,"control_anm_bootstrap.csv"))
cat(">> DONE fast sim+ci\n")

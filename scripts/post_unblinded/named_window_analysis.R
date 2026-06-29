#!/usr/bin/env Rscript
# named_window_analysis.R — POST-UNBLIND, USER-DIRECTED named-window screen. Takes a user-supplied
# name -> Compound_NN mapping (NOT the private key) + the exact dose windows requested, computes the
# well-level A (ATeam) and M (morphology) dose-response over each named window from the BLINDED landscape,
# and writes a conclusion table LABELLED WITH THE REAL NAMES to results/post_unblinded/ (the frozen blinded
# results are never touched). Descriptive only: a dose-level slope is NOT cell coupling and NOT a proportional ratio.
#
# Reads : results/blinded/04_categorical_dose_landscape.csv, results/blinded/07_within_well_coupling.csv (public).
# Writes: results/post_unblinded/named_window_conclusions.csv.

suppressPackageStartupMessages(library(data.table))
ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
RES  <- file.path(ROOT, "results", "blinded")
OUT  <- file.path(ROOT, "results", "post_unblinded"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
T_WEAK <- 2.0; T_STRONG <- 3.2; ALPHA <- 0.05; DENOM_GATE_T <- 3.2; RETENTION_MIN <- 0.60

# honest local slope-ratio bM/bA verdict (same gates as the blinded screen): report ONLY if denominator strong
# (|t_bA|>=3.2), Fieller bounded, BOTH channels monotone (lack-of-fit p>=0.05), denominator survives leave-one-well-out,
# and retention passes; else WITHHELD (slopes exist but bM/bA is not a well-defined quantity).
ratio_verdict <- function(w) {
  nd <- uniqueN(w$dose_uM); np <- uniqueN(w$plate_id); p <- 2L + (np - 1L)
  na <- list(ratio=NA_real_, flo=NA_real_, fhi=NA_real_, verdict="insufficient_data")
  if (nd < 3 || np < 2 || nrow(w) - p < 1L) return(na)
  ld <- log10(w$dose_uM); pf <- factor(w$plate_id); n <- nrow(w); df <- n - p
  fA <- lm(w$A_level ~ ld + pf); fM <- lm(w$M_level ~ ld + pf)
  sA <- summary(fA)$coef; sM <- summary(fM)$coef
  bA <- sA["ld","Estimate"]; seA <- sA["ld","Std. Error"]; tA <- sA["ld","t value"]
  bM <- sM["ld","Estimate"]; seM <- sM["ld","Std. Error"]
  if (!is.finite(tA) || bA == 0) return(na)
  sigma_AM <- sum(residuals(fA)*residuals(fM))/df
  X <- model.matrix(fA); di <- which(colnames(X)=="ld"); cAB <- sigma_AM * solve(crossprod(X))[di,di]
  tc <- qt(0.975, df); vA <- seA^2; vM <- seM^2; a <- bA^2 - tc^2*vA; b <- -2*bA*bM + 2*tc^2*cAB; cc <- bM^2 - tc^2*vM
  bounded <- a > 0; flo <- NA_real_; fhi <- NA_real_
  if (bounded) { disc <- b^2 - 4*a*cc; if (disc >= 0) { r1 <- (-b-sqrt(disc))/(2*a); r2 <- (-b+sqrt(disc))/(2*a); flo <- min(r1,r2); fhi <- max(r1,r2) } }
  rkf <- factor(w$dose_uM)
  lofA <- tryCatch(anova(fA, lm(w$A_level~rkf+pf))[2,"Pr(>F)"], error=function(e) NA_real_)
  lofM <- tryCatch(anova(fM, lm(w$M_level~rkf+pf))[2,"Pr(>F)"], error=function(e) NA_real_)
  lowo_t <- vapply(seq_len(n), function(k){ s <- w[-k]; if (uniqueN(s$dose_uM)<2||uniqueN(s$plate_id)<2) return(NA_real_)
    lds <- log10(s$dose_uM); pfs <- factor(s$plate_id); abs(summary(lm(s$A_level~lds+pfs))$coef["lds","t value"]) }, numeric(1))
  ok <- abs(tA) >= DENOM_GATE_T & bounded & (is.na(lofA)|lofA>=ALPHA) & (is.na(lofM)|lofM>=ALPHA) &
        all(!is.na(lowo_t)) && min(lowo_t) >= DENOM_GATE_T & all(w$retention >= RETENTION_MIN)
  list(ratio=bM/bA, flo=flo, fhi=fhi, verdict = if (isTRUE(ok)) "reported" else "withheld")
}

# ============================ USER MAPPING (fill blind_compound_id) ============================
# FCCP+Oligo is the only continuous 9-dose titration => Compound_018. Paste the rest from your decode key:
MAP <- c(                                  # from .atpmm_private/keys/01_unblinding_key_compounds.csv
  "FCCP+Oligo"       = "Compound_018",      # key: "FCCP - 10" (the continuous titration)
  "COH-SR4"          = "Compound_015",
  "dihydrorotenone"  = "Compound_009",
  "AMPK_Activator_2" = "Compound_011",      # key: "AMPK activator 2 hydrochloride"
  "Visomitin"        = "Compound_014",
  "Chelerythrine"    = "Compound_022",      # base; Compound_024 = "Chelerythrine chloride" (separate salt)
  "CIL56"            = "Compound_012"
)
# ============================ WINDOWS (your specified ranges, uM) ============================
WIN <- data.table(
  name    = c("FCCP+Oligo","FCCP+Oligo","COH-SR4","COH-SR4","dihydrorotenone","AMPK_Activator_2","Visomitin","Chelerythrine","CIL56"),
  window  = c("low","high","low","high","full","high","mid","high","mid"),
  dose_lo = c(0.3, 1.5, 0.15, 1.0, 0.0, 3.0, 0.5, 1.0, 0.5),
  dose_hi = c(1.0, 10.0, 1.0, 3.0, Inf, 10.0, 3.0, 5.0, 3.0))
# ===========================================================================================

land <- fread(file.path(RES, "04_categorical_dose_landscape.csv"))
cpl  <- fread(file.path(RES, "07_within_well_coupling.csv"))
fit_feat <- function(w, fcol) {
  nd <- uniqueN(w$dose_uM); np <- uniqueN(w$plate_id); p <- 2L + (np - 1L)   # intercept + slope + (np-1) plate dummies
  if (nd < 2 || np < 2 || nrow(w) - p < 1L)                                  # need residual df >= 1 for a slope t
    return(list(b=NA_real_, t=NA_real_, lofp=NA_real_, nd=nd))
  ld <- log10(w$dose_uM); pf <- factor(w$plate_id); y <- w[[fcol]]
  out <- tryCatch({ f <- lm(y ~ ld + pf); s <- summary(f)$coef
    lofp <- if (nd >= 3) tryCatch(anova(f, lm(y ~ factor(w$dose_uM) + pf))[2,"Pr(>F)"], error=function(e) NA_real_) else NA_real_
    list(b = s["ld","Estimate"], t = s["ld","t value"], lofp = lofp, nd = nd) },
    error = function(e) list(b=NA_real_, t=NA_real_, lofp=NA_real_, nd=nd))
  if (!is.finite(out$t)) { out$b <- NA_real_; out$t <- NA_real_ }            # df=0 / collinear -> NaN slope t
  out
}
wrd <- function(b,t,lofp,nd){ if(is.na(t)) return("undeterminable")
  resp<-abs(t)>=T_WEAK; strong<-abs(t)>=T_STRONG; nm<-nd>=3 && !is.na(lofp) && lofp<ALPHA
  paste0(if(!resp)"flat" else if(b>0)"up" else "down", if(resp&&!strong)" (weak)" else "", if(nm)", non-monotone" else "") }

VALID_IDS <- unique(land$blind_compound_id)
.filled <- MAP[!is.na(MAP) & nzchar(MAP)]; DUP_IDS <- unique(.filled[duplicated(.filled)])  # a Compound_NN assigned to >1 name
flag_row <- function(i, bid, status, msg) data.table(
  name=WIN$name[i], window=WIN$window[i], blind_compound_id=if (is.null(bid)) NA_character_ else bid,
  status=status, n_doses=NA_integer_, dose_lo=WIN$dose_lo[i], dose_hi=WIN$dose_hi[i],
  A_slope=NA_real_, A_t=NA_real_, A_dir=NA_character_, M_slope=NA_real_, M_t=NA_real_, M_dir=NA_character_,
  joint=NA_character_, coupling_pearson=NA_real_, coupling_spearman=NA_real_, spans_regime_boundary=NA, n_plates=NA_integer_, conclusion=msg)

rows <- lapply(seq_len(nrow(WIN)), function(i) {
  nm <- WIN$name[i]; bid <- unname(MAP[nm])
  if (is.na(bid) || bid == "") return(flag_row(i, NULL, "MAPPING_MISSING", "(provide blind_compound_id)"))
  if (bid %in% DUP_IDS) return(flag_row(i, bid, "DUPLICATE_MAPPING", sprintf("'%s' is mapped to more than one compound name — each name must map to a distinct id", bid)))
  if (!(bid %in% VALID_IDS)) return(flag_row(i, bid, "INVALID_COMPOUND_ID", sprintf("'%s' is not a blinded compound id present in the data", bid)))
  wl <- land[blind_compound_id==bid & eligible_for_dose_axis==TRUE & dose_uM>=WIN$dose_lo[i] & dose_uM<=WIN$dose_hi[i] &
             feature %in% c("A_level","M_level"), .(well_id, plate_id, solvent_regime, dose_uM, retention, feature, mean)]
  w <- dcast(wl, well_id+plate_id+solvent_regime+dose_uM+retention ~ feature, value.var="mean")
  if (nrow(w) == 0L) return(flag_row(i, bid, "NO_WELLS_IN_WINDOW", sprintf("no eligible wells for %s in [%g,%g] uM", bid, WIN$dose_lo[i], WIN$dose_hi[i])))
  fA<-fit_feat(w,"A_level"); fM<-fit_feat(w,"M_level")
  if (!is.finite(fA$t) || !is.finite(fM$t)) return(flag_row(i, bid, "INSUFFICIENT_FOR_SLOPE",
      sprintf("slope not estimable for %s in [%g,%g] uM (%d dose(s), %d plate(s), %d wells; need residual df>=1)",
              bid, WIN$dose_lo[i], WIN$dose_hi[i], fA$nd, uniqueN(w$plate_id), nrow(w))))
  Aresp<-!is.na(fA$t)&&abs(fA$t)>=T_WEAK; Mresp<-!is.na(fM$t)&&abs(fM$t)>=T_WEAK
  jp <- if(!Aresp&&!Mresp)"no_dose_response" else if(Aresp&&!Mresp)"A_only" else if(!Aresp&&Mresp)"M_only" else if(sign(fA$b)!=sign(fM$b))"opposite_direction" else "same_direction"
  cc <- cpl[blind_compound_id==bid & dose_uM>=WIN$dose_lo[i] & dose_uM<=WIN$dose_hi[i] & include==TRUE]
  rv <- ratio_verdict(w)
  data.table(name=nm, window=WIN$window[i], blind_compound_id=bid, status="ok", n_doses=fA$nd,
    dose_lo=min(w$dose_uM), dose_hi=max(w$dose_uM),
    A_slope=round(fA$b,3), A_t=round(fA$t,2), A_dir=wrd(fA$b,fA$t,fA$lofp,fA$nd),
    M_slope=round(fM$b,3), M_t=round(fM$t,2), M_dir=wrd(fM$b,fM$t,fM$lofp,fM$nd),
    joint=jp, ratio_bM_bA=round(rv$ratio,3), fieller_lo=round(rv$flo,3), fieller_hi=round(rv$fhi,3), ratio_verdict=rv$verdict,
    coupling_pearson=if(nrow(cc))round(median(cc$r_pearson),3) else NA_real_,
    coupling_spearman=if(nrow(cc))round(median(cc$r_spearman),3) else NA_real_,
    spans_regime_boundary=uniqueN(w$solvent_regime)>1, n_plates=uniqueN(w$plate_id),
    conclusion=sprintf("A %s; M %s; %s; slope-ratio %s (dose-level trend, not cell coupling)", wrd(fA$b,fA$t,fA$lofp,fA$nd), wrd(fM$b,fM$t,fM$lofp,fM$nd), jp, rv$verdict))
})
tab <- rbindlist(rows, fill = TRUE)
cat("\n== named-window conclusions ==\n"); print(tab[, .(name, window, bid=blind_compound_id, nD=n_doses,
    A=sprintf("%+.2f(t%s)",A_slope,A_t), M=sprintf("%+.2f(t%s)",M_slope,M_t), joint, rP=coupling_pearson, xreg=spans_regime_boundary, status)])
unresolved <- tab[status != "ok"]
if (nrow(unresolved)) { cat("\n-- UNRESOLVED windows (NOT valid results; fix and re-run) --\n")
  print(unresolved[, .(name, window, blind_compound_id, status, conclusion)]) }
fwrite(tab, file.path(OUT, "named_window_conclusions.csv"))
cat(sprintf("\nwrote %s (%d windows; %d resolved=ok; %d unresolved)\n",
            file.path(OUT,"named_window_conclusions.csv"), nrow(tab), tab[status=="ok",.N], nrow(unresolved)))

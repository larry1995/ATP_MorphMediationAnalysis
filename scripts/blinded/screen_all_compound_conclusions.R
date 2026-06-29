#!/usr/bin/env Rscript
# screen_all_compound_conclusions.R — BLINDED DESCRIPTIVE SCREEN (SUMMARY.md-style): one conclusion row per
# (blinded compound x solvent regime) for EVERY dose-axis compound — NOT a strict pass/fail nomination. For each
# series it reports the A (ATeam) and M (morphology) well-level dose-response (slope, t, monotonicity), the joint
# dose-level pattern, the within-well cell-level coupling (with the ~0 caveat), and QC. The two solvent regimes are
# the natural LOW/HIGH dose split for standard compounds (the 0.3<->0.5 boundary); a continuous titration shows as one
# series. FIREWALL: sources ONLY _common_public.R; reads ONLY results/blinded/*. Descriptive only — a dose-level
# trend is NOT cell coupling and NOT a proportional ratio.
#
# Output: results/blinded/all_compound_conclusions.csv (+ a printed readable table).

source("/opt/GitHub/ATP_MorphMediationAnalysis/scripts/blinded/_common_public.R")
SCRIPT <- "screen_all_compound_conclusions"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")
ALPHA <- 0.05; T_WEAK <- 2.0   # |t|>=T_WEAK = nominal dose response (descriptive); |t|>=DENOM_GATE_T(3.2) = strong

JOINT <- c("opposite_direction","same_direction","A_only","M_only","no_dose_response","single_well_or_undeterminable")
DENY  <- c("up","down","flat","strong","weak","non_monotone","monotone")   # plain descriptors used in the conclusion text

land <- fread(file.path(OUT, "04_categorical_dose_landscape.csv"))
cpl  <- fread(file.path(OUT, "07_within_well_coupling.csv"))
roles <- unique(fread(PUB_MANIFEST)[, .(blind_compound_id, solvent_regime, analysis_role)])

deny_scan <- function(x, ctx) { hay <- tolower(paste(unlist(x), collapse = " "))
  hit <- PUBLIC_DENY[vapply(PUBLIC_DENY, function(t) grepl(paste0("(^| |_|/)", t, "($| |_|/|\\.|,)"), hay), logical(1))]
  assert_or_stop(length(hit) == 0, sprintf("denylist token in %s: %s", ctx, paste(hit, collapse = ","))) }

# every dose-axis (compound x regime) series with >= 2 doses on >= 2 plates
series <- unique(land[eligible_for_dose_axis == TRUE & blind_compound_id != "",
                      .(blind_compound_id, solvent_regime)])
setorder(series, blind_compound_id, solvent_regime)

fit_feat <- function(w, fcol) {                       # well-level lm <feature-mean> ~ log10(dose) + plate
  if (nrow(w) < 4 || uniqueN(w$dose_uM) < 2 || uniqueN(w$plate_id) < 2) return(list(b=NA,t=NA,lofp=NA_real_,nd=uniqueN(w$dose_uM)))
  ld <- log10(w$dose_uM); pf <- factor(w$plate_id); y <- w[[fcol]]
  f <- lm(y ~ ld + pf); s <- summary(f)$coef
  lofp <- if (uniqueN(w$dose_uM) >= 3) tryCatch(anova(f, lm(y ~ factor(w$within_regime_dose_rank) + pf))[2,"Pr(>F)"], error=function(e) NA_real_) else NA_real_
  list(b = s["ld","Estimate"], t = s["ld","t value"], lofp = lofp, nd = uniqueN(w$dose_uM))
}
dir_flags <- function(ft) {
  resp <- !is.na(ft$t) && abs(ft$t) >= T_WEAK; strong <- !is.na(ft$t) && abs(ft$t) >= DENOM_GATE_T
  nonmono <- !is.na(ft$lofp) && ft$lofp < ALPHA
  list(resp = resp, strong = strong, nonmono = nonmono, sign = if (is.na(ft$b)) 0L else as.integer(sign(ft$b)))
}
word <- function(d) paste0(if (!d$resp) "flat" else if (d$sign > 0) "up" else "down",
                           if (d$resp && !d$strong) " (weak)" else "", if (d$nonmono) ", non_monotone" else "")

# honest local slope-ratio bM/bA verdict (SUMMARY.md-style), applied uniformly: report ONLY if the denominator is
# strong (|t_bA|>=3.2), the Fieller interval is bounded, BOTH channels are monotone (lack-of-fit p>=0.05), the
# denominator survives leave-one-well-out, and retention passes. Otherwise the ratio is WITHHELD (same gates that
# correctly withhold the C021 ratio). A withheld ratio means the slopes exist but bM/bA is not a well-defined quantity.
ratio_verdict <- function(w) {
  nd <- uniqueN(w$dose_uM); np <- uniqueN(w$plate_id); p <- 2L + (np - 1L)
  na <- list(ratio=NA_real_, flo=NA_real_, fhi=NA_real_, denom=NA, bounded=NA, Amono=NA, Mmono=NA, lowo=NA, ret=NA, verdict="insufficient_data")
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
  denom <- abs(tA) >= DENOM_GATE_T; Amono <- is.na(lofA) | lofA >= ALPHA; Mmono <- is.na(lofM) | lofM >= ALPHA
  lowo <- all(!is.na(lowo_t)) && min(lowo_t) >= DENOM_GATE_T; ret <- all(w$retention >= RETENTION_MIN)
  report <- denom & bounded & Amono & Mmono & lowo & ret
  list(ratio=bM/bA, flo=flo, fhi=fhi, denom=denom, bounded=bounded, Amono=Amono, Mmono=Mmono, lowo=lowo, ret=ret,
       verdict = if (report) "reported" else "withheld")
}

rows <- lapply(seq_len(nrow(series)), function(i) {
  cmp <- series$blind_compound_id[i]; reg <- series$solvent_regime[i]
  wl <- land[blind_compound_id == cmp & solvent_regime == reg & eligible_for_dose_axis == TRUE &
             feature %in% c("A_level","M_level"),
             .(well_id, plate_id, within_regime_dose_rank, dose_uM, feature, mean, retention)]
  w <- dcast(wl, well_id + plate_id + within_regime_dose_rank + dose_uM + retention ~ feature, value.var = "mean")
  fA <- fit_feat(w, "A_level"); fM <- fit_feat(w, "M_level"); dA <- dir_flags(fA); dM <- dir_flags(fM)
  jp <- if (fA$nd < 2) "single_well_or_undeterminable"
        else if (!dA$resp && !dM$resp) "no_dose_response"
        else if (dA$resp && !dM$resp) "A_only"
        else if (!dA$resp && dM$resp) "M_only"
        else if (dA$sign != dM$sign) "opposite_direction"
        else "same_direction"
  cc <- cpl[blind_compound_id == cmp & solvent_regime == reg & include == TRUE]
  role <- roles[blind_compound_id == cmp & solvent_regime == reg, analysis_role[1]]
  rv <- ratio_verdict(w)
  concl <- sprintf("A %s; M %s; %s; slope-ratio %s (dose-level trend, not cell coupling)", word(dA), word(dM), jp, rv$verdict)
  data.table(blind_compound_id = cmp, solvent_regime = reg, analysis_role = role,
             n_doses = fA$nd, dose_lo = min(w$dose_uM), dose_hi = max(w$dose_uM), n_plates = uniqueN(w$plate_id),
             A_slope = fA$b, A_t = fA$t, A_responsive = dA$resp, A_strong = dA$strong, A_nonmonotone = dA$nonmono, A_sign = dA$sign,
             M_slope = fM$b, M_t = fM$t, M_responsive = dM$resp, M_strong = dM$strong, M_nonmonotone = dM$nonmono, M_sign = dM$sign,
             joint_pattern = jp,
             ratio_bM_bA = rv$ratio, fieller_lo = rv$flo, fieller_hi = rv$fhi, ratio_denom_strong = rv$denom,
             ratio_fieller_bounded = rv$bounded, A_monotone = rv$Amono, M_monotone = rv$Mmono, ratio_lowo_ok = rv$lowo,
             ratio_retention_ok = rv$ret, ratio_verdict = rv$verdict,
             coupling_pearson = if (nrow(cc)) median(cc$r_pearson) else NA_real_,
             coupling_spearman = if (nrow(cc)) median(cc$r_spearman) else NA_real_,
             median_retention = median(w$retention), n_wells = nrow(w), conclusion = concl)
})
tab <- rbindlist(rows)
# rank "interestingness": both channels responding, then strong, then |slopes|
tab[, interest := A_responsive + M_responsive + A_strong + M_strong]
setorder(tab, -interest, -A_strong, blind_compound_id, solvent_regime)

# ---- gates + leak guard ----
assert_or_stop(nrow(tab) == nrow(series), "row count != series count")
assert_or_stop(tab[!(joint_pattern %in% JOINT), .N] == 0L, "an invalid joint_pattern was produced")
deny_scan(tab$conclusion, "conclusion text")
assert_public_clean(tab[, !c("conclusion")], allow_vocab = c(JOINT, "reported","withheld","insufficient_data"), context = "all-compound conclusions")

cat(sprintf("\n== Descriptive all-compound conclusion table: %d (compound x regime) series ==\n", nrow(tab)))
cat("(A=ATeam, M=morphology; well-level slope on log10 dose+plate; |t|>=3.2 strong, >=2 weak; coupling = median per-well cell-level r)\n\n")
print(tab[, .(blind_compound_id, regime = sub("SolventRegime_","SR", solvent_regime), nD = n_doses,
              A = sprintf("%+.2f(t%.1f)%s", A_slope, A_t, ifelse(A_nonmonotone,"~",ifelse(A_strong,"*",ifelse(A_responsive,"+","")))),
              M = sprintf("%+.2f(t%.1f)%s", M_slope, M_t, ifelse(M_nonmonotone,"~",ifelse(M_strong,"*",ifelse(M_responsive,"+","")))),
              joint_pattern, rP = round(coupling_pearson,3))])
cat("\nlegend: * strong(|t|>=3.2)  + weak(|t|>=2)  ~ non-monotone (lack-of-fit p<0.05)\n")
cat(sprintf("\nboth-channel responders: %d ; A-only: %d ; M-only: %d ; no response: %d\n",
            tab[A_responsive & M_responsive, .N], tab[joint_pattern=="A_only", .N], tab[joint_pattern=="M_only", .N], tab[joint_pattern=="no_dose_response", .N]))

safe_fwrite(tab, file.path(OUT, "all_compound_conclusions.csv"))
log_line(SCRIPT, sprintf("wrote all_compound_conclusions.csv (%d series) | firewall+leak-guard clean", nrow(tab)))
cat("\n== descriptive screen PASSED ==\n")

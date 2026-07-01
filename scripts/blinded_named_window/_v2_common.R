# _v2_common.R
# Shared analysis machinery for the v2 clean-cells named-window rebuild.
# The statistical core (fit_endpoint, fieller_ratio, fit_pair, fit_association_slope)
# is COPIED VERBATIM from the v1 layer (scripts/blinded_named_window/01 & 02) so the
# strict gates, SUR shared-design covariance, Fieller intervals, one-slope adequacy,
# plate consistency, leave-one-plate stability, retention and saturation gates behave
# IDENTICALLY to v1. Only the endpoint COLUMNS differ (winsor-mean / variance / entropy).
# Requires _feature_config_v2_clean_cells.R to be sourced first (thresholds, winsor_mean).
suppressPackageStartupMessages({ library(data.table) })

# ---- numeric / formatting helpers (verbatim from v1) ------------------------
collapse_vals <- function(x) { x <- x[!is.na(x)]; if (!length(x)) return(""); paste(sort(unique(as.character(x))), collapse = ";") }
collapse_num  <- function(x) { x <- sort(unique(x[is.finite(x)])); if (!length(x)) return(""); paste(format(x, trim = TRUE, scientific = FALSE), collapse = ";") }
fmt_num <- function(x, digits = 4) ifelse(is.finite(x), format(round(x, digits), trim = TRUE, scientific = FALSE), "")
paste_reasons <- function(...) {
  vals <- unlist(list(...), use.names = FALSE); vals <- vals[nzchar(vals) & !is.na(vals)]
  toks <- trimws(unlist(strsplit(vals, ";"), use.names = FALSE)); toks <- toks[nzchar(toks)]
  toks <- sub("^(?i)retention qc failed$", "retention_qc_failed", toks, perl = TRUE)
  toks <- sub("^(?i)multi[- ]?regime.*", "multi_regime_or_regime_crossing", toks, perl = TRUE)
  if (!length(toks)) "" else paste(unique(toks), collapse = "; ")
}
qv   <- function(x, p) { x <- x[is.finite(x)]; if (!length(x)) return(NA_real_); as.numeric(quantile(x, p, names = FALSE, type = 7, na.rm = TRUE)) }
mad1 <- function(x) { x <- x[is.finite(x)]; if (!length(x)) return(NA_real_); stats::mad(x, constant = 1, na.rm = TRUE) }
iqr1 <- function(x) { x <- x[is.finite(x)]; if (!length(x)) return(NA_real_); IQR(x, na.rm = TRUE) }
logit_clip <- function(x) qlogis(pmin(pmax(x, LOGIT_EPS), 1 - LOGIT_EPS))
safe_cor <- function(x, y, method) {
  ok <- is.finite(x) & is.finite(y); if (sum(ok) < 10L) return(NA_real_)
  if (sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_); suppressWarnings(cor(x[ok], y[ok], method = method))
}
feature_word <- function(b, t) {
  if (!is.finite(t)) return("not estimable")
  if (abs(t) < 2) return("no nominal dose slope")
  paste0(ifelse(b >= 0, "positive", "negative"), " mathematical slope",
         ifelse(abs(t) >= DENOM_GATE_T, " (strong)", " (nominal)"))
}
response_flag <- function(t) is.finite(t) && abs(t) >= 2
strong_flag   <- function(t) is.finite(t) && abs(t) >= DENOM_GATE_T
select_doses  <- function(avail, selector, dmin, dmax) {
  avail <- sort(unique(avail[is.finite(avail)]))
  if (selector == "full") return(avail)
  if (selector == "last_three") return(tail(avail, 3))
  avail[avail >= dmin & avail <= dmax]
}
sha256_of <- function(path) { out <- system2("sha256sum", shQuote(path), stdout = TRUE); strsplit(trimws(out), "\\s+")[[1]][1] }

# ---- endpoint fit: lm(y ~ log10(dose) + plate) + all per-endpoint gates ------
# (verbatim from v1; expects columns dose_uM, plate_id, retention,
#  baseline_reference_n_wells, baseline_reference_is_singleton,
#  flag_ateam_ceiling_accum, flag_ateam_floor_accum in `w`.)
fit_endpoint <- function(w, ycol) {
  d <- copy(w[is.finite(get(ycol)) & is.finite(dose_uM) & dose_uM > 0])
  nd <- uniqueN(d$dose_uM); np <- uniqueN(d$plate_id)
  out <- list(endpoint = ycol, n_wells = nrow(d), n_dose_levels = nd, n_plates = np,
              b = NA_real_, se = NA_real_, t = NA_real_, p = NA_real_,
              df = NA_integer_, one_slope_adequacy = FALSE, lack_of_fit_p = NA_real_,
              plate_consistency = FALSE, plate_slope_sign_agreement = NA_real_,
              lopo_stable = FALSE, min_retention = NA_real_, retention_qc = FALSE,
              baseline_reference_n_wells_min = NA_integer_, baseline_reference_is_singleton = NA,
              saturation_qc = FALSE)
  if (!nrow(d)) return(out)
  out$min_retention <- suppressWarnings(min(d$retention, na.rm = TRUE))
  out$retention_qc <- is.finite(out$min_retention) && out$min_retention >= RETENTION_MIN
  out$baseline_reference_n_wells_min <- suppressWarnings(min(d$baseline_reference_n_wells, na.rm = TRUE))
  out$baseline_reference_is_singleton <- any(d$baseline_reference_is_singleton %in% TRUE, na.rm = TRUE)
  out$saturation_qc <- !any(d$flag_ateam_ceiling_accum %in% TRUE | d$flag_ateam_floor_accum %in% TRUE, na.rm = TRUE)
  if (nd < 2L || np < 2L) return(out)
  d[, `:=`(y = get(ycol), logdose = log10(dose_uM), plate_fac = factor(plate_id))]
  p <- 2L + (np - 1L); out$df <- nrow(d) - p
  if (out$df < 1L) return(out)
  fit <- tryCatch(lm(y ~ logdose + plate_fac, data = d), error = function(e) NULL)
  if (is.null(fit)) return(out)
  co <- tryCatch(summary(fit)$coef, error = function(e) NULL)
  if (is.null(co) || !"logdose" %in% rownames(co)) return(out)
  out$b <- co["logdose", "Estimate"]; out$se <- co["logdose", "Std. Error"]
  out$t <- co["logdose", "t value"];  out$p  <- co["logdose", "Pr(>|t|)"]
  if (nd >= 3L && out$df >= 1L) {
    out$lack_of_fit_p <- tryCatch({
      fit_cat <- lm(y ~ factor(dose_uM) + plate_fac, data = d)
      as.numeric(anova(fit, fit_cat)[2, "Pr(>F)"])
    }, error = function(e) NA_real_)
  }
  out$one_slope_adequacy <- is.na(out$lack_of_fit_p) || out$lack_of_fit_p >= ALPHA
  ps <- d[, {
    if (.N >= 2L && uniqueN(dose_uM) >= 2L) { cc <- tryCatch(coef(lm(y ~ logdose))[2], error = function(e) NA_real_); .(plate_slope = as.numeric(cc)) }
    else .(plate_slope = NA_real_)
  }, by = plate_id]
  ps <- ps[is.finite(plate_slope)]
  if (is.finite(out$b) && nrow(ps)) {
    out$plate_slope_sign_agreement <- mean(sign(ps$plate_slope) == sign(out$b))
    out$plate_consistency <- nrow(ps) >= 2L && out$plate_slope_sign_agreement >= 2/3
  }
  lopo <- d[, {
    dd <- d[plate_id != .BY$plate_id]
    if (uniqueN(dd$plate_id) < 2L || uniqueN(dd$dose_uM) < 2L) .(b = NA_real_, t = NA_real_) else {
      ff <- tryCatch(lm(y ~ logdose + factor(plate_id), data = dd), error = function(e) NULL)
      cc <- if (is.null(ff)) NULL else tryCatch(summary(ff)$coef, error = function(e) NULL)
      if (is.null(cc) || !"logdose" %in% rownames(cc)) .(b = NA_real_, t = NA_real_) else
        .(b = cc["logdose", "Estimate"], t = cc["logdose", "t value"])
    }
  }, by = plate_id]
  lopo <- lopo[is.finite(b) & is.finite(t)]
  out$lopo_stable <- nrow(lopo) >= 1L && all(sign(lopo$b) == sign(out$b)) && all(abs(lopo$t) >= 2)
  out
}

fieller_ratio <- function(num, den, var_num, var_den, cov_num_den, df) {
  out <- list(ratio = NA_real_, low = NA_real_, high = NA_real_, type = "not_available")
  if (!all(is.finite(c(num, den, var_num, var_den, cov_num_den, df))) || df < 1L || den == 0) return(out)
  out$ratio <- num / den; tc <- qt(0.975, df)
  a <- den^2 - tc^2 * var_den; b <- -2 * den * num + 2 * tc^2 * cov_num_den; cc <- num^2 - tc^2 * var_num
  disc <- b^2 - 4 * a * cc
  if (a <= 0 || disc < 0) { out$type <- "unbounded_or_disjoint"; return(out) }
  roots <- c((-b - sqrt(disc)) / (2 * a), (-b + sqrt(disc)) / (2 * a))
  out$low <- min(roots); out$high <- max(roots); out$type <- "bounded"; out
}

fit_pair <- function(w, pair) {
  Acol <- pair$A_endpoint; Mcol <- pair$M_endpoint
  scd  <- if (!is.null(pair$single_cell_driven)) pair$single_cell_driven else NA
  d <- copy(w[is.finite(get(Acol)) & is.finite(get(Mcol)) & is.finite(dose_uM) & dose_uM > 0])
  base <- data.table(endpoint_family = pair$endpoint_family, A_endpoint = Acol, M_endpoint = Mcol,
                     actual_doses_used = collapse_num(d$dose_uM),
                     n_wells = nrow(d), n_plates = uniqueN(d$plate_id), n_dose_levels = uniqueN(d$dose_uM),
                     bA = NA_real_, se_bA = NA_real_, tA = NA_real_, bM = NA_real_, se_bM = NA_real_, tM = NA_real_,
                     cov_bA_bM = NA_real_, ratio_bM_over_bA = NA_real_, ratio_bA_over_bM = NA_real_,
                     fieller_low = NA_real_, fieller_high = NA_real_, fieller_type = "not_available",
                     denominator_gate_pass = FALSE, one_slope_adequacy = FALSE, plate_consistency = FALSE,
                     leave_one_plate_fragility = TRUE, retention_qc = FALSE, saturation_qc = FALSE,
                     baseline_reference_n_wells = NA_integer_, baseline_reference_is_singleton = NA,
                     ratio_reportable = FALSE, ratio_withheld_reason = "",
                     single_cell_driven = scd, interpretation_code = "not_evaluable")
  if (base$n_dose_levels < 2L || base$n_plates < 2L) { base$ratio_withheld_reason <- "insufficient dose or plate replication"; return(base) }
  fitA <- fit_endpoint(d, Acol); fitM <- fit_endpoint(d, Mcol)
  base[, `:=`(bA = fitA$b, se_bA = fitA$se, tA = fitA$t, bM = fitM$b, se_bM = fitM$se, tM = fitM$t,
              denominator_gate_pass = strong_flag(fitA$t),
              one_slope_adequacy = isTRUE(fitA$one_slope_adequacy) && isTRUE(fitM$one_slope_adequacy),
              plate_consistency = isTRUE(fitA$plate_consistency) && isTRUE(fitM$plate_consistency),
              leave_one_plate_fragility = !(isTRUE(fitA$lopo_stable) && isTRUE(fitM$lopo_stable)),
              retention_qc = isTRUE(fitA$retention_qc) && isTRUE(fitM$retention_qc),
              saturation_qc = isTRUE(fitA$saturation_qc) && isTRUE(fitM$saturation_qc),
              baseline_reference_n_wells = suppressWarnings(min(fitA$baseline_reference_n_wells_min,
                                                                fitM$baseline_reference_n_wells_min, na.rm = TRUE)),
              baseline_reference_is_singleton = isTRUE(fitA$baseline_reference_is_singleton) ||
                isTRUE(fitM$baseline_reference_is_singleton))]
  if (!all(is.finite(c(base$bA, base$bM, base$se_bA, base$se_bM)))) { base$ratio_withheld_reason <- "slope not estimable"; return(base) }
  d[, `:=`(A_y = get(Acol), M_y = get(Mcol), logdose = log10(dose_uM), plate_fac = factor(plate_id))]
  p <- 2L + (uniqueN(d$plate_id) - 1L); df <- nrow(d) - p
  if (df >= 1L) {
    fA <- lm(A_y ~ logdose + plate_fac, data = d); fM <- lm(M_y ~ logdose + plate_fac, data = d)
    sigma_am <- sum(residuals(fA) * residuals(fM)) / df
    X <- model.matrix(fA); xinv <- solve(crossprod(X))
    base$cov_bA_bM <- sigma_am * xinv["logdose", "logdose"]
    ff <- fieller_ratio(num = base$bM, den = base$bA, var_num = base$se_bM^2, var_den = base$se_bA^2,
                        cov_num_den = base$cov_bA_bM, df = df)
    base[, `:=`(ratio_bM_over_bA = ff$ratio,
                ratio_bA_over_bM = ifelse(is.finite(ff$ratio) && ff$ratio != 0, 1 / ff$ratio, NA_real_),
                fieller_low = ff$low, fieller_high = ff$high, fieller_type = ff$type)]
  }
  reasons <- c(
    if (base$n_dose_levels < 3L) "fewer than three dose levels" else "",
    if (!base$denominator_gate_pass) "A endpoint denominator did not pass strength gate" else "",
    if (base$fieller_type != "bounded") "Fieller interval not bounded" else "",
    if (!base$one_slope_adequacy) "one-slope adequacy failed" else "",
    if (!base$plate_consistency) "plate consistency failed" else "",
    if (base$leave_one_plate_fragility) "leave-one-plate fragility" else "",
    if (!base$retention_qc) "retention QC failed" else "",
    if (!base$saturation_qc) "saturation/floor QC failed" else "")
  base$ratio_reportable <- base$n_dose_levels >= 3L && base$denominator_gate_pass &&
    base$fieller_type == "bounded" && base$one_slope_adequacy && base$plate_consistency &&
    !base$leave_one_plate_fragility && base$retention_qc && base$saturation_qc
  base$ratio_withheld_reason <- if (base$ratio_reportable) "" else paste_reasons(reasons)
  both <- response_flag(base$tA) && response_flag(base$tM)
  if (!both) {
    base$interpretation_code <- if (response_flag(base$tA)) "A_dominant" else if (response_flag(base$tM)) "M_dominant" else "no_joint_dose_response"
  } else if (base$ratio_reportable) {
    base$interpretation_code <- if (sign(base$bA) == sign(base$bM)) "proportional_same_direction" else "proportional_opposite_direction"
  } else {
    base$interpretation_code <- if (sign(base$bA) == sign(base$bM)) "coordinated_same_direction_ratio_withheld" else "coordinated_opposite_direction_ratio_withheld"
  }
  base
}

fit_association_slope <- function(w, ycol = "AM_spearman") {
  fit <- fit_endpoint(w, ycol)
  list(b = fit$b, t = fit$t, p = fit$p, one_slope_adequacy = fit$one_slope_adequacy, plate_consistency = fit$plate_consistency)
}

# ---- L0-L4 evidence ladder (verbatim logic from v1 02_finalize) -------------
HAC_TEXT <- c("0" = "no_usable_response", "1" = "single_endpoint_response", "2" = "simple_association",
              "3" = "coordinated_dose_associated_co_response", "4" = "proportional_local_coupling")
ladder_for_window <- function(included, both, ratio_ok, hetero_nom, within_assoc, Aresp, Mresp, retention_ok, multi_regime) {
  if (!included) return(list(level = 0L, hac = "not_interpretable_due_to_QC"))
  if (isTRUE(retention_ok)) {
    if (ratio_ok && !isTRUE(multi_regime)) return(list(level = 4L, hac = unname(HAC_TEXT["4"])))
    if (both) return(list(level = 3L, hac = unname(HAC_TEXT["3"])))
  }
  if (within_assoc || hetero_nom) return(list(level = 2L, hac = unname(HAC_TEXT["2"])))
  if (Aresp || Mresp) return(list(level = 1L, hac = unname(HAC_TEXT["1"])))
  list(level = 0L, hac = unname(HAC_TEXT["0"]))
}

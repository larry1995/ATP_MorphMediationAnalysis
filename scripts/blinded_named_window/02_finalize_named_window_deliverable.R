#!/usr/bin/env Rscript
# 02_finalize_named_window_deliverable.R
#
# FINALIZE the blinded named-window single-cell deliverable by conforming the
# concurrent build (01_analyze_single_cell_named_windows.R) to a fixed set of
# manager "decisions" (Decisions 1, 2, 3, 6, 7, 8, 9, 10, 11).
#
# FIREWALL / SAFETY (mirrors 01):
#   * NEVER writes/modifies results/blinded/ (the frozen discovery bundle). It
#     verifies the freeze (52/52 OK) at start and STOPs otherwise. It only READS
#     frozen files (08_slope_ratio_estimates.csv, all_compound_conclusions.csv).
#   * Writes ONLY under PUB (results/blinded_named_window_single_cell/) and, where
#     needed, PRIV (.atpmm_private/...).
#   * deny_scan_named() runs on EVERY public artifact before writing, INCLUDING
#     the markdown summary (scanned as a data.table of lines). A real compound
#     name must never reach a public file; a hit STOPs the run.
#   * Public outputs use blinded IDs only (Compound_NN / Window_NNN / Plate_NN /
#     W#### / BG_NN). Real names live only in PRIV_SELECTOR (read by 01, not here).
#   * Idempotent + re-runnable. set.seed(SEED); setwd(ROOT).
#
# This script REUSES the concurrent build's well-summary + SUR slope-ratio +
# Fieller method EXACTLY (the helper functions below are copied verbatim from 01
# so the recomputed values are identical), then conforms the outputs in place.

suppressPackageStartupMessages(library(data.table))

args0 <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)[1]
script_dir <- if (!is.na(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)) else getwd()
source(file.path(script_dir, "_config.R"))

set.seed(SEED)
setwd(ROOT)

STOP <- function(...) stop(sprintf(...), call. = FALSE)

# ---------------------------------------------------------------------------
# 0. FROZEN-FREEZE GUARD: verify the discovery bundle is untouched (52/52 OK).
# ---------------------------------------------------------------------------
FREEZE <- file.path(ROOT, "results/blinded/BLINDED_FREEZE.sha256")
if (!file.exists(FREEZE)) STOP("Frozen freeze manifest missing: %s", FREEZE)
freeze_out <- suppressWarnings(system2("sha256sum",
  c("-c", shQuote(FREEZE)),
  stdout = TRUE, stderr = TRUE))
n_ok   <- sum(grepl(": OK$", freeze_out))
n_fail <- sum(grepl(": FAILED", freeze_out))
if (n_ok != 52L || n_fail != 0L) {
  STOP("Frozen freeze check did not return 52/52 OK (ok=%d, failed=%d). Refusing to run.", n_ok, n_fail)
}
cat(sprintf("[freeze] %d/52 frozen files OK; %d failed.\n", n_ok, n_fail))

# ---------------------------------------------------------------------------
# Write helpers (mirror 01: assert path, deny-scan public artifacts).
# ---------------------------------------------------------------------------
norm_path <- function(path) normalizePath(path, winslash = "/", mustWork = FALSE)
inside_root <- function(path, root) {
  p <- norm_path(path); r <- norm_path(root)
  identical(p, r) || startsWith(p, paste0(r, "/"))
}
FROZEN_DIR <- norm_path(file.path(ROOT, "results", "blinded"))
assert_write_path <- function(path) {
  np <- norm_path(path)
  if (identical(np, FROZEN_DIR) || startsWith(np, paste0(FROZEN_DIR, "/"))) {
    STOP("FIREWALL: refusing to write into the frozen bundle: %s", path)
  }
  if (!inside_root(path, PUB) && !inside_root(path, PRIV)) {
    STOP("Refusing to write outside configured output/private roots: %s", path)
  }
  invisible(TRUE)
}
safe_fwrite <- function(x, path, public = inside_root(path, PUB)) {
  assert_write_path(path)
  if (isTRUE(public)) deny_scan_named(x, basename(path))
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  fwrite(x, path)
}
safe_write_lines <- function(lines, path, public = inside_root(path, PUB)) {
  assert_write_path(path)
  # Scan markdown / text as a data.table of lines so the deny scan covers prose.
  if (isTRUE(public)) deny_scan_named(data.table(line = lines), basename(path))
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  writeLines(lines, path)
}
copy_public_alias <- function(src, dest) {
  assert_write_path(dest)
  if (!file.exists(src)) STOP("Cannot alias missing file: %s", src)
  invisible(file.copy(src, dest, overwrite = TRUE))
}
sha256_of <- function(path) {
  out <- system2("sha256sum", shQuote(path), stdout = TRUE)
  strsplit(trimws(out), "\\s+")[[1]][1]
}

# ---------------------------------------------------------------------------
# Numeric / formatting helpers (verbatim from 01) -- reused for consistency.
# ---------------------------------------------------------------------------
collapse_num <- function(x) {
  x <- sort(unique(x[is.finite(x)]))
  if (!length(x)) return("")
  paste(format(x, trim = TRUE, scientific = FALSE), collapse = ";")
}
collapse_vals <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return("")
  paste(sort(unique(as.character(x))), collapse = ";")
}
paste_reasons <- function(...) {
  vals <- unlist(list(...), use.names = FALSE)
  vals <- vals[nzchar(vals) & !is.na(vals)]
  # split on ";" so tokens dedupe across AND within arguments; normalize the spaced vs underscore
  # retention/multi-regime variants so they collapse to one canonical token.
  toks <- trimws(unlist(strsplit(vals, ";"), use.names = FALSE))
  toks <- toks[nzchar(toks)]
  toks <- sub("^(?i)retention qc failed$", "retention_qc_failed", toks, perl = TRUE)
  toks <- sub("^(?i)multi[- ]?regime.*", "multi_regime_or_regime_crossing", toks, perl = TRUE)
  if (!length(toks)) "" else paste(unique(toks), collapse = "; ")
}
qv <- function(x, p) {
  x <- x[is.finite(x)]; if (!length(x)) return(NA_real_)
  as.numeric(quantile(x, p, names = FALSE, type = 7, na.rm = TRUE))
}
mad1 <- function(x) { x <- x[is.finite(x)]; if (!length(x)) return(NA_real_); stats::mad(x, constant = 1, na.rm = TRUE) }
iqr1 <- function(x) { x <- x[is.finite(x)]; if (!length(x)) return(NA_real_); IQR(x, na.rm = TRUE) }
logit_clip <- function(x) qlogis(pmin(pmax(x, LOGIT_EPS), 1 - LOGIT_EPS))
safe_cor <- function(x, y, method) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 10L) return(NA_real_)
  if (sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = method))
}
feature_word <- function(b, t) {
  if (!is.finite(t)) return("not estimable")
  if (abs(t) < 2) return("no nominal dose slope")
  paste0(ifelse(b >= 0, "positive", "negative"), " mathematical slope",
         ifelse(abs(t) >= DENOM_GATE_T, " (strong)", " (nominal)"))
}
response_flag <- function(t) is.finite(t) && abs(t) >= 2
strong_flag  <- function(t) is.finite(t) && abs(t) >= DENOM_GATE_T
select_doses <- function(avail, selector, dmin, dmax) {
  avail <- sort(unique(avail[is.finite(avail)]))
  if (selector == "full") return(avail)
  if (selector == "last_three") return(tail(avail, 3))
  avail[avail >= dmin & avail <= dmax]
}

# ---------------------------------------------------------------------------
# Endpoint fit + Fieller (VERBATIM from 01) -- so heterogeneity_to_level rows
# use the identical SUR shared-design covariance + Fieller-interval + gate logic.
# ---------------------------------------------------------------------------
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
    if (.N >= 2L && uniqueN(dose_uM) >= 2L) {
      cc <- tryCatch(coef(lm(y ~ logdose))[2], error = function(e) NA_real_)
      .(plate_slope = as.numeric(cc))
    } else .(plate_slope = NA_real_)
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
  a <- den^2 - tc^2 * var_den
  b <- -2 * den * num + 2 * tc^2 * cov_num_den
  cc <- num^2 - tc^2 * var_num
  disc <- b^2 - 4 * a * cc
  if (a <= 0 || disc < 0) { out$type <- "unbounded_or_disjoint"; return(out) }
  roots <- c((-b - sqrt(disc)) / (2 * a), (-b + sqrt(disc)) / (2 * a))
  out$low <- min(roots); out$high <- max(roots); out$type <- "bounded"
  out
}

fit_pair <- function(w, pair) {
  Acol <- pair$A_endpoint; Mcol <- pair$M_endpoint
  d <- copy(w[is.finite(get(Acol)) & is.finite(get(Mcol)) & is.finite(dose_uM) & dose_uM > 0])
  base <- data.table(endpoint_family = pair$endpoint_family,
                     A_endpoint = Acol, M_endpoint = Mcol,
                     actual_doses_used = collapse_num(d$dose_uM),
                     n_wells = nrow(d), n_plates = uniqueN(d$plate_id),
                     n_dose_levels = uniqueN(d$dose_uM),
                     bA = NA_real_, se_bA = NA_real_, tA = NA_real_,
                     bM = NA_real_, se_bM = NA_real_, tM = NA_real_,
                     cov_bA_bM = NA_real_, ratio_bM_over_bA = NA_real_,
                     ratio_bA_over_bM = NA_real_, fieller_low = NA_real_,
                     fieller_high = NA_real_, fieller_type = "not_available",
                     denominator_gate_pass = FALSE, one_slope_adequacy = FALSE,
                     plate_consistency = FALSE, leave_one_plate_fragility = TRUE,
                     retention_qc = FALSE, saturation_qc = FALSE,
                     baseline_reference_n_wells = NA_integer_,
                     baseline_reference_is_singleton = NA,
                     ratio_reportable = FALSE, ratio_withheld_reason = "",
                     single_cell_driven = pair$single_cell_driven,
                     interpretation_code = "not_evaluable")
  if (base$n_dose_levels < 2L || base$n_plates < 2L) {
    base$ratio_withheld_reason <- "insufficient dose or plate replication"; return(base)
  }
  fitA <- fit_endpoint(d, Acol); fitM <- fit_endpoint(d, Mcol)
  base[, `:=`(bA = fitA$b, se_bA = fitA$se, tA = fitA$t,
              bM = fitM$b, se_bM = fitM$se, tM = fitM$t,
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
  if (!all(is.finite(c(base$bA, base$bM, base$se_bA, base$se_bM)))) {
    base$ratio_withheld_reason <- "slope not estimable"; return(base)
  }
  d[, `:=`(A_y = get(Acol), M_y = get(Mcol), logdose = log10(dose_uM), plate_fac = factor(plate_id))]
  p <- 2L + (uniqueN(d$plate_id) - 1L); df <- nrow(d) - p
  if (df >= 1L) {
    fA <- lm(A_y ~ logdose + plate_fac, data = d)
    fM <- lm(M_y ~ logdose + plate_fac, data = d)
    sigma_am <- sum(residuals(fA) * residuals(fM)) / df
    X <- model.matrix(fA); xinv <- solve(crossprod(X))
    base$cov_bA_bM <- sigma_am * xinv["logdose", "logdose"]
    ff <- fieller_ratio(num = base$bM, den = base$bA,
                        var_num = base$se_bM^2, var_den = base$se_bA^2,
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
fit_association_slope <- function(w) {
  fit <- fit_endpoint(w, "AM_spearman")
  list(b = fit$b, t = fit$t, p = fit$p,
       one_slope_adequacy = fit$one_slope_adequacy, plate_consistency = fit$plate_consistency)
}

# ===========================================================================
# 1. INPUTS: frozen blinded cell table + flags + manifest + private selector.
#    These are exactly the inputs 01 used; we recompute well_stats so this
#    finalizer is self-contained and the SUR/Fieller numbers match 01.
# ===========================================================================
needed <- c(CELLS_RDS, FLAGS_CSV, MANIFEST, PRIV_SELECTOR)
missing <- needed[!file.exists(needed)]
if (length(missing)) STOP("Missing required input(s): %s", paste(missing, collapse = ", "))

ct <- readRDS(CELLS_RDS); setDT(ct)
flags <- fread(FLAGS_CSV); man <- fread(MANIFEST)
selector <- fread(PRIV_SELECTOR, colClasses = "character")

if (nrow(ct) != EXPECT_CELLS) STOP("Cell table row count mismatch: %d vs %d", nrow(ct), EXPECT_CELLS)

sel_need <- setdiff(WINDOWS$analysis_id, selector$analysis_id)
if (length(sel_need)) STOP("Private selector missing analysis_id(s): %s", paste(sel_need, collapse = ","))
W <- merge(WINDOWS,
           selector[, .(analysis_id, selector_blind_compound_id = blind_compound_id)],
           by = "analysis_id", all.x = TRUE, sort = FALSE)
if (!all(W$blind_compound_id == W$selector_blind_compound_id)) {
  STOP("Config/private selector blind_compound_id mismatch.")
}
W[, selector_blind_compound_id := NULL]
setorder(W, analysis_id)

# ---- Inventory + well assignments (mirror 01) -----------------------------
inv_rows <- vector("list", nrow(W)); assignment_rows <- vector("list", nrow(W))
for (i in seq_len(nrow(W))) {
  w <- W[i]
  cm <- man[blind_compound_id == w$blind_compound_id & eligible_for_dose_axis == TRUE & is.finite(dose_uM)]
  avail <- sort(unique(cm$dose_uM))
  used <- select_doses(avail, w$selector, w$dose_min, w$dose_max)
  sub <- cm[dose_uM %in% used]
  included <- nrow(sub) > 0L
  not_reason <- if (!included) "no_actual_doses_in_requested_range" else ""
  label_public <- sprintf("%s | %s | %s | %s uM",
                          w$window_label_blinded, w$blind_compound_id, w$regime_tag,
                          if (length(used)) sprintf("%s-%s", format(min(used), trim = TRUE),
                                                    format(max(used), trim = TRUE)) else "none")
  inv_rows[[i]] <- data.table(
    analysis_id = w$analysis_id, blind_compound_id = w$blind_compound_id,
    window_label_blinded = w$window_label_blinded,
    requested_window_label_public = label_public,
    regime_tag = w$regime_tag, role = w$role, selector = w$selector,
    requested_dose_min_uM = w$dose_min, requested_dose_max_uM = w$dose_max,
    actual_doses_available = collapse_num(avail), actual_doses_used = collapse_num(used),
    n_dose_levels_used = length(used), n_wells_used = uniqueN(sub$well_id),
    n_plates_used = uniqueN(sub$plate_id),
    background_id = collapse_vals(sub$background_id),
    matched_baseline_condition_id = collapse_vals(sub$matched_baseline_condition_id),
    local_reference_condition_id = collapse_vals(sub$local_reference_condition_id),
    included_in_named_window_screen = included, not_included_reason = not_reason)
  if (included) {
    assignment_rows[[i]] <- unique(sub[, .(
      analysis_id = w$analysis_id, blind_compound_id, window_label_blinded = w$window_label_blinded,
      regime_tag = w$regime_tag, selector = w$selector, role = w$role,
      well_id, plate_id, blind_condition_id, dose_uM, background_id, solvent_regime,
      matched_baseline_condition_id, local_reference_condition_id)])
  }
}
inventory_public <- rbindlist(inv_rows, fill = TRUE)
assignments <- rbindlist(assignment_rows, fill = TRUE)
if (!nrow(assignments)) STOP("No requested windows selected any blinded wells")

# ---- Per-well single-cell distribution summaries (mirror 01) --------------
cell_window <- merge(
  ct,
  assignments[, .(analysis_id, blind_compound_id, window_label_blinded, regime_tag, selector, role,
                  well_id, dose_uM, plate_id, blind_condition_id, background_id, solvent_regime,
                  matched_baseline_condition_id, local_reference_condition_id)],
  by = c("well_id", "blind_compound_id", "blind_condition_id", "dose_uM", "plate_id",
         "background_id", "solvent_regime", "matched_baseline_condition_id", "local_reference_condition_id"),
  allow.cartesian = TRUE)

well_stats <- cell_window[, {
  A <- A_level; M <- M_level; Mlog <- logit_clip(M)
  .(
    n_cells = .N,
    A_level_mean = mean(A, na.rm = TRUE), A_level_median = median(A, na.rm = TRUE),
    A_level_sd = sd(A, na.rm = TRUE), A_level_MAD = mad1(A), A_level_IQR = iqr1(A),
    A_level_q05 = qv(A, 0.05), A_level_q10 = qv(A, 0.10), A_level_q25 = qv(A, 0.25),
    A_level_q75 = qv(A, 0.75), A_level_q90 = qv(A, 0.90), A_level_q95 = qv(A, 0.95),
    A_level_q90_minus_q10 = qv(A, 0.90) - qv(A, 0.10),
    A_within_cell_variance_median = median(A_within_cell_variance, na.rm = TRUE),
    A_within_cell_MAD_median = median(A_within_cell_MAD, na.rm = TRUE),
    A_ceiling_fraction = mean(A >= ATEAM_CEIL, na.rm = TRUE),
    A_floor_fraction = mean(A <= ATEAM_FLOOR, na.rm = TRUE),
    M_level_mean = mean(M, na.rm = TRUE), M_level_median = median(M, na.rm = TRUE),
    M_level_sd = sd(M, na.rm = TRUE), M_level_MAD = mad1(M), M_level_IQR = iqr1(M),
    M_level_q05 = qv(M, 0.05), M_level_q10 = qv(M, 0.10), M_level_q25 = qv(M, 0.25),
    M_level_q75 = qv(M, 0.75), M_level_q90 = qv(M, 0.90), M_level_q95 = qv(M, 0.95),
    M_level_q90_minus_q10 = qv(M, 0.90) - qv(M, 0.10),
    M_level_logit_q90_minus_q10 = qv(Mlog, 0.90) - qv(Mlog, 0.10),
    M_within_cell_variance_median = median(M_within_cell_variance, na.rm = TRUE),
    M_within_cell_MAD_median = median(M_within_cell_MAD, na.rm = TRUE),
    cell_area_median = median(cell_area, na.rm = TRUE),
    n_complete_AM = sum(is.finite(A) & is.finite(M)),
    AM_pearson = safe_cor(A, M, "pearson"), AM_spearman = safe_cor(A, M, "spearman")
  )
}, by = .(analysis_id, blind_compound_id, window_label_blinded, regime_tag, selector, role,
          well_id, dose_uM, plate_id, blind_condition_id, background_id, solvent_regime,
          matched_baseline_condition_id, local_reference_condition_id)]

flag_cols <- intersect(names(flags), c(
  "well_id", "retention", "baseline_reference_n_wells", "baseline_reference_is_singleton",
  "baseline_reference_method", "baseline_reference_plate",
  "retention_reference_n_wells", "retention_reference_is_singleton",
  "flag_low_retention", "flag_low_count", "flag_ateam_ceiling_accum",
  "flag_ateam_floor_accum", "flag_plate_outlier", "flag_incomplete_series"))
flag_small <- unique(flags[, ..flag_cols], by = "well_id")
well_stats <- merge(well_stats, flag_small, by = "well_id", all.x = TRUE)

# ===========================================================================
# 1b. WINDOW-LEVEL GATE MAP (single source of the multi_regime / retention
#     downgrade).  multi_regime and retention are WINDOW-level properties, so we
#     compute them ONCE per window here and reuse the SAME values for: (a) the 09
#     slope-ratio reconciliation, (b) the all_compound_conclusions ladder, and
#     (c) the 10 / single_cell_added_value reconciliation. This guarantees no
#     public file can contradict another on whether a window is reportable.
# ===========================================================================
window_gate_map <- rbindlist(lapply(inventory_public$analysis_id, function(aid) {
  ws <- well_stats[analysis_id == aid]
  inv <- inventory_public[analysis_id == aid]
  multi_regime <- isTRUE(inv$selector %in% c("full")) ||
    grepl(";", collapse_vals(ws$solvent_regime)) ||
    uniqueN(ws$matched_baseline_condition_id) > 1L
  # window-level retention QC: minimum well retention across the window meets the
  # locked threshold (mirrors fit_endpoint's per-endpoint retention_qc, applied
  # at the window level so a single failing well caps the whole window).
  min_ret <- suppressWarnings(min(ws$retention, na.rm = TRUE))
  retention_ok <- is.finite(min_ret) && min_ret >= RETENTION_MIN
  data.table(analysis_id = aid, win_multi_regime = isTRUE(multi_regime),
             win_retention_ok = isTRUE(retention_ok))
}), fill = TRUE)
setkey(window_gate_map, analysis_id)

# ===========================================================================
# 2. LOCAL SLOPE RATIOS BY ENDPOINT FAMILY (DECISION 9: add 5th family).
#    Reuse 01's 12 endpoint pairs (4 families) and APPEND the new
#    heterogeneity_to_level family: A = per-well A_level cell-to-cell MAD
#    (A_level_MAD), M = per-well M_level median (M_level_median).  Wells are the
#    units (fit_pair fits at well level via fit_endpoint); single_cell_driven=TRUE.
# ===========================================================================
# DECISION 3 (DEFECT 3 fix): the two single-cell-vs-level families must be
# GENUINELY OPPOSITE directions and must NOT share an (A_endpoint, M_endpoint)
# pair:
#   level_to_heterogeneity = A_level MEDIAN (level)  vs M_level cell-to-cell MAD (spread)
#   heterogeneity_to_level = A_level cell-to-cell MAD (spread) vs M_level MEDIAN (level)
# Upstream 01 incorrectly placed the (A_level_MAD, M_level_median) "spread->level"
# pair UNDER level_to_heterogeneity; that pairing is actually heterogeneity_to_level.
# We therefore keep only the genuine (A_level_median, M_level_MAD) pair under
# level_to_heterogeneity and assign (A_level_MAD, M_level_median) to
# heterogeneity_to_level, leaving no duplicated (family, A_endpoint, M_endpoint) row.
endpoint_pairs <- data.table(
  endpoint_family = c(
    "level_to_level", "level_to_level",
    "heterogeneity_to_heterogeneity", "heterogeneity_to_heterogeneity",
    "heterogeneity_to_heterogeneity", "heterogeneity_to_heterogeneity",
    "heterogeneity_to_heterogeneity", "heterogeneity_to_heterogeneity",
    "level_to_heterogeneity",                                # A level -> M spread (single genuine row)
    "heterogeneity_to_level",                                # DECISION 9 (NEW): A spread -> M level
    "tail_quantile_coupling", "tail_quantile_coupling"),
  A_endpoint = c(
    "A_level_median", "A_level_mean",
    "A_level_MAD", "A_level_IQR", "A_level_q90_minus_q10",
    "A_within_cell_variance_median", "A_within_cell_MAD_median", "A_level_q90_minus_q10",
    "A_level_median",                                        # level_to_heterogeneity: A = level
    "A_level_MAD",                                           # heterogeneity_to_level: A = cell-to-cell spread of A_level
    "A_level_q90", "A_level_q10"),
  M_endpoint = c(
    "M_level_median", "M_level_mean",
    "M_level_MAD", "M_level_IQR", "M_level_q90_minus_q10",
    "M_within_cell_variance_median", "M_within_cell_MAD_median", "M_level_logit_q90_minus_q10",
    "M_level_MAD",                                           # level_to_heterogeneity: M = spread
    "M_level_median",                                        # heterogeneity_to_level: M = M_level level
    "M_level_q90", "M_level_q10"))
# single_cell_driven: TRUE for everything except the level-to-level baseline.
# heterogeneity_to_level is explicitly single-cell-driven (Decision 9).
endpoint_pairs[, single_cell_driven := endpoint_family != "level_to_level"]
# Defensive guard: no duplicated (family, A_endpoint, M_endpoint) triple.
if (anyDuplicated(endpoint_pairs[, .(endpoint_family, A_endpoint, M_endpoint)]))
  STOP("endpoint_pairs has a duplicated (family, A_endpoint, M_endpoint) triple")

ratio_rows <- list()
for (aid in inventory_public$analysis_id) {
  win <- inventory_public[analysis_id == aid]
  wdt <- well_stats[analysis_id == aid]
  for (j in seq_len(nrow(endpoint_pairs))) {
    rr <- fit_pair(wdt, endpoint_pairs[j])
    rr[, `:=`(analysis_id = aid, blind_compound_id = win$blind_compound_id,
              window_label_blinded = win$window_label_blinded)]
    setcolorder(rr, c("analysis_id", "blind_compound_id", "window_label_blinded",
                      setdiff(names(rr), c("analysis_id", "blind_compound_id", "window_label_blinded"))))
    ratio_rows[[length(ratio_rows) + 1L]] <- rr
  }
}
ratios <- rbindlist(ratio_rows, fill = TRUE)
# DECISION 9: force the new family's single_cell_driven flag TRUE explicitly.
ratios[endpoint_family == "heterogeneity_to_level", single_cell_driven := TRUE]

# RECONCILIATION (single source of truth): multi_regime / retention are
# window-level, so ANY window flagged multi_regime OR retention-failed has ALL of
# its 09 rows forced non-reportable, its interpretation_code moved off any
# 'proportional_*' value, and the reason appended to ratio_withheld_reason. This
# keeps 09 (and its alias) from ever claiming a window is reportable/proportional
# when all_compound_conclusions withholds it.
ratios <- merge(ratios, window_gate_map, by = "analysis_id", all.x = TRUE, sort = FALSE)
ratios[, win_multi := win_multi_regime %in% TRUE]
ratios[, win_retfail := !(win_retention_ok %in% TRUE)]
ratios[, win_downgrade := win_multi | win_retfail]
if (any(ratios$win_downgrade)) {
  # per-row window-level reason token to append
  ratios[, win_reason := mapply(function(m, rf) {
    paste_reasons(if (isTRUE(m)) "multi_regime_or_regime_crossing" else "",
                  if (isTRUE(rf)) "retention_qc_failed" else "")
  }, win_multi, win_retfail)]
  # force non-reportable on every downgraded row
  ratios[win_downgrade == TRUE, ratio_reportable := FALSE]
  # move interpretation_code off any 'proportional_*' value
  ratios[win_downgrade == TRUE & grepl("^proportional_", interpretation_code),
         interpretation_code := fifelse(win_multi == TRUE, "withheld_multi_regime", "withheld_retention")]
  # append the window-level reason to ratio_withheld_reason for downgraded rows
  ratios[win_downgrade == TRUE,
         ratio_withheld_reason := mapply(paste_reasons, ratio_withheld_reason, win_reason)]
  ratios[, win_reason := NULL]
}
ratios[, c("win_multi_regime", "win_retention_ok", "win_multi", "win_retfail", "win_downgrade") := NULL]

safe_fwrite(ratios, file.path(PUB, "09_local_slope_ratios_by_endpoint_family.csv"))
copy_public_alias(file.path(PUB, "09_local_slope_ratios_by_endpoint_family.csv"),
                  file.path(PUB, "local_slope_ratios_by_endpoint_family.csv"))   # keep non-prefixed alias

fam_present <- sort(unique(ratios$endpoint_family))
fam_expect  <- c("level_to_level", "heterogeneity_to_heterogeneity",
                 "level_to_heterogeneity", "heterogeneity_to_level", "tail_quantile_coupling")
if (!all(fam_expect %in% fam_present)) {
  STOP("09 endpoint families incomplete: present={%s}", paste(fam_present, collapse = ","))
}

# ===========================================================================
# 3. Recompute the supporting per-window summaries (heterogeneity, within-well)
#    needed to populate the Decision-10 schema.  (Mirror 01.)
# ===========================================================================
hetero_metrics <- c("A_level_MAD", "A_level_IQR", "A_level_q90_minus_q10",
                    "M_level_MAD", "M_level_IQR", "M_level_q90_minus_q10",
                    "M_level_logit_q90_minus_q10")
hetero_rows <- list()
for (aid in inventory_public$analysis_id) {
  win <- inventory_public[analysis_id == aid]; wdt <- well_stats[analysis_id == aid]
  for (met in hetero_metrics) {
    fit <- fit_endpoint(wdt, met)
    bydose <- wdt[, .(dose_median = median(get(met), na.rm = TRUE)), by = dose_uM][order(dose_uM)]
    interior_peak <- FALSE
    if (nrow(bydose) >= 3L) {
      mx <- which.max(bydose$dose_median)
      interior_peak <- mx > 1L && mx < nrow(bydose) &&
        bydose$dose_median[mx] > max(bydose$dose_median[c(1L, nrow(bydose))], na.rm = TRUE)
    }
    pattern <- if (!nrow(wdt)) "not_evaluable" else if (!response_flag(fit$t)) "no_nominal_spread_slope" else
      if (fit$b > 0) "spread_increases_with_dose" else "spread_decreases_with_dose"
    hetero_rows[[length(hetero_rows) + 1L]] <- data.table(
      analysis_id = aid, metric = met, heterogeneity_pattern = pattern,
      transition_peak_supported = interior_peak, slope = fit$b, slope_t = fit$t)
  }
}
hetero <- rbindlist(hetero_rows, fill = TRUE)
hetero_by_window <- hetero[, .(
  heterogeneity_nominal_count = sum(grepl("^spread_", heterogeneity_pattern)),
  A_heterogeneity_nominal_count = sum(grepl("^spread_", heterogeneity_pattern) & grepl("^A_", metric)),
  M_heterogeneity_nominal_count = sum(grepl("^spread_", heterogeneity_pattern) & grepl("^M_", metric)),
  heterogeneity_peak_count = sum(transition_peak_supported %in% TRUE),
  strongest_heterogeneity_metric = metric[which.max(abs(slope_t))]
), by = analysis_id]

within_rows <- lapply(inventory_public$analysis_id, function(aid) {
  wdt <- well_stats[analysis_id == aid]
  med_s <- median(wdt$AM_spearman, na.rm = TRUE)
  med_p <- median(wdt$AM_pearson, na.rm = TRUE)
  assoc_class <- if (!nrow(wdt)) "not_interpretable_due_to_QC" else
    if (!is.finite(med_s) || abs(med_s) < 0.10) "no_within_well_A_M_association" else
    if (abs(med_s) < 0.25) "weak_within_well_A_M_association" else "moderate_within_well_A_M_association"
  data.table(analysis_id = aid, within_well_coupling_summary = assoc_class,
             within_median_spearman = med_s, within_median_pearson = med_p)
})
within_small <- rbindlist(within_rows, fill = TRUE)

central <- ratios[endpoint_family == "level_to_level" &
                    A_endpoint == "A_level_median" & M_endpoint == "M_level_median"]

# ===========================================================================
# 4. DECISION 10/6: rewrite all_compound_conclusions.csv to the EXACT schema.
#    One row per requested named window (10), causation/mediation/direction all
#    FALSE, evidence_level in 0..4 mapped from the conclusion ladder, plus a
#    DECISION 1 Compound_021 carry-forward row appended at the end (extra columns).
# ===========================================================================

# DECISION 6 conclusion ladder -> level + text label.
HAC_TEXT <- c(
  "0" = "no_usable_response",
  "1" = "single_endpoint_response",
  "2" = "simple_association",
  "3" = "coordinated_dose_associated_co_response",
  "4" = "proportional_local_coupling")

ladder_for_window <- function(included, ce, both, same, ratio_ok, hetero_nom, within_assoc,
                              Aresp, Mresp, retention_ok, multi_regime) {
  # QC-indeterminate first (not interpretable). This downgrades windows that
  # cannot support even an L1 call due to missing requested-window data.
  if (!included) return(list(level = 0L, hac = "not_interpretable_due_to_QC"))
  # DEFECT 2 fix: retention_ok==FALSE caps the window at L2 (simple_association).
  # A window with failed retention QC can NOT be L3 (coordinated) or L4
  # (proportional coupling), regardless of co-response, so we evaluate the cap
  # before the L3/L4 branches.
  if (isTRUE(retention_ok)) {
    # DEFECT 1 fix: L4 requires the slope ratio to be reportable AND NOT a
    # multi-regime / regime-crossing window AND retention_ok (belt-and-suspenders).
    if (ratio_ok && !isTRUE(multi_regime)) return(list(level = 4L, hac = HAC_TEXT["4"]))  # L4
    if (both) return(list(level = 3L, hac = HAC_TEXT["3"]))                                 # L3 coordinated co-response
  }
  # retention failed (or no L3/L4 above): association/heterogeneity -> L2.
  if (within_assoc || hetero_nom) return(list(level = 2L, hac = HAC_TEXT["2"]))            # L2 simple association
  if (Aresp || Mresp) return(list(level = 1L, hac = HAC_TEXT["1"]))                         # L1 single-endpoint response
  return(list(level = 0L, hac = HAC_TEXT["0"]))                                            # L0 no usable response
}

decision10_cols <- c(
  "analysis_id", "blind_compound_id", "blind_window_id", "window_label",
  "actual_doses_used", "n_dose_levels", "n_wells", "n_plates",
  "A_endpoint", "M_endpoint", "A_response_detected", "M_response_detected",
  "A_response_summary", "M_response_summary", "within_well_correlation_summary",
  "heterogeneity_result", "single_cell_distribution_result", "single_cell_added_value_class",
  "dose_response_co_movement", "slope_ratio_reportable", "slope_ratio",
  "fieller_low", "fieller_high", "slopes_same_or_opposite_sign", "ratio_withheld_reason",
  "plate_consistency", "retention_qc", "saturation_qc", "one_slope_adequacy",
  "multi_regime_flag", "evidence_level_0_to_4", "highest_allowed_conclusion",
  "causation_supported", "mediation_supported", "direction_identified", "manager_sentence")

# Extra (carry-forward-specific) columns appended AFTER manager_sentence.
extra_cols <- c(
  "analysis_scope", "included_in_named_window_inventory",
  "old_frozen_ratio", "old_frozen_ratio_status",
  "strict_gate_ratio_status", "strict_gate_withheld_reason",
  "proportional_coupling_supported", "within_cell_coupling_summary")

win_rows <- lapply(inventory_public$analysis_id, function(aid) {
  inv <- inventory_public[analysis_id == aid]
  ce  <- central[analysis_id == aid]
  br  <- ratios[analysis_id == aid][order(
    match(endpoint_family, c("level_to_level", "heterogeneity_to_heterogeneity",
                             "level_to_heterogeneity", "heterogeneity_to_level",
                             "tail_quantile_coupling")),
    -ratio_reportable, -(abs(tA) + abs(tM)))][1]
  he  <- hetero_by_window[analysis_id == aid]
  wi  <- within_small[analysis_id == aid]
  included <- isTRUE(inv$included_in_named_window_screen)

  gm  <- window_gate_map[analysis_id == aid]
  Aresp <- nrow(ce) && response_flag(ce$tA)
  Mresp <- nrow(ce) && response_flag(ce$tM)
  both  <- Aresp && Mresp
  same  <- both && sign(ce$bA) == sign(ce$bM)
  hetero_nom <- nrow(he) && he$heterogeneity_nominal_count > 0L
  within_assoc <- nrow(wi) && wi$within_well_coupling_summary != "no_within_well_A_M_association"

  # DEFECT 1/2 fix: use the SHARED window_gate_map so all_compound_conclusions and
  # the 09/10/single_cell reconciliation consult identical per-window gate values.
  multi_regime <- nrow(gm) && isTRUE(gm$win_multi_regime)
  retention_ok <- nrow(gm) && isTRUE(gm$win_retention_ok)

  # DEFECT 1 fix: reportable = existing fit_pair gates AND not multi-regime.
  # DEFECT 2 fix: reportable also requires retention_ok (belt-and-suspenders).
  ratio_gates_ok <- nrow(ce) && isTRUE(ce$ratio_reportable)
  ratio_ok <- ratio_gates_ok && !isTRUE(multi_regime) && isTRUE(retention_ok)

  # DECISION 8: ATeam sign is mathematical only -> "same"/"opposite"/"NA".
  signword <- if (both) (if (same) "same" else "opposite") else "NA"

  lad <- ladder_for_window(included, ce, both, same, ratio_ok, hetero_nom, within_assoc,
                           Aresp, Mresp, retention_ok, multi_regime)

  added_class <- {
    # short single-cell added-value class, mirroring 01's logic (condensed).
    qc_indet <- !included || (nrow(ce) && !ce$retention_qc)
    hetero_co <- nrow(he) && he$A_heterogeneity_nominal_count > 0L && he$M_heterogeneity_nominal_count > 0L
    hetero_peak <- nrow(he) && he$heterogeneity_peak_count > 0L
    level_both <- both
    if (qc_indet) "indeterminate_due_to_QC"
    else if (hetero_co && !level_both) "heterogeneity_coupling_without_level_coupling"
    else if (hetero_nom && (hetero_peak || !level_both)) "heterogeneity_reveals_transition"
    else if (within_assoc && !level_both) "within_well_coupling_reveals_cell_state_link"
    else if (level_both && !within_assoc && !hetero_nom) "level_coupling_without_cell_coupling"
    else "no_added_value_detected"
  }

  # DEFECT 1/2 fix: surface the extra withhold reasons in ratio_withheld_reason
  # when the ratio is held back specifically by the multi-regime or retention gate
  # (even if fit_pair's own gates would otherwise have passed).
  withheld <- if (ratio_ok) "" else paste_reasons(
    inv$not_included_reason,
    if (nrow(ce) && !ce$ratio_reportable) ce$ratio_withheld_reason else "",
    if (isTRUE(multi_regime)) "multi_regime_or_regime_crossing" else "",
    if (!isTRUE(retention_ok)) "retention_qc_failed" else "")

  hetero_res <- if (hetero_nom)
    sprintf("%d nominal spread endpoint(s) (A=%d, M=%d); strongest=%s",
            he$heterogeneity_nominal_count, he$A_heterogeneity_nominal_count,
            he$M_heterogeneity_nominal_count, he$strongest_heterogeneity_metric)
  else "no nominal spread endpoint"

  scd_res <- if (hetero_nom)
    "single-cell distribution endpoints (MAD/IQR/q90-q10/logit spread) summarized per well"
  else "no nominal single-cell distributional dose signal"

  # manager_sentence is driven by the FINAL (capped) highest_allowed_conclusion `lad$hac`, NOT the raw co-movement
  # pattern, so a window downgraded by multi-regime/retention never ships stronger co-response wording than its level.
  why <- if (nzchar(withheld)) withheld else "stricter gates were not all met"
  # response-pattern phrase consistent with the A_response_detected / M_response_detected flags (no contradiction)
  resp_desc <- if (isTRUE(Aresp) && isTRUE(Mresp)) "A and M each show a nominal dose response"
    else if (isTRUE(Aresp) && !isTRUE(Mresp)) "A shows a nominal dose response while M does not"
    else if (!isTRUE(Aresp) && isTRUE(Mresp)) "M shows a nominal dose response while A does not"
    else "neither A nor M shows a clear dose-response slope (the simple-association call rests on a within-well association or single-cell heterogeneity signal)"
  manager <- if (!included) {
    sprintf("%s was retained as a requested blinded row but could not be analyzed.", inv$window_label_blinded)
  } else if (lad$hac == "proportional_local_coupling") {
    sprintf("%s / %s shows replicated, approximately proportional local dose-response coupling over the requested blinded window; A and M slopes are of %s mathematical sign. This is a descriptive co-response nomination, not causation or mediation.",
            inv$window_label_blinded, inv$blind_compound_id, signword)
  } else if (lad$hac == "coordinated_dose_associated_co_response") {
    sprintf("%s / %s shows coordinated dose-associated co-response with %s mathematical sign, but the proportional local slope ratio is withheld because %s. This remains a descriptive co-response nomination, not causation or mediation.",
            inv$window_label_blinded, inv$blind_compound_id, signword, why)
  } else if (lad$hac == "simple_association") {
    sprintf("%s / %s highest allowed conclusion: simple_association. %s; coordinated dose-associated co-response and proportional local coupling are NOT supported because %s. This does not establish causation, mediation, or direction.",
            inv$window_label_blinded, inv$blind_compound_id, resp_desc, why)
  } else {
    sprintf("%s / %s highest allowed conclusion: %s. This does not establish causation, mediation, or direction.",
            inv$window_label_blinded, inv$blind_compound_id, lad$hac)
  }

  data.table(
    analysis_id = aid,
    blind_compound_id = inv$blind_compound_id,
    blind_window_id = inv$window_label_blinded,
    window_label = inv$regime_tag,                          # blinded public regime label
    actual_doses_used = inv$actual_doses_used,
    n_dose_levels = inv$n_dose_levels_used,
    n_wells = inv$n_wells_used,
    n_plates = inv$n_plates_used,
    A_endpoint = "A_level_median",
    M_endpoint = "M_level_median",
    A_response_detected = Aresp,
    M_response_detected = Mresp,
    A_response_summary = if (nrow(ce)) feature_word(ce$bA, ce$tA) else "not estimable",
    M_response_summary = if (nrow(ce)) feature_word(ce$bM, ce$tM) else "not estimable",
    within_well_correlation_summary = if (nrow(wi)) wi$within_well_coupling_summary else "not_interpretable_due_to_QC",
    heterogeneity_result = hetero_res,
    single_cell_distribution_result = scd_res,
    single_cell_added_value_class = added_class,
    dose_response_co_movement = both,
    slope_ratio_reportable = ratio_ok,                      # fit_pair gates AND !multi_regime AND retention_ok
    slope_ratio = if (nrow(ce)) ce$ratio_bM_over_bA else NA_real_,
    fieller_low = if (nrow(ce)) ce$fieller_low else NA_real_,
    fieller_high = if (nrow(ce)) ce$fieller_high else NA_real_,
    slopes_same_or_opposite_sign = signword,
    ratio_withheld_reason = withheld,
    plate_consistency = if (nrow(ce)) ce$plate_consistency else FALSE,
    retention_qc = if (nrow(ce)) ce$retention_qc else FALSE,
    saturation_qc = if (nrow(ce)) ce$saturation_qc else FALSE,
    one_slope_adequacy = if (nrow(ce)) ce$one_slope_adequacy else FALSE,
    multi_regime_flag = isTRUE(multi_regime),
    evidence_level_0_to_4 = lad$level,
    highest_allowed_conclusion = lad$hac,
    causation_supported = FALSE,                            # DECISION 6: literal FALSE
    mediation_supported = FALSE,                            # DECISION 6: literal FALSE
    direction_identified = FALSE,                           # DECISION 6: literal FALSE
    manager_sentence = manager,
    # ---- extra carry-forward columns: NA for named-window rows ----
    analysis_scope = "named_window",
    included_in_named_window_inventory = TRUE,
    old_frozen_ratio = NA_real_,
    old_frozen_ratio_status = NA_character_,
    strict_gate_ratio_status = NA_character_,
    strict_gate_withheld_reason = NA_character_,
    proportional_coupling_supported = NA,
    within_cell_coupling_summary = NA_character_)
})
named_window_table <- rbindlist(win_rows, fill = TRUE)

# ---- DECISION 1: Compound_021 direct-question frozen carry-forward row ------
# Read the frozen original-gate ratio directly from the frozen bundle (READ-ONLY).
fr08 <- fread(file.path(ROOT, "results/blinded/08_slope_ratio_estimates.csv"))
c21  <- fr08[blind_compound_id == "Compound_021" & solvent_regime == "SolventRegime_02"]
if (nrow(c21) != 1L) STOP("Expected exactly one frozen Compound_021/SolventRegime_02 row, found %d", nrow(c21))
# Sanity-check the frozen values match the documented carry-forward numbers.
stopifnot(isTRUE(c21$report_ratio))
if (abs(c21$ratio_bM_bA - (-0.4872)) > 1e-3) STOP("Frozen Compound_021 ratio drifted: %f", c21$ratio_bM_bA)
if (abs(c21$fieller_lo  - (-0.8470)) > 1e-3) STOP("Frozen Compound_021 fieller_lo drifted: %f", c21$fieller_lo)
if (abs(c21$fieller_hi  - (-0.3792)) > 1e-3) STOP("Frozen Compound_021 fieller_hi drifted: %f", c21$fieller_hi)

c21_manager <- paste0(
  "Compound_021 shows opposite-direction dose-associated co-response in the older frozen analysis, ",
  "but under the stricter current gates the proportional slope ratio is withheld. ",
  "Therefore, it should not be called proportional local coupling. ",
  "The within-well single-cell A-M association is approximately zero, so this is not strong cell-by-cell coupling. ",
  "The result remains a descriptive co-response nomination, not causation or mediation.")

carry_forward <- data.table(
  analysis_id = "Compound_021_direct_question",
  blind_compound_id = "Compound_021",
  blind_window_id = NA_character_,
  window_label = NA_character_,
  actual_doses_used = NA_character_,
  n_dose_levels = NA_integer_,
  n_wells = NA_integer_,
  n_plates = NA_integer_,
  A_endpoint = NA_character_,
  M_endpoint = NA_character_,
  A_response_detected = NA,
  M_response_detected = NA,
  A_response_summary = NA_character_,
  M_response_summary = NA_character_,
  within_well_correlation_summary = NA_character_,
  heterogeneity_result = NA_character_,
  single_cell_distribution_result = NA_character_,
  single_cell_added_value_class = NA_character_,
  dose_response_co_movement = NA,
  slope_ratio_reportable = FALSE,                           # current stricter gate withholds
  slope_ratio = -0.4872,                                    # superseded original-gate value (see old_frozen_ratio)
  fieller_low = c21$fieller_lo,
  fieller_high = c21$fieller_hi,
  slopes_same_or_opposite_sign = "opposite",
  ratio_withheld_reason = "superseded_by_stricter_gate",
  plate_consistency = NA,
  retention_qc = NA,
  saturation_qc = NA,
  one_slope_adequacy = NA,
  multi_regime_flag = NA,
  evidence_level_0_to_4 = 3L,
  highest_allowed_conclusion = "opposite_direction_dose_associated_co_response",
  causation_supported = FALSE,
  mediation_supported = FALSE,
  direction_identified = FALSE,
  manager_sentence = c21_manager,
  # ---- extra carry-forward columns ----
  analysis_scope = "direct_question_frozen_carry_forward",
  included_in_named_window_inventory = FALSE,
  old_frozen_ratio = -0.4872,
  old_frozen_ratio_status = "original_gate_reported",
  strict_gate_ratio_status = "withheld",
  strict_gate_withheld_reason = "multi_regime_or_stricter_gate_failure",
  proportional_coupling_supported = FALSE,
  within_cell_coupling_summary = "approximately_zero")

all_compound_conclusions <- rbindlist(list(named_window_table, carry_forward), fill = TRUE)
setcolorder(all_compound_conclusions, c(decision10_cols, extra_cols))

# Hard invariants (DECISION 6): causation/mediation/direction FALSE; level in 0..4.
stopifnot(all(all_compound_conclusions$causation_supported == FALSE))
stopifnot(all(all_compound_conclusions$mediation_supported == FALSE))
stopifnot(all(all_compound_conclusions$direction_identified == FALSE))
stopifnot(all(all_compound_conclusions$evidence_level_0_to_4 %in% 0:4))
# Exactly 10 named windows; carry-forward not counted among them.
n_named <- sum(all_compound_conclusions$included_in_named_window_inventory == TRUE)
n_carry <- sum(all_compound_conclusions$included_in_named_window_inventory == FALSE)
if (n_named != 10L) STOP("Expected 10 named-window rows, found %d", n_named)
if (n_carry != 1L)  STOP("Expected exactly 1 carry-forward row, found %d", n_carry)

safe_fwrite(all_compound_conclusions, file.path(PUB, "all_compound_conclusions.csv"))

# ===========================================================================
# 4b. SINGLE SOURCE OF TRUTH RECONCILIATION.
#     all_compound_conclusions.csv is authoritative per window. Build a verdict
#     map {analysis_id -> highest_allowed_conclusion, slope_ratio_reportable,
#     ratio_withheld_reason} from it, then JOIN it onto the 01-produced
#     10_response_pattern_classification.csv and single_cell_added_value_conclusions.csv
#     so neither can claim a non-reportable window is reportable / proportional.
#     (09 + alias were already reconciled above via window_gate_map; the central
#     all_compound slope_ratio_reportable derives from that same map, so the two
#     reconciliations are consistent by construction.)
# ===========================================================================
verdict_map <- all_compound_conclusions[
  included_in_named_window_inventory == TRUE,
  .(analysis_id,
    auth_highest = highest_allowed_conclusion,
    auth_reportable = slope_ratio_reportable,
    auth_withheld = ratio_withheld_reason,
    auth_manager = manager_sentence)]      # authoritative capped sentence, propagated to narrative files
setkey(verdict_map, analysis_id)

# any text that asserts proportional local coupling, regardless of phrasing
PROP_RE <- "proportional[^|]*coupl|approximately proportional"

# ---- 10_response_pattern_classification.csv (produced by 01) ----------------
f10 <- file.path(PUB, "10_response_pattern_classification.csv")
if (file.exists(f10)) {
  t10 <- fread(f10)
  t10 <- merge(t10, verdict_map, by = "analysis_id", all.x = TRUE, sort = FALSE)
  # overwrite the authoritative conclusion column
  t10[!is.na(auth_highest), highest_allowed_conclusion := auth_highest]
  # central_ratio_reportable / best_ratio_reportable must agree with authority
  if ("central_ratio_reportable" %in% names(t10))
    t10[!is.na(auth_reportable), central_ratio_reportable := auth_reportable]
  if ("best_ratio_reportable" %in% names(t10))
    t10[!is.na(auth_reportable) & auth_reportable == FALSE, best_ratio_reportable := FALSE]
  # carry the authoritative withhold reason UNCONDITIONALLY so no stale/incomplete reason survives
  if ("best_ratio_withheld_reason" %in% names(t10))
    t10[!is.na(auth_reportable) & auth_reportable == FALSE, best_ratio_withheld_reason := auth_withheld]
  # scrub any residual 'proportional...coupling' text in free-text columns for
  # windows the authority marks non-reportable.
  txt_cols <- names(t10)[vapply(t10, is.character, logical(1))]
  for (cc in setdiff(txt_cols, "analysis_id")) {
    bad <- (!is.na(t10$auth_reportable) & t10$auth_reportable == FALSE &
              grepl(PROP_RE, t10[[cc]], ignore.case = TRUE))
    if (any(bad)) t10[bad, (cc) := t10$auth_highest[bad]]
  }
  t10[, c("auth_highest", "auth_reportable", "auth_withheld", "auth_manager") := NULL]
  safe_fwrite(t10, f10)
}

# ---- single_cell_added_value_conclusions.csv (produced by 01) ---------------
fsa <- file.path(PUB, "single_cell_added_value_conclusions.csv")
if (file.exists(fsa)) {
  sa <- fread(fsa)
  sa <- merge(sa, verdict_map, by = "analysis_id", all.x = TRUE, sort = FALSE)
  if ("highest_supported_conclusion" %in% names(sa))
    sa[!is.na(auth_highest), highest_supported_conclusion := auth_highest]
  # manager_sentence is the authoritative capped window sentence (same as all_compound), so a downgraded
  # window can never ship an overstated co-response/coupling prefix from 01's own classification.
  if ("manager_sentence" %in% names(sa))
    sa[!is.na(auth_manager), manager_sentence := auth_manager]
  # backstop: scrub any residual co-response/proportional ASSERTION in other narrative columns for windows
  # whose authoritative conclusion is NOT itself a co-response/coupling conclusion.
  CORESP_HAC <- c("coordinated_dose_associated_co_response",
                  "opposite_direction_dose_associated_co_response", "proportional_local_coupling")
  ASSERT_RE <- "co-?response|coordinated dose|proportional[^|]*coupl|approximately proportional"
  txt_cols <- names(sa)[vapply(sa, is.character, logical(1))]
  for (cc in setdiff(txt_cols, c("analysis_id", "manager_sentence", "highest_supported_conclusion"))) {
    bad <- (!is.na(sa$auth_reportable) & sa$auth_reportable == FALSE &
              !(sa$auth_highest %in% CORESP_HAC) &
              grepl(ASSERT_RE, sa[[cc]], ignore.case = TRUE))
    if (any(bad)) sa[bad, (cc) := sa$auth_highest[bad]]
  }
  sa[, c("auth_highest", "auth_reportable", "auth_withheld", "auth_manager") := NULL]
  safe_fwrite(sa, fsa)
}

# ===========================================================================
# 5. DECISION 11: augment requested_window_inventory.csv with per-window fields
#    + the Decision-2 dual-window (NW008/NW009) primary/sensitivity fields.
# ===========================================================================
inv_aug_rows <- lapply(inventory_public$analysis_id, function(aid) {
  inv <- inventory_public[analysis_id == aid]
  d10 <- all_compound_conclusions[analysis_id == aid]
  role <- inv$role                                          # from WINDOWS$role
  primary_or_sensitivity <- if (role == "sensitivity") "sensitivity" else "primary"
  # NW009 = primary, NW008 = sensitivity (Decision 2). They resolve to different
  # doses so both rows are kept (never collapsed).
  is_dual <- inv$blind_compound_id == "Compound_022" && aid %in% c("NW008", "NW009")
  included_primary     <- primary_or_sensitivity == "primary"
  included_sensitivity <- primary_or_sensitivity == "sensitivity"
  pass_fail <- if (!isTRUE(inv$included_in_named_window_screen)) "excluded" else
    if (isTRUE(d10$slope_ratio_reportable)) "pass_proportional_coupling" else "co_response_ratio_withheld"
  fail_reason <- if (pass_fail == "pass_proportional_coupling") "" else d10$ratio_withheld_reason
  qc_status <- if (isTRUE(d10$retention_qc) && isTRUE(d10$saturation_qc)) "qc_pass" else "qc_flagged"
  data.table(
    analysis_id = aid,
    blind_compound_id = inv$blind_compound_id,
    window_label_blinded = inv$window_label_blinded,
    requested_window_label = inv$requested_window_label_public,
    requested_window_label_public = inv$requested_window_label_public,
    regime_tag = inv$regime_tag,
    requested_dose_min_uM = inv$requested_dose_min_uM,
    requested_dose_max_uM = inv$requested_dose_max_uM,
    actual_doses_found = inv$actual_doses_available,
    actual_doses_used = inv$actual_doses_used,
    n_dose_levels_used = inv$n_dose_levels_used,
    n_wells = inv$n_wells_used,
    n_plates = inv$n_plates_used,
    background_id = inv$background_id,
    matched_baseline_condition_id = inv$matched_baseline_condition_id,
    local_reference_condition_id = inv$local_reference_condition_id,
    included = isTRUE(inv$included_in_named_window_screen),
    reason_if_not_included = inv$not_included_reason,
    qc_status = qc_status,
    highest_allowed_conclusion = d10$highest_allowed_conclusion,
    evidence_level_0_to_4 = d10$evidence_level_0_to_4,
    # ---- DECISION 2 dual-window fields ----
    is_dual_window_compound = is_dual,
    primary_or_sensitivity = primary_or_sensitivity,
    included_in_primary_summary = included_primary,
    included_in_sensitivity_summary = included_sensitivity,
    pass_fail_status = pass_fail,
    failure_reason_if_any = fail_reason)
})
inventory_aug <- rbindlist(inv_aug_rows, fill = TRUE)
safe_fwrite(inventory_aug, file.path(PUB, "requested_window_inventory.csv"))

# Verify NW009=primary / NW008=sensitivity (Decision 2).
stopifnot(inventory_aug[analysis_id == "NW009", primary_or_sensitivity] == "primary")
stopifnot(inventory_aug[analysis_id == "NW008", primary_or_sensitivity] == "sensitivity")

# ===========================================================================
# 6. DECISIONS 3/6/7/8: rewrite BLINDED_NAMED_WINDOW_SUMMARY.md (blinded).
# ===========================================================================
sum_table <- all_compound_conclusions[included_in_named_window_inventory == TRUE][order(blind_window_id)]
table_lines <- sum_table[, sprintf("| %s | %s | %s | %s | %s | %s | %s |",
  blind_window_id, blind_compound_id, window_label, actual_doses_used,
  ifelse(included_in_named_window_inventory, "yes", "no"),
  ifelse(slope_ratio_reportable, "yes", "no"),
  highest_allowed_conclusion)]

added_value_lines <- all_compound_conclusions[included_in_named_window_inventory == TRUE][order(blind_window_id),
  sprintf("- `%s` / `%s`: %s", blind_window_id, blind_compound_id, single_cell_added_value_class)]

md <- c(
  "# Blinded Named-Window Single-Cell Summary (Finalized Deliverable)",
  "",
  sprintf("Generated by `scripts/blinded_named_window/02_finalize_named_window_deliverable.R` with seed `%d`.", SEED),
  "",
  "This is a public, blinded analysis layer built from the frozen blinded cell table. A trusted private selector maps requested names to existing blinded IDs in a separate step; every identifier here (compound, window, plate, well, background, condition) is blinded. The frozen discovery bundle was verified (52/52 OK) and is never modified.",
  "",
  "## Conclusion Ladder (Levels 0-4)",
  "",
  "- **L0 - no usable response**: no usable A or M dose response in the requested window.",
  "- **L1 - single-endpoint response**: only one endpoint (A or M) shows a dose response.",
  "- **L2 - simple association / single-endpoint pattern**: Level 2 indicates an association or single-cell/distributional signal that does not rise to coordinated replicated dose-response co-movement. This includes windows where only one endpoint responds across dose (e.g. \"M shows a nominal dose response while A does not\" or \"A shows a nominal dose response while M does not\"); coordinated co-response and proportional coupling are not supported. **Level 2 is NOT replicated A-M dose-response coupling.**",
  "- **L3 - coordinated dose-associated co-response**: A and M both respond across dose in a coordinated way (same or opposite mathematical sign), but the slope ratio is **withheld** by the QC gates. L3 is described as \"coordinated dose-associated co-response\"; it is NOT \"proportional coupling\" (that term is reserved for L4).",
  "- **L4 - proportional local coupling**: replicated, approximately-proportional local dose-response coupling, i.e. the slope ratio is reportable with ALL gates passing (denominator strength, bounded Fieller interval, one-slope adequacy, plate consistency, leave-one-plate stability, retention, saturation/floor).",
  "",
  "**Evidence-level result for this deliverable:** Under the stricter named-window gates, no analyzed named window reaches Level 4 proportional local dose-response coupling. The strongest supported named-window conclusions are Level 3 coordinated dose-associated co-response for some windows and Level 2 association/single-endpoint patterns for others. No window supports causal mediation or direction. (No summary statement implies a named window passed proportional coupling: a window is L4 only when `slope_ratio_reportable = TRUE` and `evidence_level_0_to_4 = 4`, which is the case for zero named windows here.)",
  "",
  "**Level 5 (causal mediation / direction) is NOT assignable in this dataset.** For every row in `all_compound_conclusions.csv`, `causation_supported`, `mediation_supported`, and `direction_identified` are literally FALSE. A window is assigned L4 only when its slope ratio is reportable with all gates passing; otherwise it is downgraded to L3/L2/L1/L0 (or marked QC-indeterminate).",
  "",
  "### What \"Level 5 not assignable\" means (and does NOT mean)",
  "",
  "\"Level 5 (causal mediation / direction) is not assignable in this dataset\" means: **this replicated cross-sectional dose-response dataset is not suitable for establishing causal mediation or causal direction** - it is the wrong *kind* of data/design for that question. It does **NOT** mean the data proved there is no causal mediation; the data neither establishes nor refutes mediation. The highest supported conclusion is descriptive co-response (and, only where all QC gates pass, approximately proportional local coupling - a level that NO named window in this deliverable reaches).",
  "",
  "Of the two readings of \"not assignable\": **(A)** \"no causal mediation was found in the data\" versus **(B)** \"the kind of data collected is not suitable for finding causal mediation\" - the correct one is **(B)**. Establishing mediation or A->M / M->A direction would require an interventional or longitudinal design that perturbs one endpoint and observes the response of the other; a 3-plate replicated cross-sectional dose-response screen cannot identify that.",
  "",
  "## Decision 7 - What These Conclusions Mean (and Do Not Mean)",
  "",
  "These are four distinct, increasingly demanding ideas:",
  "",
  "1. **Correlation** - two quantities move together with no dose ordering required.",
  "2. **Coordinated dose-response** - A and M both change across ordered doses.",
  "3. **Proportional local coupling** - the local A and M dose-slopes are in an approximately fixed ratio, established with dose ordering, plate replication, local slope estimates, QC gates, and slope-ratio uncertainty.",
  "4. **Causal mediation** - one endpoint causally transmits the dose effect to the other. This is NOT assignable here.",
  "",
  "> Proportional local dose-response coupling is stronger than simple correlation because it uses dose ordering, plate-level replication, local slope estimates, QC gates, and slope-ratio uncertainty. However, it is still descriptive co-response, not causation or mediation.",
  "",
  "## Decision 3 - Within-Well Coupling Is a Benchmark, Not a QC Failure",
  "",
  "> Near-zero within-well coupling is an expected benchmark and should not be treated as a QC failure. It indicates that the single-cell A-M relationship within a fixed well/dose is weak, even if the well-level dose-response summaries co-move.",
  "",
  "Four distinct quantities must not be conflated:",
  "",
  "- **Dose-level co-response** - whether A and M well-level summaries both change across dose.",
  "- **Proportional coupling** - whether those dose-slopes are in an approximately fixed ratio (gated).",
  "- **Within-well cell-by-cell association** - the A-M correlation computed inside a single fixed well/dose (the benchmark above).",
  "- **Cell-to-cell heterogeneity response** - whether the cell-to-cell spread (MAD, IQR, q90-q10, logit spread) of A or M changes across dose.",
  "",
  "## Decision 8 - ATeam Sign Is Mathematical Only",
  "",
  "The ATeam reporter signal's sign is a mathematical property of the fitted slope only. This summary deliberately avoids any biological-direction language for the reporter signal (no claims about ATP being lost, made, or built up; no \"right-versus-wrong\" sign framing; no sign-based uncoupling claim). Slopes are described only as \"A slope is positive/negative\" and pairs only as \"A and M have the same/opposite mathematical sign\".",
  "",
  "## Requested Named-Window Summary",
  "",
  "| Window | Compound | Regime (blinded) | Doses Used | Included | Slope-Ratio Reportable | Highest Allowed Conclusion |",
  "|---|---|---|---|---|---|---|",
  table_lines,
  "",
  "## What Single-Cell Data Added Beyond Well-Level Summaries",
  "",
  "Single-cell endpoints evaluated here are per-well distribution summaries: MAD, IQR, q90-q10, bounded-morphology logit-scale spread, within-well A-M association, and (Decision 9) the new `heterogeneity_to_level` family that relates the per-well cell-to-cell spread of A_level to the M_level. These are summarized per well before any dose-response conclusion is made; cells are never used as treatment replicates.",
  "",
  added_value_lines,
  "",
  "## Figures",
  "",
  "- `figures/fig_ATeam_vs_morphology_local_slopes.png` (+ `.pdf`): one point per requested blinded window; x = local morphology (M) dose-response slope, y = local ATeam (A) dose-response slope; colour = highest allowed conclusion class, shape = same vs opposite mathematical slope sign, open symbols = slope ratio withheld (no window is reportable here). **This plot summarizes descriptive replicated dose-response co-response. It does not establish causal mediation or direction.**",
  "- `figures/fig_compound_window_conclusion_heatmap.png` (+ `.pdf`): per-window conclusion matrix (morphology/ATeam response, heterogeneity-at-transition, within-well coupling, slope-ratio reportability, highest allowed conclusion).",
  "- `figures/fig_named_window_ATeam_x_morphology_y_slope_space.png` (+ `.pdf`): slope-space analogue with x = ATeam slope (bA), y = morphology slope (bM); two Level-3 windows labelled; Compound_021/carry-forward shown as a grey reference diamond (not in the 10).",
  "- `figures/fig_Level3_windows_dose_response_by_plate.png` (+ `.pdf`): the replicated per-plate dose-response curves behind the two Level-3 coordinated-co-response calls (ATeam and morphology endpoints; points = wells, lines = plates).",
  "- `figures/fig_single_cell_heterogeneity_value_add.png` (+ `.pdf`): cell-to-cell heterogeneity (q90-q10 spread) by dose and plate for the heterogeneity-reveals-transition windows - what single-cell data add beyond well medians.",
  "- `figures/fig_named_window_QC_retention_and_withhold_reasons.png`: QC gate pass/fail matrix explaining why no named window reaches Level 4.",
  "- Full captions: `figures/FIGURE_CAPTIONS.md`.",
  "",
  "## Manager Question - Strongest Allowed Conclusion",
  "",
  "**Result for this deliverable:** once multi-regime and retention gates are enforced, **no named window reaches L4 (proportional local coupling)**. The strongest supported conclusion is coordinated dose-associated co-response (L3) for two windows (slope ratio withheld); the rest are simple association (L2). In no case can this analysis nominate causation, mediation, or direction.",
  "",
  "General rule: the strongest *possible* conclusion is replicated, approximately-proportional local coupling (L4), and only when every QC gate passes for a window; otherwise the conclusion is downgraded to coordinated dose-associated co-response (L3), simple association (L2), single-endpoint response (L1), no usable response (L0), or marked not interpretable due to QC. Treatment-level conclusions use wells and plates; single cells contribute within-well distribution summaries only.",
  "",
  "## FAQ",
  "",
  "**Q: Does \"Level 5 not assignable\" mean the analysis found no causal mediation?**",
  "No. It means the dataset design is not suitable for establishing causal mediation or direction (reading B, not A). The data neither establishes nor refutes mediation; it supports only descriptive co-response (and, only where every QC gate passes, approximately proportional local coupling - a level no named window in this deliverable reaches).",
  "",
  "**Q: What is the strongest claim this analysis can support?**",
  "Replicated, approximately-proportional local A-M dose-response coupling (L4), and only when every QC gate passes for a window. In this deliverable, once multi-regime and retention gates are enforced, no named window reaches L4; the strongest is coordinated dose-associated co-response (L3).",
  "",
  "**Q: Is the ATeam reporter-signal sign interpreted biologically?**",
  "No. Its slope sign is treated as a mathematical property only (no ATP up/down interpretation, no right/wrong-sign framing).",
  "",
  "**Q: Are single cells used as treatment replicates?**",
  "No. Wells and plates are the experimental units; single cells contribute within-well distribution summaries only.",
  "",
  "## Direct-Question Appendix: Compound_021 (Frozen Carry-Forward, NOT a Named Window)",
  "",
  "Compound_021 is not part of the 10 named-window inventory. It is included only as a direct-question carry-forward from the frozen blinded discovery result. Under stricter current gates, the old reported ratio is withheld, and the highest current conclusion is opposite-direction dose-associated co-response, not proportional local coupling. (`included_in_named_window_inventory = FALSE`; it does not count toward any named-window denominator. The real compound identity for Compound_021 lives only in the private decode key, never in this public summary.)",
  "",
  sprintf("Specifically: under the original frozen gate it reported a slope ratio of %.4f (Fieller %.4f to %.4f); under the stricter current screen the ratio verdict is **withheld**, the joint pattern is opposite-direction, and the within-well single-cell A-M coupling is approximately zero.",
          -0.4872, c21$fieller_lo, c21$fieller_hi),
  "",
  paste0("> ", c21_manager)
)
safe_write_lines(md, file.path(PUB, "BLINDED_NAMED_WINDOW_SUMMARY.md"))

# ===========================================================================
# 7. Regenerate output_hashes.csv + append a RUN_LOG.txt line.
#    (Do not delete the other concurrent outputs.)
# ===========================================================================
public_files <- c(
  "requested_window_inventory.csv",
  "all_compound_conclusions.csv",
  "heterogeneity_transition_conclusions.csv",
  "within_well_single_cell_coupling.csv",
  "local_slope_ratios_by_endpoint_family.csv",
  "single_cell_added_value_conclusions.csv",
  "BLINDED_NAMED_WINDOW_SUMMARY.md",
  "04_well_distribution_summaries.csv",
  "05_named_window_dose_landscape.csv",
  "07_heterogeneity_transition_conclusions.csv",
  "08_within_well_single_cell_coupling.csv",
  "09_local_slope_ratios_by_endpoint_family.csv",
  "10_response_pattern_classification.csv")
hashes <- data.table(file = public_files[file.exists(file.path(PUB, public_files))])
hashes[, sha256 := vapply(file.path(PUB, file), sha256_of, character(1))]
safe_fwrite(hashes, file.path(PUB, "output_hashes.csv"))

log_path <- file.path(PUB, "RUN_LOG.txt")
# reportable_final = windows reaching L4 in the FINAL deliverable, i.e. after the multi_regime / regime-crossing and
# retention gates are applied (NOT the raw fit_pair central count, which can be higher).
n_reportable_final <- sum(named_window_table$slope_ratio_reportable %in% TRUE)
# Reconcile RUN_LOG: clarify the stale pre-gate count from script 01, and DROP any prior FINALIZED lines so re-runs
# do not accumulate / contradict (the post-gate reportable_final is the single authoritative count).
base <- if (file.exists(log_path)) readLines(log_path, warn = FALSE) else character(0)
base <- base[!grepl("^FINALIZED by 02_finalize", base)]
base <- sub("^reportable_central_ratios=([0-9]+)$",
            "reportable_central_ratios_pregate=\\1 (pre-gate fit_pair count from script 01; superseded by reportable_final below)", base)
writeLines(c(base,
  sprintf("FINALIZED by 02_finalize_named_window_deliverable.R seed=%d at %s; frozen=%d/52 OK; named_windows=%d; carry_forward=%d; endpoint_families=%d (incl heterogeneity_to_level); reportable_final=%d (post multi_regime+retention gates; AUTHORITATIVE)",
          SEED, format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), n_ok, n_named, n_carry, length(fam_expect), n_reportable_final)),
  log_path)

cat(sprintf("Finalize complete: %d named windows + %d carry-forward; 09 families=%d; frozen %d/52 OK.\n",
            n_named, n_carry, length(fam_present), n_ok))

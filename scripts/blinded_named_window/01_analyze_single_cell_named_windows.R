#!/usr/bin/env Rscript
# 01_analyze_single_cell_named_windows.R
#
# Blinded named-window single-cell analysis. This downstream layer reads the
# frozen blinded Phase 1-3 artifacts, uses the private named selector only to
# map requested names to existing blinded IDs, and writes public blinded outputs
# under results/blinded_named_window_single_cell/.

suppressPackageStartupMessages(library(data.table))

args0 <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)[1]
script_dir <- if (!is.na(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)) else getwd()
source(file.path(script_dir, "_config.R"))

set.seed(SEED)
setwd(ROOT)

STOP <- function(...) stop(sprintf(...), call. = FALSE)

norm_path <- function(path) normalizePath(path, winslash = "/", mustWork = FALSE)
inside_root <- function(path, root) {
  p <- norm_path(path)
  r <- norm_path(root)
  identical(p, r) || startsWith(p, paste0(r, "/"))
}
assert_write_path <- function(path) {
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
  if (isTRUE(public)) deny_scan_named(data.table(text = lines), basename(path))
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
collapse_vals <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return("")
  paste(sort(unique(as.character(x))), collapse = ";")
}
collapse_num <- function(x) {
  x <- sort(unique(x[is.finite(x)]))
  if (!length(x)) return("")
  paste(format(x, trim = TRUE, scientific = FALSE), collapse = ";")
}
fmt_num <- function(x, digits = 4) {
  ifelse(is.finite(x), format(round(x, digits), trim = TRUE, scientific = FALSE), "")
}
paste_reasons <- function(...) {
  vals <- unlist(list(...), use.names = FALSE)
  vals <- vals[nzchar(vals) & !is.na(vals)]
  if (!length(vals)) "" else paste(unique(vals), collapse = "; ")
}

qv <- function(x, p) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  as.numeric(quantile(x, p, names = FALSE, type = 7, na.rm = TRUE))
}
mad1 <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  stats::mad(x, constant = 1, na.rm = TRUE)
}
iqr1 <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  IQR(x, na.rm = TRUE)
}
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
strong_flag <- function(t) is.finite(t) && abs(t) >= DENOM_GATE_T

select_doses <- function(avail, selector, dmin, dmax) {
  avail <- sort(unique(avail[is.finite(avail)]))
  if (selector == "full") return(avail)
  if (selector == "last_three") return(tail(avail, 3))
  avail[avail >= dmin & avail <= dmax]
}

fit_endpoint <- function(w, ycol) {
  d <- copy(w[is.finite(get(ycol)) & is.finite(dose_uM) & dose_uM > 0])
  nd <- uniqueN(d$dose_uM)
  np <- uniqueN(d$plate_id)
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
  p <- 2L + (np - 1L)
  out$df <- nrow(d) - p
  if (out$df < 1L) return(out)
  fit <- tryCatch(lm(y ~ logdose + plate_fac, data = d), error = function(e) NULL)
  if (is.null(fit)) return(out)
  co <- tryCatch(summary(fit)$coef, error = function(e) NULL)
  if (is.null(co) || !"logdose" %in% rownames(co)) return(out)
  out$b <- co["logdose", "Estimate"]
  out$se <- co["logdose", "Std. Error"]
  out$t <- co["logdose", "t value"]
  out$p <- co["logdose", "Pr(>|t|)"]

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
    } else {
      .(plate_slope = NA_real_)
    }
  }, by = plate_id]
  ps <- ps[is.finite(plate_slope)]
  if (is.finite(out$b) && nrow(ps)) {
    out$plate_slope_sign_agreement <- mean(sign(ps$plate_slope) == sign(out$b))
    out$plate_consistency <- nrow(ps) >= 2L && out$plate_slope_sign_agreement >= 2/3
  }

  lopo <- d[, {
    dd <- d[plate_id != .BY$plate_id]
    if (uniqueN(dd$plate_id) < 2L || uniqueN(dd$dose_uM) < 2L) {
      .(b = NA_real_, t = NA_real_)
    } else {
      ff <- tryCatch(lm(y ~ logdose + factor(plate_id), data = dd), error = function(e) NULL)
      cc <- if (is.null(ff)) NULL else tryCatch(summary(ff)$coef, error = function(e) NULL)
      if (is.null(cc) || !"logdose" %in% rownames(cc)) .(b = NA_real_, t = NA_real_) else
        .(b = cc["logdose", "Estimate"], t = cc["logdose", "t value"])
    }
  }, by = plate_id]
  lopo <- lopo[is.finite(b) & is.finite(t)]
  out$lopo_stable <- nrow(lopo) >= 1L &&
    all(sign(lopo$b) == sign(out$b)) &&
    all(abs(lopo$t) >= 2)
  out
}

fieller_ratio <- function(num, den, var_num, var_den, cov_num_den, df) {
  out <- list(ratio = NA_real_, low = NA_real_, high = NA_real_, type = "not_available")
  if (!all(is.finite(c(num, den, var_num, var_den, cov_num_den, df))) || df < 1L || den == 0) return(out)
  out$ratio <- num / den
  tc <- qt(0.975, df)
  a <- den^2 - tc^2 * var_den
  b <- -2 * den * num + 2 * tc^2 * cov_num_den
  cc <- num^2 - tc^2 * var_num
  disc <- b^2 - 4 * a * cc
  if (a <= 0 || disc < 0) {
    out$type <- "unbounded_or_disjoint"
    return(out)
  }
  roots <- c((-b - sqrt(disc)) / (2 * a), (-b + sqrt(disc)) / (2 * a))
  out$low <- min(roots)
  out$high <- max(roots)
  out$type <- "bounded"
  out
}

fit_pair <- function(w, pair) {
  Acol <- pair$A_endpoint
  Mcol <- pair$M_endpoint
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
    base$ratio_withheld_reason <- "insufficient dose or plate replication"
    return(base)
  }
  fitA <- fit_endpoint(d, Acol)
  fitM <- fit_endpoint(d, Mcol)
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
    base$ratio_withheld_reason <- "slope not estimable"
    return(base)
  }

  d[, `:=`(A_y = get(Acol), M_y = get(Mcol), logdose = log10(dose_uM), plate_fac = factor(plate_id))]
  p <- 2L + (uniqueN(d$plate_id) - 1L)
  df <- nrow(d) - p
  if (df >= 1L) {
    fA <- lm(A_y ~ logdose + plate_fac, data = d)
    fM <- lm(M_y ~ logdose + plate_fac, data = d)
    sigma_am <- sum(residuals(fA) * residuals(fM)) / df
    X <- model.matrix(fA)
    xinv <- solve(crossprod(X))
    base$cov_bA_bM <- sigma_am * xinv["logdose", "logdose"]
    ff <- fieller_ratio(num = base$bM, den = base$bA,
                        var_num = base$se_bM^2, var_den = base$se_bA^2,
                        cov_num_den = base$cov_bA_bM, df = df)
    base[, `:=`(ratio_bM_over_bA = ff$ratio,
                ratio_bA_over_bM = ifelse(is.finite(ff$ratio) && ff$ratio != 0, 1 / ff$ratio, NA_real_),
                fieller_low = ff$low, fieller_high = ff$high,
                fieller_type = ff$type)]
  }

  reasons <- c(
    if (base$n_dose_levels < 3L) "fewer than three dose levels" else "",
    if (!base$denominator_gate_pass) "A endpoint denominator did not pass strength gate" else "",
    if (base$fieller_type != "bounded") "Fieller interval not bounded" else "",
    if (!base$one_slope_adequacy) "one-slope adequacy failed" else "",
    if (!base$plate_consistency) "plate consistency failed" else "",
    if (base$leave_one_plate_fragility) "leave-one-plate fragility" else "",
    if (!base$retention_qc) "retention QC failed" else "",
    if (!base$saturation_qc) "saturation/floor QC failed" else ""
  )
  base$ratio_reportable <- base$n_dose_levels >= 3L &&
    base$denominator_gate_pass &&
    base$fieller_type == "bounded" &&
    base$one_slope_adequacy &&
    base$plate_consistency &&
    !base$leave_one_plate_fragility &&
    base$retention_qc &&
    base$saturation_qc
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
       one_slope_adequacy = fit$one_slope_adequacy,
       plate_consistency = fit$plate_consistency)
}

# Inputs ---------------------------------------------------------------------

needed <- c(CELLS_RDS, FLAGS_CSV, MANIFEST, PRIV_SELECTOR)
missing <- needed[!file.exists(needed)]
if (length(missing)) STOP("Missing required input(s): %s", paste(missing, collapse = ", "))

ct <- readRDS(CELLS_RDS)
setDT(ct)
flags <- fread(FLAGS_CSV)
man <- fread(MANIFEST)
selector <- fread(PRIV_SELECTOR, colClasses = "character")

if (nrow(ct) != EXPECT_CELLS) STOP("Cell table row count mismatch: observed %d expected %d", nrow(ct), EXPECT_CELLS)
if (uniqueN(ct[, .(well_id, cell_id)]) != EXPECT_CELLS) STOP("Composite cell key is not unique")
if (uniqueN(ct$well_id) != EXPECT_WELLS) STOP("Well count mismatch")
if (uniqueN(ct$plate_id) != EXPECT_PLATES) STOP("Plate count mismatch")
if (uniqueN(ct$blind_condition_id) != EXPECT_CONDITIONS) STOP("Condition count mismatch")

sel_need <- setdiff(WINDOWS$analysis_id, selector$analysis_id)
if (length(sel_need)) STOP("Private selector missing analysis_id(s): %s", paste(sel_need, collapse = ","))
W <- merge(WINDOWS,
           selector[, .(analysis_id, selector_blind_compound_id = blind_compound_id,
                         private_requested_label = requested_window_label_private,
                         private_real_name = real_name)],
           by = "analysis_id", all.x = TRUE, sort = FALSE)
if (!all(W$blind_compound_id == W$selector_blind_compound_id)) {
  STOP("Config/private selector blind_compound_id mismatch for %s",
       paste(W[blind_compound_id != selector_blind_compound_id, analysis_id], collapse = ","))
}
W[, selector_blind_compound_id := NULL]

previous_discovery <- if (file.exists(file.path(ROOT, "results/blinded/all_compound_conclusions.csv"))) {
  fread(file.path(ROOT, "results/blinded/all_compound_conclusions.csv"))$blind_compound_id
} else character()

# Inventory and well assignments -------------------------------------------

inv_rows <- vector("list", nrow(W))
assignment_rows <- vector("list", nrow(W))
for (i in seq_len(nrow(W))) {
  w <- W[i]
  cm <- man[blind_compound_id == w$blind_compound_id & eligible_for_dose_axis == TRUE & is.finite(dose_uM)]
  avail <- sort(unique(cm$dose_uM))
  used <- select_doses(avail, w$selector, w$dose_min, w$dose_max)
  sub <- cm[dose_uM %in% used]
  included <- nrow(sub) > 0L
  not_reason <- if (!included) "no_actual_doses_in_requested_range" else ""
  n_wells <- uniqueN(sub$well_id)
  n_plates <- uniqueN(sub$plate_id)
  notes <- paste_reasons(
    sprintf("selector=%s", w$selector),
    sprintf("n_doses=%d", length(used)),
    if (length(used) > 3L) "multi-dose window: one-slope adequacy evaluated" else "local three-dose window",
    if (uniqueN(sub$solvent_regime) > 1L || uniqueN(sub$matched_baseline_condition_id) > 1L)
      "crosses blinded reference-regime boundary" else "single blinded reference regime",
    "morph_anchor not used for primary inclusion"
  )
  label_public <- sprintf("%s | %s | %s | %s uM",
                          w$window_label_blinded, w$blind_compound_id, w$regime_tag,
                          if (length(used)) sprintf("%s-%s", format(min(used), trim = TRUE),
                                                    format(max(used), trim = TRUE)) else "none")
  inv_rows[[i]] <- data.table(
    analysis_id = w$analysis_id,
    blind_compound_id = w$blind_compound_id,
    window_label_blinded = w$window_label_blinded,
    requested_window_label_public = label_public,
    requested_dose_min_uM = w$dose_min,
    requested_dose_max_uM = w$dose_max,
    actual_doses_available = collapse_num(avail),
    actual_doses_used = collapse_num(used),
    n_dose_levels_used = length(used),
    n_wells_used = n_wells,
    n_plates_used = n_plates,
    background_id = collapse_vals(sub$background_id),
    matched_baseline_condition_id = collapse_vals(sub$matched_baseline_condition_id),
    local_reference_condition_id = collapse_vals(sub$local_reference_condition_id),
    included_in_named_window_screen = included,
    included_in_previous_blinded_discovery = w$blind_compound_id %in% previous_discovery,
    included_in_morph_anchor_subset = NA,
    not_included_reason = not_reason,
    notes_blinded = notes,
    private_requested_label = w$private_requested_label,
    private_real_name = w$private_real_name,
    private_conditions = collapse_vals(sub$blind_condition_id),
    private_solvent_regimes = collapse_vals(sub$solvent_regime)
  )
  if (included) {
    assignment_rows[[i]] <- unique(sub[, .(
      analysis_id = w$analysis_id,
      blind_compound_id,
      window_label_blinded = w$window_label_blinded,
      regime_tag = w$regime_tag,
      selector = w$selector,
      role = w$role,
      well_id,
      plate_id,
      blind_condition_id,
      dose_uM,
      background_id,
      solvent_regime,
      matched_baseline_condition_id,
      local_reference_condition_id
    )])
  }
}
inventory_all <- rbindlist(inv_rows, fill = TRUE)
inventory_public <- inventory_all[, !c("private_requested_label", "private_real_name",
                                       "private_conditions", "private_solvent_regimes")]
inventory_private <- copy(inventory_all)
safe_fwrite(inventory_public, file.path(PUB, "requested_window_inventory.csv"))
safe_fwrite(inventory_private, file.path(PRIV, "requested_window_inventory_PRIVATE.csv"), public = FALSE)

assignments <- rbindlist(assignment_rows, fill = TRUE)
if (!nrow(assignments)) STOP("No requested windows selected any blinded wells")

# Per-well single-cell distribution summaries --------------------------------

cell_window <- merge(
  ct,
  assignments[, .(analysis_id, blind_compound_id, window_label_blinded, regime_tag, selector, role,
                  well_id, dose_uM, plate_id, blind_condition_id, background_id, solvent_regime,
                  matched_baseline_condition_id, local_reference_condition_id)],
  by = c("well_id", "blind_compound_id", "blind_condition_id", "dose_uM", "plate_id",
         "background_id", "solvent_regime", "matched_baseline_condition_id", "local_reference_condition_id"),
  allow.cartesian = TRUE
)

well_stats <- cell_window[, {
  A <- A_level
  M <- M_level
  Mlog <- logit_clip(M)
  .(
    n_cells = .N,
    A_level_mean = mean(A, na.rm = TRUE),
    A_level_median = median(A, na.rm = TRUE),
    A_level_sd = sd(A, na.rm = TRUE),
    A_level_MAD = mad1(A),
    A_level_IQR = iqr1(A),
    A_level_q05 = qv(A, 0.05),
    A_level_q10 = qv(A, 0.10),
    A_level_q25 = qv(A, 0.25),
    A_level_q75 = qv(A, 0.75),
    A_level_q90 = qv(A, 0.90),
    A_level_q95 = qv(A, 0.95),
    A_level_q90_minus_q10 = qv(A, 0.90) - qv(A, 0.10),
    A_within_cell_variance_median = median(A_within_cell_variance, na.rm = TRUE),
    A_within_cell_MAD_median = median(A_within_cell_MAD, na.rm = TRUE),
    A_ceiling_fraction = mean(A >= ATEAM_CEIL, na.rm = TRUE),
    A_floor_fraction = mean(A <= ATEAM_FLOOR, na.rm = TRUE),
    M_level_mean = mean(M, na.rm = TRUE),
    M_level_median = median(M, na.rm = TRUE),
    M_level_sd = sd(M, na.rm = TRUE),
    M_level_MAD = mad1(M),
    M_level_IQR = iqr1(M),
    M_level_q05 = qv(M, 0.05),
    M_level_q10 = qv(M, 0.10),
    M_level_q25 = qv(M, 0.25),
    M_level_q75 = qv(M, 0.75),
    M_level_q90 = qv(M, 0.90),
    M_level_q95 = qv(M, 0.95),
    M_level_q90_minus_q10 = qv(M, 0.90) - qv(M, 0.10),
    M_level_logit_q90_minus_q10 = qv(Mlog, 0.90) - qv(Mlog, 0.10),
    M_within_cell_variance_median = median(M_within_cell_variance, na.rm = TRUE),
    M_within_cell_MAD_median = median(M_within_cell_MAD, na.rm = TRUE),
    cell_area_median = median(cell_area, na.rm = TRUE),
    n_complete_AM = sum(is.finite(A) & is.finite(M)),
    AM_pearson = safe_cor(A, M, "pearson"),
    AM_spearman = safe_cor(A, M, "spearman")
  )
}, by = .(analysis_id, blind_compound_id, window_label_blinded, regime_tag, selector, role,
          well_id, dose_uM, plate_id, blind_condition_id, background_id, solvent_regime,
          matched_baseline_condition_id, local_reference_condition_id)]

flag_cols <- intersect(names(flags), c(
  "well_id", "retention", "baseline_reference_n_wells", "baseline_reference_is_singleton",
  "baseline_reference_method", "baseline_reference_plate",
  "retention_reference_n_wells", "retention_reference_is_singleton",
  "flag_low_retention", "flag_low_count", "flag_ateam_ceiling_accum",
  "flag_ateam_floor_accum", "flag_plate_outlier", "flag_incomplete_series"
))
flag_small <- unique(flags[, ..flag_cols], by = "well_id")
well_stats <- merge(well_stats, flag_small, by = "well_id", all.x = TRUE)
setcolorder(well_stats, c("analysis_id", "blind_compound_id", "window_label_blinded", "well_id",
                          "plate_id", "dose_uM", setdiff(names(well_stats),
                                                          c("analysis_id", "blind_compound_id",
                                                            "window_label_blinded", "well_id",
                                                            "plate_id", "dose_uM"))))
safe_fwrite(well_stats, file.path(PUB, "04_well_distribution_summaries.csv"))

landscape <- rbindlist(lapply(c(
  "A_level_median", "M_level_median", "A_level_MAD", "M_level_MAD",
  "A_level_IQR", "M_level_IQR", "A_level_q90_minus_q10",
  "M_level_q90_minus_q10", "M_level_logit_q90_minus_q10",
  "AM_spearman"
), function(ep) {
  well_stats[, .(
    endpoint = ep,
    n_wells = .N,
    n_cells = sum(n_cells),
    well_median = median(get(ep), na.rm = TRUE),
    well_mean = mean(get(ep), na.rm = TRUE),
    well_q10 = qv(get(ep), 0.10),
    well_q90 = qv(get(ep), 0.90),
    retention_min = min(retention, na.rm = TRUE),
    baseline_reference_n_wells_min = min(baseline_reference_n_wells, na.rm = TRUE),
    baseline_reference_is_singleton = any(baseline_reference_is_singleton %in% TRUE, na.rm = TRUE)
  ), by = .(analysis_id, blind_compound_id, window_label_blinded, dose_uM, background_id,
            matched_baseline_condition_id, local_reference_condition_id)]
}))
safe_fwrite(landscape, file.path(PUB, "05_named_window_dose_landscape.csv"))

# Heterogeneity and within-well coupling -------------------------------------

hetero_metrics <- data.table(
  metric = c("A_level_MAD", "A_level_IQR", "A_level_q90_minus_q10",
             "M_level_MAD", "M_level_IQR", "M_level_q90_minus_q10",
             "M_level_logit_q90_minus_q10")
)

hetero_rows <- list()
for (aid in inventory_public$analysis_id) {
  win <- inventory_public[analysis_id == aid]
  wdt <- well_stats[analysis_id == aid]
  for (met in hetero_metrics$metric) {
    fit <- fit_endpoint(wdt, met)
    dose_summary <- wdt[, .(metric_median = median(get(met), na.rm = TRUE),
                            metric_min = min(get(met), na.rm = TRUE),
                            metric_max = max(get(met), na.rm = TRUE)),
                        by = .(dose_uM, plate_id)]
    bydose <- wdt[, .(dose_median = median(get(met), na.rm = TRUE)), by = dose_uM][order(dose_uM)]
    interior_peak <- FALSE
    if (nrow(bydose) >= 3L) {
      mx <- which.max(bydose$dose_median)
      interior_peak <- mx > 1L && mx < nrow(bydose) &&
        bydose$dose_median[mx] > max(bydose$dose_median[c(1L, nrow(bydose))], na.rm = TRUE)
    }
    mean_col <- if (startsWith(met, "A_")) "A_level_median" else "M_level_median"
    mv_cor <- suppressWarnings(safe_cor(wdt[[mean_col]], wdt[[met]], "spearman"))
    pattern <- if (!nrow(wdt)) {
      "not_evaluable"
    } else if (!response_flag(fit$t)) {
      "no_nominal_spread_slope"
    } else if (fit$b > 0) {
      "spread_increases_with_dose"
    } else {
      "spread_decreases_with_dose"
    }
    survival_flag <- any(wdt$flag_low_retention %in% TRUE | wdt$baseline_reference_is_singleton %in% TRUE, na.rm = TRUE)
    hetero_rows[[length(hetero_rows) + 1L]] <- data.table(
      analysis_id = aid,
      blind_compound_id = win$blind_compound_id,
      window_label_blinded = win$window_label_blinded,
      metric = met,
      dose_low = if (nrow(wdt)) min(wdt$dose_uM) else NA_real_,
      dose_mid = if (nrow(wdt)) median(sort(unique(wdt$dose_uM))) else NA_real_,
      dose_high_or_max = if (nrow(wdt)) max(wdt$dose_uM) else NA_real_,
      heterogeneity_metric = met,
      heterogeneity_by_dose_and_plate = paste(sprintf("%s/%s:%s[%s,%s]",
                                                      dose_summary$dose_uM, dose_summary$plate_id,
                                                      fmt_num(dose_summary$metric_median),
                                                      fmt_num(dose_summary$metric_min),
                                                      fmt_num(dose_summary$metric_max)),
                                              collapse = ";"),
      heterogeneity_pattern = pattern,
      transition_peak_supported = interior_peak,
      plate_consistency = fit$plate_consistency,
      mean_variance_coupling_flag = is.finite(mv_cor) && abs(mv_cor) >= 0.70,
      survival_flag = survival_flag,
      baseline_reference_n_wells = suppressWarnings(min(wdt$baseline_reference_n_wells, na.rm = TRUE)),
      baseline_reference_is_singleton = any(wdt$baseline_reference_is_singleton %in% TRUE, na.rm = TRUE),
      slope = fit$b,
      slope_t = fit$t,
      conclusion_sentence = if (!nrow(wdt)) {
        "No selected blinded wells were available for this requested window."
      } else if (response_flag(fit$t)) {
        sprintf("%s shows a %s; this is a well-level summary of single-cell spread, not treatment-level precision from cells.",
                met, pattern)
      } else {
        sprintf("%s does not show a nominal dose-ordered spread slope in this requested window.", met)
      }
    )
  }
}
hetero <- rbindlist(hetero_rows, fill = TRUE)
safe_fwrite(hetero, file.path(PUB, "heterogeneity_transition_conclusions.csv"))
copy_public_alias(file.path(PUB, "heterogeneity_transition_conclusions.csv"),
                  file.path(PUB, "07_heterogeneity_transition_conclusions.csv"))

within_rows <- lapply(inventory_public$analysis_id, function(aid) {
  win <- inventory_public[analysis_id == aid]
  wdt <- well_stats[analysis_id == aid]
  assoc <- fit_association_slope(wdt)
  med_s <- median(wdt$AM_spearman, na.rm = TRUE)
  med_p <- median(wdt$AM_pearson, na.rm = TRUE)
  sign_agree <- mean(sign(wdt$AM_spearman[is.finite(wdt$AM_spearman)]) == sign(med_s))
  assoc_class <- if (!nrow(wdt)) {
    "not_interpretable_due_to_QC"
  } else if (!is.finite(med_s) || abs(med_s) < 0.10) {
    "no_within_well_A_M_association"
  } else if (abs(med_s) < 0.25) {
    "weak_within_well_A_M_association"
  } else {
    "moderate_within_well_A_M_association"
  }
  data.table(
    analysis_id = aid,
    blind_compound_id = win$blind_compound_id,
    window_label_blinded = win$window_label_blinded,
    actual_doses_used = win$actual_doses_used,
    n_wells = nrow(wdt),
    n_cells = sum(wdt$n_cells),
    median_pearson = med_p,
    median_spearman = med_s,
    spearman_iqr = iqr1(wdt$AM_spearman),
    n_wells_abs_spearman_ge_0_10 = sum(abs(wdt$AM_spearman) >= 0.10, na.rm = TRUE),
    n_wells_abs_spearman_ge_0_25 = sum(abs(wdt$AM_spearman) >= 0.25, na.rm = TRUE),
    spearman_sign_agreement = sign_agree,
    spearman_dose_slope = assoc$b,
    spearman_dose_t = assoc$t,
    association_strengthens_with_dose = response_flag(assoc$t),
    association_class = assoc_class,
    baseline_reference_n_wells = suppressWarnings(min(wdt$baseline_reference_n_wells, na.rm = TRUE)),
    baseline_reference_is_singleton = any(wdt$baseline_reference_is_singleton %in% TRUE, na.rm = TRUE),
    conclusion_sentence = sprintf(
      "%s; within-well A-M association is computed inside each well and is interpreted as correlation, not dose-response coupling.",
      assoc_class
    )
  )
})
within <- rbindlist(within_rows, fill = TRUE)
safe_fwrite(within, file.path(PUB, "within_well_single_cell_coupling.csv"))
copy_public_alias(file.path(PUB, "within_well_single_cell_coupling.csv"),
                  file.path(PUB, "08_within_well_single_cell_coupling.csv"))

# Local slope ratios ---------------------------------------------------------

endpoint_pairs <- data.table(
  endpoint_family = c(
    "level_to_level", "level_to_level",
    "heterogeneity_to_heterogeneity", "heterogeneity_to_heterogeneity",
    "heterogeneity_to_heterogeneity", "heterogeneity_to_heterogeneity",
    "heterogeneity_to_heterogeneity", "heterogeneity_to_heterogeneity",
    "level_to_heterogeneity", "level_to_heterogeneity",
    "tail_quantile_coupling", "tail_quantile_coupling"
  ),
  A_endpoint = c(
    "A_level_median", "A_level_mean",
    "A_level_MAD", "A_level_IQR", "A_level_q90_minus_q10",
    "A_within_cell_variance_median", "A_within_cell_MAD_median",
    "A_level_q90_minus_q10",
    "A_level_median", "A_level_MAD",
    "A_level_q90", "A_level_q10"
  ),
  M_endpoint = c(
    "M_level_median", "M_level_mean",
    "M_level_MAD", "M_level_IQR", "M_level_q90_minus_q10",
    "M_within_cell_variance_median", "M_within_cell_MAD_median",
    "M_level_logit_q90_minus_q10",
    "M_level_MAD", "M_level_median",
    "M_level_q90", "M_level_q10"
  )
)
endpoint_pairs[, single_cell_driven := endpoint_family != "level_to_level"]

ratio_rows <- list()
for (aid in inventory_public$analysis_id) {
  win <- inventory_public[analysis_id == aid]
  wdt <- well_stats[analysis_id == aid]
  for (j in seq_len(nrow(endpoint_pairs))) {
    rr <- fit_pair(wdt, endpoint_pairs[j])
    rr[, `:=`(analysis_id = aid,
              blind_compound_id = win$blind_compound_id,
              window_label_blinded = win$window_label_blinded)]
    setcolorder(rr, c("analysis_id", "blind_compound_id", "window_label_blinded",
                      setdiff(names(rr), c("analysis_id", "blind_compound_id", "window_label_blinded"))))
    ratio_rows[[length(ratio_rows) + 1L]] <- rr
  }
}
ratios <- rbindlist(ratio_rows, fill = TRUE)
safe_fwrite(ratios, file.path(PUB, "local_slope_ratios_by_endpoint_family.csv"))
copy_public_alias(file.path(PUB, "local_slope_ratios_by_endpoint_family.csv"),
                  file.path(PUB, "09_local_slope_ratios_by_endpoint_family.csv"))

# Classification and conclusion tables --------------------------------------

hetero_by_window <- hetero[, .(
  heterogeneity_metric_count = .N,
  heterogeneity_nominal_count = sum(grepl("^spread_", heterogeneity_pattern)),
  A_heterogeneity_nominal_count = sum(grepl("^spread_", heterogeneity_pattern) & grepl("^A_", metric)),
  M_heterogeneity_nominal_count = sum(grepl("^spread_", heterogeneity_pattern) & grepl("^M_", metric)),
  heterogeneity_peak_count = sum(transition_peak_supported %in% TRUE),
  strongest_heterogeneity_metric = metric[which.max(abs(slope_t))],
  strongest_heterogeneity_t = suppressWarnings(max(abs(slope_t), na.rm = TRUE)),
  any_singleton_reference = any(baseline_reference_is_singleton %in% TRUE, na.rm = TRUE),
  any_survival_flag = any(survival_flag %in% TRUE, na.rm = TRUE)
), by = analysis_id]
hetero_by_window[!is.finite(strongest_heterogeneity_t), strongest_heterogeneity_t := NA_real_]

central <- ratios[endpoint_family == "level_to_level" & A_endpoint == "A_level_median" & M_endpoint == "M_level_median"]
best_ratio <- ratios[order(match(endpoint_family, c("level_to_level", "heterogeneity_to_heterogeneity",
                                                    "level_to_heterogeneity", "tail_quantile_coupling")),
                           -ratio_reportable, -abs(tA) - abs(tM)),
                     .SD[1], by = analysis_id]
within_small <- within[, .(analysis_id, within_well_coupling_summary = association_class,
                           within_median_spearman = median_spearman)]

class_rows <- lapply(inventory_public$analysis_id, function(aid) {
  inv <- inventory_public[analysis_id == aid]
  ce <- central[analysis_id == aid]
  br <- best_ratio[analysis_id == aid]
  he <- hetero_by_window[analysis_id == aid]
  wi <- within_small[analysis_id == aid]
  included <- isTRUE(inv$included_in_named_window_screen)
  Aresp <- nrow(ce) && response_flag(ce$tA)
  Mresp <- nrow(ce) && response_flag(ce$tM)
  both <- Aresp && Mresp
  same <- both && sign(ce$bA) == sign(ce$bM)
  ratio_ok <- nrow(ce) && isTRUE(ce$ratio_reportable)
  hetero_nom <- nrow(he) && he$heterogeneity_nominal_count > 0L
  hetero_co <- nrow(he) && he$A_heterogeneity_nominal_count > 0L && he$M_heterogeneity_nominal_count > 0L
  within_assoc <- nrow(wi) && wi$within_well_coupling_summary != "no_within_well_A_M_association"
  pattern <- if (!included) {
    "indeterminate"
  } else if (ratio_ok) {
    if (same) "coordinated_same_direction" else "coordinated_opposite_direction"
  } else if (both) {
    if (same) "coordinated_same_direction_ratio_withheld" else "coordinated_opposite_direction_ratio_withheld"
  } else if (Aresp) {
    "A_dominant"
  } else if (Mresp) {
    "M_dominant"
  } else if (hetero_nom) {
    "heterogeneity_without_level_coupling"
  } else if (within_assoc) {
    "simple_correlation_only"
  } else {
    "no_response_detected"
  }
  highest <- if (!included) {
    "not interpretable due to missing requested window data"
  } else if (ratio_ok) {
    "replicated, approximately proportional local dose-response coupling"
  } else if (both) {
    "dose-associated co-response"
  } else if (hetero_nom) {
    if (hetero_co) "single-cell distributional co-response" else "single-cell distributional response"
  } else if (within_assoc) {
    "within-well single-cell correlation"
  } else if (Aresp || Mresp) {
    "single-metric dose response"
  } else {
    "no replicated coordinated response detected"
  }
  data.table(
    analysis_id = aid,
    blind_compound_id = inv$blind_compound_id,
    window_label_blinded = inv$window_label_blinded,
    response_pattern_class = pattern,
    highest_allowed_conclusion = highest,
    central_A_response = if (nrow(ce)) feature_word(ce$bA, ce$tA) else "not estimable",
    central_M_response = if (nrow(ce)) feature_word(ce$bM, ce$tM) else "not estimable",
    central_ratio_reportable = ratio_ok,
    best_endpoint_family = if (nrow(br)) br$endpoint_family else "",
    best_A_endpoint = if (nrow(br)) br$A_endpoint else "",
    best_M_endpoint = if (nrow(br)) br$M_endpoint else "",
    best_ratio_reportable = if (nrow(br)) br$ratio_reportable else FALSE,
    best_ratio_withheld_reason = if (nrow(br)) br$ratio_withheld_reason else "",
    heterogeneity_nominal_count = if (nrow(he)) he$heterogeneity_nominal_count else NA_integer_,
    strongest_heterogeneity_metric = if (nrow(he)) he$strongest_heterogeneity_metric else "",
    within_well_coupling_summary = if (nrow(wi)) wi$within_well_coupling_summary else "not_interpretable_due_to_QC"
  )
})
classification <- rbindlist(class_rows, fill = TRUE)
safe_fwrite(classification, file.path(PUB, "10_response_pattern_classification.csv"))

single_cell_rows <- lapply(inventory_public$analysis_id, function(aid) {
  inv <- inventory_public[analysis_id == aid]
  cl <- classification[analysis_id == aid]
  he <- hetero_by_window[analysis_id == aid]
  wi <- within_small[analysis_id == aid]
  ce <- central[analysis_id == aid]
  included <- isTRUE(inv$included_in_named_window_screen)
  hetero_nom <- nrow(he) && he$heterogeneity_nominal_count > 0L
  hetero_co <- nrow(he) && he$A_heterogeneity_nominal_count > 0L && he$M_heterogeneity_nominal_count > 0L
  hetero_peak <- nrow(he) && he$heterogeneity_peak_count > 0L
  within_assoc <- nrow(wi) && wi$within_well_coupling_summary != "no_within_well_A_M_association"
  level_both <- nrow(ce) && response_flag(ce$tA) && response_flag(ce$tM)
  qc_indet <- !included || (nrow(ce) && !ce$retention_qc)
  added_class <- if (qc_indet) {
    "indeterminate_due_to_QC"
  } else if (hetero_co && !level_both) {
    "heterogeneity_coupling_without_level_coupling"
  } else if (hetero_nom && (hetero_peak || !level_both)) {
    "heterogeneity_reveals_transition"
  } else if (hetero_nom && grepl("q90|logit", he$strongest_heterogeneity_metric)) {
    "distribution_shape_reveals_subpopulation"
  } else if (within_assoc && !level_both) {
    "within_well_coupling_reveals_cell_state_link"
  } else if (level_both && !within_assoc && !hetero_nom) {
    "level_coupling_without_cell_coupling"
  } else {
    "no_added_value_detected"
  }
  changed <- added_class %in% c("heterogeneity_coupling_without_level_coupling",
                                "heterogeneity_reveals_transition",
                                "distribution_shape_reveals_subpopulation",
                                "within_well_coupling_reveals_cell_state_link",
                                "indeterminate_due_to_QC")
  data.table(
    analysis_id = aid,
    blind_compound_id = inv$blind_compound_id,
    window_label_blinded = inv$window_label_blinded,
    dose_range = inv$actual_doses_used,
    whole_well_level_result = sprintf("A: %s; M: %s", cl$central_A_response, cl$central_M_response),
    single_cell_heterogeneity_result = if (hetero_nom) {
      sprintf("%d spread endpoint(s) show nominal dose-ordered behavior (A=%d, M=%d); strongest=%s",
              he$heterogeneity_nominal_count, he$A_heterogeneity_nominal_count,
              he$M_heterogeneity_nominal_count, he$strongest_heterogeneity_metric)
    } else {
      "no nominal single-cell spread endpoint"
    },
    within_well_coupling_result = if (nrow(wi)) wi$within_well_coupling_summary else "not_interpretable_due_to_QC",
    distribution_shape_result = if (hetero_nom) {
      "MAD, IQR, q90-q10 and bounded-morphology logit spread were evaluated as well-level endpoints"
    } else {
      "distributional spread endpoints did not add a nominal dose-ordered signal"
    },
    did_single_cell_change_conclusion = changed,
    single_cell_added_value_class = added_class,
    highest_supported_conclusion = cl$highest_allowed_conclusion,
    manager_sentence = sprintf("%s: single-cell features are treated as within-well distribution summaries; cells are not treatment replicates.",
                               cl$highest_allowed_conclusion)
  )
})
single_added <- rbindlist(single_cell_rows, fill = TRUE)
safe_fwrite(single_added, file.path(PUB, "single_cell_added_value_conclusions.csv"))

all_rows <- lapply(inventory_public$analysis_id, function(aid) {
  inv <- inventory_public[analysis_id == aid]
  ce <- central[analysis_id == aid]
  br <- best_ratio[analysis_id == aid]
  cl <- classification[analysis_id == aid]
  sa <- single_added[analysis_id == aid]
  wi <- within[analysis_id == aid]
  he <- hetero_by_window[analysis_id == aid]
  included <- isTRUE(inv$included_in_named_window_screen)
  both <- nrow(ce) && response_flag(ce$tA) && response_flag(ce$tM)
  same_or_opp <- if (both) ifelse(sign(ce$bA) == sign(ce$bM), "same mathematical direction",
                                  "opposite mathematical direction") else "not applicable"
  withheld <- paste_reasons(inv$not_included_reason,
                            if (nrow(ce) && !ce$ratio_reportable) ce$ratio_withheld_reason else "")
  sentence <- if (!included) {
    sprintf("%s was retained as a requested blinded row but could not be analyzed because %s.",
            inv$window_label_blinded, inv$not_included_reason)
  } else if (nrow(ce) && ce$ratio_reportable) {
    sprintf("%s / %s shows replicated, approximately proportional local dose-response coupling over the requested blinded window; A and M have %s. This is a descriptive response-pattern nomination, not causal mediation.",
            inv$window_label_blinded, inv$blind_compound_id, same_or_opp)
  } else if (both) {
    sprintf("%s / %s shows coordinated local dose response with %s, but the proportional local slope ratio is withheld because %s.",
            inv$window_label_blinded, inv$blind_compound_id, same_or_opp, ce$ratio_withheld_reason)
  } else {
    sprintf("%s / %s has highest supported conclusion: %s. This does not establish causal mediation.",
            inv$window_label_blinded, inv$blind_compound_id, cl$highest_allowed_conclusion)
  }
  data.table(
    analysis_id = aid,
    blind_compound_id = inv$blind_compound_id,
    window_label_blinded = inv$window_label_blinded,
    requested_dose_range = sprintf("%s to %s", inv$requested_dose_min_uM, inv$requested_dose_max_uM),
    actual_doses_used = inv$actual_doses_used,
    included_in_analysis = included,
    exclusion_or_withheld_reason = withheld,
    n_dose_levels = inv$n_dose_levels_used,
    n_wells = inv$n_wells_used,
    n_plates = inv$n_plates_used,
    background_id = inv$background_id,
    baseline_used = inv$matched_baseline_condition_id,
    baseline_reference_n_wells = if (nrow(ce)) ce$baseline_reference_n_wells else NA_integer_,
    baseline_reference_is_singleton = if (nrow(ce)) ce$baseline_reference_is_singleton else NA,
    retention_reference_n_wells = suppressWarnings(min(well_stats[analysis_id == aid]$retention_reference_n_wells, na.rm = TRUE)),
    retention_reference_is_singleton = any(well_stats[analysis_id == aid]$retention_reference_is_singleton %in% TRUE, na.rm = TRUE),
    A_level_response_summary = if (nrow(ce)) feature_word(ce$bA, ce$tA) else "not estimable",
    M_level_response_summary = if (nrow(ce)) feature_word(ce$bM, ce$tM) else "not estimable",
    heterogeneity_response_summary = if (nrow(he) && he$heterogeneity_nominal_count > 0L)
      sprintf("%d nominal spread endpoint(s) (A=%d, M=%d); strongest=%s",
              he$heterogeneity_nominal_count, he$A_heterogeneity_nominal_count,
              he$M_heterogeneity_nominal_count, he$strongest_heterogeneity_metric)
    else "no nominal spread endpoint",
    within_well_coupling_summary = if (nrow(wi)) wi$association_class else "not_interpretable_due_to_QC",
    best_endpoint_family = if (nrow(br)) br$endpoint_family else "",
    best_A_endpoint = if (nrow(br)) br$A_endpoint else "",
    best_M_endpoint = if (nrow(br)) br$M_endpoint else "",
    A_slope = if (nrow(ce)) ce$bA else NA_real_,
    M_slope = if (nrow(ce)) ce$bM else NA_real_,
    slope_ratio = if (nrow(ce)) ce$ratio_bM_over_bA else NA_real_,
    ratio_direction = "M_endpoint_per_A_endpoint",
    fieller_low = if (nrow(ce)) ce$fieller_low else NA_real_,
    fieller_high = if (nrow(ce)) ce$fieller_high else NA_real_,
    ratio_reportable = if (nrow(ce)) ce$ratio_reportable else FALSE,
    plate_consistency = if (nrow(ce)) ce$plate_consistency else FALSE,
    retention_qc = if (nrow(ce)) ce$retention_qc else FALSE,
    saturation_qc = if (nrow(ce)) ce$saturation_qc else FALSE,
    one_slope_adequacy = if (nrow(ce)) ce$one_slope_adequacy else FALSE,
    single_cell_added_value_class = sa$single_cell_added_value_class,
    response_pattern_class = cl$response_pattern_class,
    highest_allowed_conclusion = cl$highest_allowed_conclusion,
    manager_sentence = sentence
  )
})
all_conclusions <- rbindlist(all_rows, fill = TRUE)
safe_fwrite(all_conclusions, file.path(PUB, "all_compound_conclusions.csv"))

# Blinded markdown summary ----------------------------------------------------

reportable <- all_conclusions[ratio_reportable == TRUE]
included_n <- sum(inventory_public$included_in_named_window_screen)
summary_table <- all_conclusions[, sprintf("| %s | %s | %s | %s | %s | %s |",
                                           window_label_blinded, blind_compound_id,
                                           actual_doses_used,
                                           ifelse(ratio_reportable, "yes", "no"),
                                           single_cell_added_value_class,
                                           highest_allowed_conclusion)]
summary_lines <- c(
  "# Blinded Named-Window Single-Cell Summary",
  "",
  sprintf("Generated by `scripts/blinded_named_window/01_analyze_single_cell_named_windows.R` with seed `%d`.", SEED),
  "",
  "This is a public blinded analysis layer built from the frozen blinded cell table. A private selector maps requested names to existing blinded IDs, but public outputs contain only blinded compound, condition, plate, well, background and window identifiers.",
  "",
  sprintf("All %d of %d requested named windows were retained in the public inventory. The optional `morph_anchor` side analysis was not used to decide inclusion or classification here.", included_n, nrow(inventory_public)),
  "",
  "## Conclusion Hierarchy",
  "",
  "The hierarchy used here is: within-well correlation < coordinated dose response < proportional local coupling < causal mediation. Causal mediation is not assignable in this dataset.",
  "",
  "The highest allowed conclusion is replicated, approximately proportional local dose-response coupling. Treatment-level conclusions use wells and plates; single cells contribute within-well distribution summaries, not treatment-level replication.",
  "",
  "## Window Conclusions",
  "",
  "| Window | Compound | Doses Used | Ratio Reportable | Single-Cell Added Value | Highest Supported Conclusion |",
  "|---|---:|---:|---:|---|---|",
  summary_table,
  "",
  "## Reportable Proportional Local Coupling",
  "",
  if (nrow(reportable)) {
    paste(sprintf("- `%s` / `%s`: %s", reportable$window_label_blinded,
                  reportable$blind_compound_id,
                  reportable$highest_allowed_conclusion), collapse = "\n")
  } else {
    "No requested window passed all gates for a reportable proportional local slope ratio."
  },
  "",
  "## What Single-Cell Data Added Beyond Well-Level Summaries",
  "",
  paste(sprintf("- `%s`: %s", single_added$window_label_blinded,
                single_added$single_cell_added_value_class), collapse = "\n"),
  "",
  "Single-cell endpoints evaluated here include MAD, IQR, q90-q10, bounded-morphology logit-scale spread, and within-well A-M association. These endpoints are summarized per well before any dose-response conclusion is made.",
  "",
  "## QC Limitations",
  "",
  "Baseline-reference singleton and retention flags are propagated into the conclusion tables. Singleton matched baselines are not automatic exclusions, but they mean baseline-relative and retention-relative quantities have no within-plate baseline replication for those wells.",
  "",
  "Broad or multi-dose windows are evaluated for one-slope adequacy. When one-slope adequacy, plate consistency, retention, saturation/floor, leave-one-plate, or Fieller gates fail, local slope ratios are withheld even when A and M both show dose-ordered changes.",
  "",
  "## Interpretation Boundary",
  "",
  "These are descriptive response-pattern nominations. They do not establish causal direction, causal mediation, or a biological interpretation of the mathematical ATeam reporter-signal sign."
)
safe_write_lines(summary_lines, file.path(PUB, "BLINDED_NAMED_WINDOW_SUMMARY.md"))

# Run metadata and hashes -----------------------------------------------------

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
  "10_response_pattern_classification.csv"
)
hashes <- data.table(
  file = public_files[file.exists(file.path(PUB, public_files))]
)
hashes[, sha256 := vapply(file.path(PUB, file), sha256_of, character(1))]
safe_fwrite(hashes, file.path(PUB, "output_hashes.csv"))

run_log <- c(
  "BLINDED NAMED-WINDOW SINGLE-CELL RUN",
  "root=configured_project_root",
  "public_output=results/blinded_named_window_single_cell",
  "private_output=configured_private_companion_outside_public_tree",
  sprintf("cell_rows=%d", nrow(ct)),
  sprintf("unique_composite_cell_keys=%d", uniqueN(ct[, .(well_id, cell_id)])),
  sprintf("wells=%d", uniqueN(ct$well_id)),
  sprintf("plates=%d", uniqueN(ct$plate_id)),
  sprintf("conditions=%d", uniqueN(ct$blind_condition_id)),
  sprintf("requested_windows=%d", nrow(inventory_public)),
  sprintf("included_windows=%d", included_n),
  sprintf("reportable_central_ratios=%d", nrow(reportable)),
  "morph_anchor_not_used_for_primary_inclusion=TRUE"
)
safe_write_lines(run_log, file.path(PUB, "RUN_LOG.txt"))
session_file <- file.path(PUB, "sessionInfo.txt")
safe_write_lines(sub("[[:space:]]+$", "", capture.output(sessionInfo())), session_file)

cat(sprintf("Named-window single-cell analysis complete: %d requested windows, %d included, %d reportable central ratios\n",
            nrow(inventory_public), included_n, nrow(reportable)))

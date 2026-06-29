#!/usr/bin/env Rscript
# _common_morph_anchor.R
# Shared module for the MORPHOLOGY-ANCHORED structure-function proof-of-principle analysis.
# This is a SEPARATE, POST-UNBLINDED, TARGETED analysis -- NOT the blinded primary discovery pipeline.
#
# Scientific posture (enforced throughout):
#   * Direction is anchored by the PREDECLARED external intervention class (morphology anchors),
#     NOT inferred from regression. We report morphology-anchored CO-RESPONSE and descriptive
#     mediation-like ATTENUATION, never causal mediation.
#   * Treatment is assigned at the WELL level; cells are subsamples. All treatment-level models use
#     well-level summaries (one well per dose per plate -> the 3 plates are the only replication).
#   * The ATeam (A) reporter sign is NEVER given a biological meaning (no energetic, ATP-level, or
#     directional-correctness interpretation). A positive bA/bM ratio = same mathematical slope sign only.
#
# Inputs are the CLEAN blinded artifacts under results/blinded/. The private decode key is used ONLY
# inside resolve_anchor_panel() (the trusted mapping step) to map predeclared compound names ->
# blind_compound_id; everything downstream operates on blinded ids + anonymous Anchor_NNN labels.

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

# ----------------------------------------------------------------------------- paths
cli_value <- function(prefix) {
  cli <- commandArgs(TRUE)
  hit <- cli[grepl(paste0("^", prefix), cli)]
  if (length(hit)) sub(paste0("^", prefix), "", hit[1]) else NA_character_
}

resolve_path <- function(cli_prefix, env_name, default, mustWork = FALSE) {
  cli <- cli_value(cli_prefix)
  if (!is.na(cli) && nzchar(cli)) return(normalizePath(cli, mustWork = mustWork))
  env <- Sys.getenv(env_name, unset = NA_character_)
  if (!is.na(env) && nzchar(env)) return(normalizePath(env, mustWork = mustWork))
  normalizePath(default, mustWork = mustWork)
}

resolve_root <- function() {
  rt <- cli_value("--root=")   # --root= takes precedence (advertised in usage)
  if (!is.na(rt) && nzchar(rt)) return(normalizePath(rt, mustWork = TRUE))
  env <- Sys.getenv("ATPMM_ROOT", unset = NA_character_)
  if (!is.na(env) && nzchar(env)) return(normalizePath(env, mustWork = TRUE))
  args <- commandArgs(FALSE); fa <- args[grepl("^--file=", args)]
  if (length(fa)) return(normalizePath(file.path(dirname(sub("^--file=", "", fa[1])), "..", ".."), mustWork = TRUE))
  normalizePath(getwd(), mustWork = TRUE)
}
ROOT     <- resolve_root()
BLINDED  <- file.path(ROOT, "results", "blinded")
OUTDIR   <- resolve_path("--output-dir=", "ATPMM_MORPH_OUTPUT_DIR",
                         file.path(ROOT, "results", "morph_anchor"), mustWork = FALSE)
FIGDIR   <- file.path(OUTDIR, "figures")
PRIVDIR  <- resolve_path("--private-dir=", "ATPMM_MORPH_PRIVATE_DIR",
                         file.path(ROOT, ".atpmm_private", "morph_anchor"), mustWork = FALSE)
CONFIG   <- resolve_path("--anchor-config=", "ATPMM_MORPH_CONFIG",
                         file.path(ROOT, "config", "morphology_anchor_panel.csv"), mustWork = FALSE)
KEYDIR   <- resolve_path("--keydir=", "ATPMM_KEYDIR", file.path(ROOT, ".atpmm_private", "keys"), mustWork = FALSE)

is_inside <- function(path, root) {
  p <- normalizePath(path, mustWork = FALSE)
  r <- normalizePath(root, mustWork = FALSE)
  p == r || startsWith(paste0(p, .Platform$file.sep), paste0(r, .Platform$file.sep))
}
if (is_inside(PRIVDIR, OUTDIR)) {
  stop("ATPMM_MORPH_PRIVATE_DIR/--private-dir must not be inside the public morph-anchor output directory", call. = FALSE)
}
for (d in c(OUTDIR, FIGDIR, PRIVDIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
OUTDIR <- normalizePath(OUTDIR, mustWork = TRUE)
FIGDIR <- normalizePath(FIGDIR, mustWork = TRUE)
PRIVDIR <- normalizePath(PRIVDIR, mustWork = TRUE)

guard_write_path <- function(path, root, label = "output") {
  root <- normalizePath(root, mustWork = TRUE)
  parent <- dirname(path)
  dir.create(parent, showWarnings = FALSE, recursive = TRUE)
  parent_norm <- normalizePath(parent, mustWork = TRUE)
  if (!(parent_norm == root || startsWith(paste0(parent_norm, .Platform$file.sep), paste0(root, .Platform$file.sep)))) {
    stop(sprintf("Refusing to write %s outside configured %s root: %s", path, label, root), call. = FALSE)
  }
  file.path(parent_norm, basename(path))
}
out_path <- function(...) file.path(OUTDIR, ...)
fig_path <- function(...) file.path(FIGDIR, ...)
priv_path <- function(...) file.path(PRIVDIR, ...)
safe_fwrite <- function(x, path, private = FALSE, ...) {
  fwrite(x, guard_write_path(path, if (private) PRIVDIR else OUTDIR, if (private) "private" else "public"), ...)
}
safe_saveRDS <- function(x, path) saveRDS(x, guard_write_path(path, PRIVDIR, "private"))
safe_write_lines <- function(x, path, private = FALSE, ...) {
  writeLines(x, guard_write_path(path, if (private) PRIVDIR else OUTDIR, if (private) "private" else "public"), ...)
}
safe_ggsave <- function(path, plot, ...) {
  suppressWarnings(suppressMessages(ggsave(guard_write_path(path, OUTDIR, "public"), plot, ...)))
}

PUB_METRICS  <- file.path(BLINDED, "03_well_level_metrics.csv")
PUB_FLAGS    <- file.path(BLINDED, "03_well_survival_flags.csv")
PUB_MANIFEST <- file.path(BLINDED, "01_blinded_condition_manifest.csv")
PUB_CELLS    <- file.path(BLINDED, "02_cell_table.rds")
KEY_COMPOUNDS<- file.path(KEYDIR, "01_unblinding_key_compounds.csv")

# ----------------------------------------------------------------------------- locked constants
# Mirror scripts/blinded/_common_public.R so this targeted analysis uses the SAME prespecified scales.
SEED               <- 20260625L
RETENTION_MIN      <- 0.60
MIN_CELLS_PER_WELL <- 50L
M_ANCHOR_GATE_T    <- 3.2          # |tM| denominator-stability gate (== DENOM_GATE_T). NOT a confirmatory p-value.
                                   # Consistent with (stronger than) the Fieller denominator condition |tM|>qt(.975,df)
                                   # for df>=3 (qt(.975,3)=3.18, qt(.975,5)=2.57); here df is 5 (full) / 3 (LOPO).
                                   # Reportability is additionally protected by requiring a bounded Fieller interval.
ATEAM_SAT_CEIL     <- 2.9
ATEAM_SAT_FLOOR    <- 0.30
DEADBAND_EPS       <- 0.25         # |std change| below DEADBAND_EPS*scale treated as zero (sign deadband)
EFFECT_FLOOR       <- 1.0          # |platemed_std M change| to call a transition (base_sd units)
STABLE_EPS         <- 1.0          # flank stability ceiling (base_sd units)
SEP_MIN            <- 0.5          # prominence separation from flanks (base_sd units)
CONCORD_MIN_PLATES <- 2L
DESC_CHANGE_MIN    <- 1.0          # |std end-to-end change| (base_sd units) to call a descriptive response "detected"
ATTEN_BA_MIN_T     <- 2.0          # |tA_total| floor below which attenuation_fraction is "not interpretable"

PRIMARY_A <- "A_level"            # Median of pixel values in ATeam Subcellular
PRIMARY_M <- "M_level"            # Median of eccentricity in Morph Subcellular

# ----------------------------------------------------------------------------- small utils
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
squish <- function(x) trimws(gsub("[[:space:]]+", " ", x))
# (a name-hashing helper was removed: publishing any hash of a real compound name is a guess-and-confirm
#  de-anonymization oracle. Real identities live only in the git-ignored private decode map.)

log_lines <- new.env(parent = emptyenv()); log_lines$v <- character(0)
mlog <- function(...) { line <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...))
  cat(line, "\n"); log_lines$v <- c(log_lines$v, line) }

# ----------------------------------------------------------------------------- trusted mapping step
# Reads config panel + private decode key; returns one row per anchor compound with blind_compound_id,
# anchor_id (A01..), public_anchor_label (Anchor_001..). REAL NAMES stay in $raw_compound (private).
resolve_anchor_panel <- function() {
  assert_file(CONFIG, "predeclared morphology-anchor panel (config/morphology_anchor_panel.csv)")
  panel <- fread(CONFIG, colClasses = "character")
  req <- c("anchor_compound_name_or_raw_id","anchor_class","anchor_subclass",
           "expected_direct_target_description","include_in_primary_anchor_panel",
           "include_in_sensitivity_panel","evidence_source","locked_by","locked_at","notes")
  miss <- setdiff(req, names(panel))
  if (length(miss)) stop(sprintf("anchor panel missing required columns: %s", paste(miss, collapse = ", ")), call. = FALSE)
  allowed_class <- c("morphology_anchor","function_anchor","neutral_or_negative_control","exclude")
  bad_cls <- setdiff(unique(panel$anchor_class), allowed_class)
  if (length(bad_cls)) stop(sprintf("anchor_class has illegal value(s): %s", paste(bad_cls, collapse = ", ")), call. = FALSE)
  panel[, include_in_primary_anchor_panel := toupper(trimws(include_in_primary_anchor_panel)) %in% c("TRUE","T","YES","1")]
  panel[, include_in_sensitivity_panel    := toupper(trimws(include_in_sensitivity_panel))    %in% c("TRUE","T","YES","1")]

  assert_file(KEY_COMPOUNDS, "private compound decode key (trusted mapping step)")
  key <- fread(KEY_COMPOUNDS, colClasses = "character")
  key[, nm := squish(real_compound)]
  panel[, nm := squish(anchor_compound_name_or_raw_id)]
  m <- merge(panel, key[, .(nm, blind_compound_id)], by = "nm", all.x = TRUE, sort = FALSE)
  m[, raw_compound := anchor_compound_name_or_raw_id]
  # stable anchor_id / public label ordering: class first (morphology anchors first), then by the ALREADY-BLINDED
  # blind_compound_id -- NOT by raw_compound. Ordering by the real name would make the public A0N order an
  # alphabetical-name de-anonymization oracle if the candidate panel is known; the blind_compound_id order is
  # decorrelated from real names (assigned by the upstream blinding) and never appears in public outputs.
  cls_ord <- c(morphology_anchor = 1L, function_anchor = 2L, neutral_or_negative_control = 3L, exclude = 4L)
  m[, ord := cls_ord[anchor_class] * 1000L + frank(blind_compound_id, ties.method = "dense", na.last = TRUE)]
  setorder(m, ord)
  m[, anchor_id := sprintf("A%02d", .I)]
  m[, public_anchor_label := sprintf("Anchor_%03d", .I)]
  m[, nm := NULL][, ord := NULL]
  m[]
}

# ----------------------------------------------------------------------------- input loaders
assert_file <- function(p, what) if (!file.exists(p)) stop(sprintf("MISSING input: %s\n  expected at: %s", what, p), call. = FALSE)

load_well_metrics <- function() {
  assert_file(PUB_METRICS, "well-level metrics (results/blinded/03_well_level_metrics.csv)")
  fread(PUB_METRICS)
}
load_flags <- function() { assert_file(PUB_FLAGS, "well survival flags"); fread(PUB_FLAGS) }
load_manifest <- function() { assert_file(PUB_MANIFEST, "blinded condition manifest"); fread(PUB_MANIFEST) }

# Wide per-well table for the two primary features: one row per well with A_level_* and M_level_* + provenance.
build_well_wide <- function(met, flg) {
  keep_feats <- c(PRIMARY_A, PRIMARY_M)
  base_cols <- c("well_id","blind_compound_id","blind_condition_id","plate_id","dose_uM","solvent_regime",
                 "is_combination","analysis_role","eligible_for_dose_axis","eligible_for_slope_ratio",
                 "baseline_reference_n_wells","baseline_reference_is_singleton","n_cells_well")
  long <- met[feature %in% keep_feats]
  wide <- dcast(long, well_id + blind_compound_id + blind_condition_id + plate_id + dose_uM + solvent_regime +
                  is_combination + analysis_role + eligible_for_dose_axis + eligible_for_slope_ratio +
                  baseline_reference_n_wells + baseline_reference_is_singleton + n_cells_well ~ feature,
                value.var = c("median","mean","sd","mad"))
  # rename to A_level_median etc.
  setnames(wide,
           c("median_A_level","mean_A_level","sd_A_level","mad_A_level",
             "median_M_level","mean_M_level","sd_M_level","mad_M_level"),
           c("A_level_median","A_level_mean","A_level_sd","A_level_MAD",
             "M_level_median","M_level_mean","M_level_sd","M_level_MAD"))
  # provenance from flags
  fcols <- c("well_id","matched_baseline_condition_id","retention","flag_low_retention",
             "frac_A_ceiling","frac_A_floor","flag_ateam_ceiling_accum","flag_ateam_floor_accum",
             "within_regime_dose_rank")
  fcols <- intersect(fcols, names(flg))
  man_rank <- NULL
  wide <- merge(wide, unique(flg[, ..fcols]), by = "well_id", all.x = TRUE)
  wide[]
}

# within_regime_dose_rank (canonical) joined from manifest
attach_dose_rank <- function(wide, man) {
  rk <- unique(man[, .(well_id, within_regime_dose_rank)])
  if ("within_regime_dose_rank" %in% names(wide)) wide[, within_regime_dose_rank := NULL]
  merge(wide, rk, by = "well_id", all.x = TRUE)
}

# ----------------------------------------------------------------------------- reference scale (base_sd)
# Per (solvent_regime, feature, plate) reference SD = median across-cell SD of the matched baseline condition's
# wells. This is the documented standardization scale (mirrors scripts/blinded/05_nominate_transitions.R).
build_base_sd <- function(met, flg) {
  reg2base <- unique(flg[eligible_for_dose_axis == TRUE, .(solvent_regime, matched_baseline_condition_id)])
  base_sd <- met[feature %in% c(PRIMARY_A, PRIMARY_M) & blind_condition_id %in% reg2base$matched_baseline_condition_id,
                 .(base_sd = median(sd, na.rm = TRUE)),
                 by = .(matched_baseline_condition_id = blind_condition_id, feature, plate_id)]
  out <- merge(reg2base, base_sd, by = "matched_baseline_condition_id", allow.cartesian = TRUE)
  out[!is.finite(base_sd) | base_sd <= 0, base_sd := NA_real_]
  out[, .(solvent_regime, feature, plate_id, base_sd, baseline_condition = matched_baseline_condition_id)]
}

# ----------------------------------------------------------------------------- statistics
# Well-level OLS of ycol ~ x (+ plate if >1 plate). Returns slope on x, its SE/t/df, residuals, and the model.
fit_lin <- function(d, ycol, xcol = "logdose") {
  d <- d[is.finite(get(ycol)) & is.finite(get(xcol))]
  out <- list(b = NA_real_, se = NA_real_, t = NA_real_, df = NA_integer_, p = NA_real_,
              resid = NULL, n = nrow(d), fit = NULL, npar = NA_integer_)
  if (nrow(d) < 3 || uniqueN(d[[xcol]]) < 2) return(out)
  multiplate <- uniqueN(d$plate_id) > 1
  form <- if (multiplate) reformulate(c(xcol, "plate_id"), ycol) else reformulate(xcol, ycol)
  fit <- tryCatch(lm(form, data = d), error = function(e) NULL)
  if (is.null(fit)) return(out)
  s <- coef(summary(fit))
  if (!(xcol %in% rownames(s))) return(out)
  out$b <- s[xcol, "Estimate"]; out$se <- s[xcol, "Std. Error"]; out$t <- s[xcol, "t value"]
  out$df <- df.residual(fit); out$p <- s[xcol, "Pr(>|t|)"]; out$resid <- residuals(fit)
  out$fit <- fit; out$npar <- length(coef(fit)); out
}

# Cov(b_num, b_den) for two responses regressed on the SAME well-level design (SUR / shared-design exact):
# Cov = cor(resid_num, resid_den) * se_num * se_den. Valid because both slopes share X.
shared_cov <- function(fn, fd) {
  if (is.null(fn$resid) || is.null(fd$resid) || length(fn$resid) != length(fd$resid) || length(fn$resid) < 3)
    return(NA_real_)
  re <- suppressWarnings(cor(fn$resid, fd$resid))
  if (!is.finite(re)) return(NA_real_)
  re <- max(-1, min(1, re)); re * fn$se * fd$se
}

# Fieller CI for R = num/den (here num = bA, den = bM). Returns list(lo, hi, type).
#   type = "bounded" | "unbounded" (weak denominator -> M_anchor_strength_gate effectively fails) | "na".
fieller_ratio <- function(b_num, b_den, se_num, se_den, cov_nd, df, level = 0.95) {
  if (any(!is.finite(c(b_num, b_den, se_num, se_den, cov_nd, df))) || df < 1)
    return(list(lo = NA_real_, hi = NA_real_, type = "na"))
  z <- qt(1 - (1 - level) / 2, df)
  v_nn <- se_num^2; v_dd <- se_den^2; v_nd <- cov_nd
  denom <- b_den^2 - z^2 * v_dd
  if (denom <= 0) return(list(lo = -Inf, hi = Inf, type = "unbounded"))   # weak denominator -> unbounded set
  ctr  <- b_num * b_den - z^2 * v_nd
  disc <- ctr^2 - denom * (b_num^2 - z^2 * v_nn)
  # denom>0 but disc<0 -> the Fieller confidence SET IS EMPTY (not unbounded). Label it correctly; it is
  # non-reportable either way (the reportability gate requires type=="bounded").
  if (disc < 0) return(list(lo = NA_real_, hi = NA_real_, type = "empty"))
  list(lo = (ctr - sqrt(disc)) / denom, hi = (ctr + sqrt(disc)) / denom, type = "bounded")
}

# Lack-of-fit: does categorical dose (+plate) explain significantly more than a single log-dose slope (+plate)?
# With 3 doses this is a 1-extra-df F test. Returns p (large p => one log-dose slope adequate).
lack_of_fit_p <- function(d, ycol) {
  d <- d[is.finite(get(ycol)) & is.finite(logdose)]
  if (nrow(d) < 5 || uniqueN(d$dose_uM) < 3) return(NA_real_)
  d <- copy(d); d[, dose_cat := factor(dose_uM)]
  multiplate <- uniqueN(d$plate_id) > 1
  f_lin <- if (multiplate) reformulate(c("logdose","plate_id"), ycol) else reformulate("logdose", ycol)
  f_cat <- if (multiplate) reformulate(c("dose_cat","plate_id"), ycol) else reformulate("dose_cat", ycol)
  m1 <- tryCatch(lm(f_lin, d), error = function(e) NULL)
  m2 <- tryCatch(lm(f_cat, d), error = function(e) NULL)
  if (is.null(m1) || is.null(m2)) return(NA_real_)
  if (df.residual(m2) < 1 || df.residual(m1) <= df.residual(m2)) return(NA_real_)
  a <- tryCatch(anova(m1, m2), error = function(e) NULL)
  if (is.null(a) || !"Pr(>F)" %in% names(a)) return(NA_real_)
  a[["Pr(>F)"]][2]
}

# VIF of logdose in the ACTUAL adjusted design A ~ logdose + M + plate: regress logdose on M + plate (the
# same fixed effects present in the fitted model) so the collinearity diagnostic reflects the real design,
# not a plate-ignoring marginal correlation. 3-dose windows can be near-collinear after partialling plate.
collinearity_dose_M <- function(d, mcol = "M_level_median") {
  d <- d[is.finite(get(mcol)) & is.finite(logdose)]
  if (nrow(d) < 4 || uniqueN(d$logdose) < 2 || uniqueN(d[[mcol]]) < 2) return(NA_real_)
  rhs <- if (uniqueN(d$plate_id) > 1) c(mcol, "plate_id") else mcol
  fit <- tryCatch(lm(reformulate(rhs, "logdose"), data = d), error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  r2 <- suppressWarnings(summary(fit)$r.squared)
  if (!is.finite(r2) || r2 >= 1) return(Inf)
  1 / (1 - r2)   # VIF for logdose given M + plate
}

# robust sign with deadband relative to scale
sign_db <- function(x, scale, eps = DEADBAND_EPS) {
  s <- ifelse(abs(x) < eps * scale, 0L, as.integer(sign(x)))
  s
}

mad_scale <- function(v) { s <- mad(v, na.rm = TRUE); if (!is.finite(s) || s == 0) 1 else s }

ggsave_quiet <- function(path, plot, ...) safe_ggsave(path, plot, ...)

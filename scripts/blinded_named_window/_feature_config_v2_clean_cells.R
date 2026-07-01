# _feature_config_v2_clean_cells.R
# ---------------------------------------------------------------------------
# Central config for the v2 CLEAN-CELLS rebuild of the blinded named-window
# single-cell ATeam(A) x morphology(M) co-response analysis.
#
# This is a NEW, self-contained feature profile. It NEVER edits the v1 config
# (scripts/blinded_named_window/_config.R) and NEVER writes into the frozen v1
# deliverable (results/blinded_named_window_single_cell/). Public v2 outputs are
# blinded (Compound_NN / Window_NNN / Plate_NN); real names are reused from the
# EXISTING v1 decode keys ONLY to keep Compound_NN labels consistent for the
# v2<->v1 comparison, and appear only in the gitignored internal package.
#
# Scientific posture is UNCHANGED from v1: descriptive coupling / co-response,
# NOT causal mediation. Real names are labels only and must never change any
# threshold, window, gate, classification, or interpretation.
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({ library(data.table) })

PROFILE_NAME <- "v2_clean_cells_winsorized_mean_variance_entropy"
SEED <- 20260624L            # same seed family as v1 (blinding is reused, not re-permuted)

# ---- root / path resolution (honors --root= / ATPMM_ROOT, else infer) -------
.v2_arg <- function(key) {
  a <- commandArgs(FALSE); pat <- paste0("^--", key, "=")
  hit <- a[grepl(pat, a)]; if (length(hit)) sub(pat, "", hit[[length(hit)]]) else NA_character_
}
.v2_script_dir <- function() {
  a <- commandArgs(FALSE); hit <- a[grepl("^--file=", a)]
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[[length(hit)]]), mustWork = TRUE)) else getwd()
}
resolve_root_v2 <- function() {
  cli <- .v2_arg("root"); if (!is.na(cli) && nzchar(cli)) return(normalizePath(cli, mustWork = TRUE))
  env <- Sys.getenv("ATPMM_ROOT", unset = ""); if (nzchar(env)) return(normalizePath(env, mustWork = TRUE))
  normalizePath(file.path(.v2_script_dir(), "..", ".."), mustWork = TRUE)
}
ROOT <- resolve_root_v2()

# ---- INPUT SOURCE OF TRUTH: /opt/.../MetaData (do NOT use /mnt/data) --------
METADATA_DIR <- file.path(ROOT, "MetaData")
# Resolve v2 files robustly (filenames contain no spaces on disk but quote anyway).
.v2_candidates <- list.files(METADATA_DIR, pattern = "chronic.*v2", full.names = TRUE)
INPUT_WELL_FILE     <- file.path(METADATA_DIR, "chronic_v2.csv")            # per-well / per-field metadata
INPUT_OBJECT_FILE   <- file.path(METADATA_DIR, "chronic_v2_objects.csv")   # per-object / per-cell features
INPUT_CATEGORY_FILE <- file.path(METADATA_DIR, "chronic_v2_categories.csv")# category-index decode (validation)
stopifnot(file.exists(INPUT_WELL_FILE), file.exists(INPUT_OBJECT_FILE), file.exists(INPUT_CATEGORY_FILE))

# ---- output roots -----------------------------------------------------------
PUB  <- file.path(ROOT, "results", "blinded_named_window_single_cell_v2_clean_cells")   # blinded, name-free
PRIV <- file.path(ROOT, ".atpmm_private", "blinded_named_window_single_cell_v2_clean_cells")
FIG  <- file.path(PUB, "figures")
INTERNAL_UNBLINDED <- file.path(PUB, "internal_unblinded_review_package")               # gitignored real-name labels
V1_PUB <- file.path(ROOT, "results", "blinded_named_window_single_cell")                # v1 frozen reference (READ-ONLY)
for (d in c(PUB, PRIV, FIG)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ---- reused v1 decode keys (real<->blind); read ONLY in the trusted steps ----
KEYDIR      <- file.path(ROOT, ".atpmm_private", "keys")
KEY_COMPOUNDS  <- file.path(KEYDIR, "01_unblinding_key_compounds.csv")   # blind_compound_id <-> real_compound
KEY_PLATES     <- file.path(KEYDIR, "01_unblinding_key_plates.csv")      # plate_id <-> plate_code/plate_label(DST#)
KEY_CONDITIONS <- file.path(KEYDIR, "01_unblinding_key_conditions.csv")  # blind_condition_id <-> position_name + roles
KEY_WELLS      <- file.path(KEYDIR, "01_unblinding_key_wells.csv")       # surrogate_well_id <-> real_well_id(row_id)

# ===========================================================================
# PER-CELL FEATURE COLUMN MAP  (internal_name -> exact raw column in objects)
# All 12 verified present verbatim in chronic_v2_objects.csv (34-col per-cell).
# Level endpoints use Winsorized mean P1-P99 (per cell); dispersion uses Variance.
# ===========================================================================
CELL_FEATURE_MAP <- c(
  A_level                     = "Winsorized mean P1-P99 of pixel values in ATeam Subcellular",
  A_within_cell_variance      = "Variance of pixel values in ATeam Subcellular",
  M_ecc_level                 = "Winsorized mean P1-P99 of eccentricity in Morph Subcellular",
  M_ecc_within_cell_variance  = "Variance of eccentricity in Morph Subcellular",
  M_fiber_length_level        = "Winsorized mean P1-P99 of fiber length in Morph Subcellular",
  M_fiber_length_within_cell_variance = "Variance of fiber length in Morph Subcellular",
  M_ln_area_level             = "Winsorized mean P1-P99 of ln(area) in Morph Subcellular",
  M_ln_area_within_cell_variance = "Variance of ln(area) in Morph Subcellular",
  M_thickness_entropy_level   = "Winsorized mean P1-P99 of Segments measuring Normalized share entropy (of pixel intensities) of pixel values in Intramitochondrial Thickness Intracellular",
  M_thickness_entropy_variance = "Variance of Segments measuring Normalized share entropy (of pixel intensities) of pixel values in Intramitochondrial Thickness Intracellular",
  cell_ecc                    = "Each of eccentricity in Cells",
  cell_area                   = "Each of area in Cells"
)
# bounded [0,1] features -> logit-scale spread is meaningful
ECC_BOUNDED <- c("M_ecc_level")

# ===========================================================================
# ENTROPY RULE (HARD GUARD). The intramitochondrial-thickness entropy endpoint
# works with mean / Winsorized mean, NOT median. Entropy median / MAD may appear
# ONLY in raw-column validation/provenance, never in a primary endpoint map,
# primary conclusion table, primary figure title/caption, or manager sentence.
# ===========================================================================
ENTROPY_FORBIDDEN_RAW <- c(
  "Median of Segments measuring Normalized share entropy (of pixel intensities) of pixel values in Intramitochondrial Thickness Intracellular",
  "MAD of Segments measuring Normalized share entropy (of pixel intensities) of pixel values in Intramitochondrial Thickness Intracellular"
)
ENTROPY_FORBIDDEN_TOKENS <- c("entropy_median", "entropy_mad",
                              "median of segments measuring normalized share entropy",
                              "mad of segments measuring normalized share entropy")
# Scan a table/character vector for forbidden entropy median/MAD tokens in PRIMARY artifacts.
assert_no_entropy_median_mad <- function(x, ctx) {
  hay <- tolower(paste(c(if (is.data.frame(x)) names(x), unlist(x, use.names = FALSE)), collapse = " \n "))
  hit <- ENTROPY_FORBIDDEN_TOKENS[vapply(ENTROPY_FORBIDDEN_TOKENS,
                                         function(t) grepl(t, hay, fixed = TRUE), logical(1))]
  if (length(hit)) stop(sprintf("ENTROPY-RULE VIOLATION in %s: forbidden entropy median/MAD token(s): %s",
                                ctx, paste(hit, collapse = "; ")), call. = FALSE)
  invisible(TRUE)
}

# ===========================================================================
# LOCKED THRESHOLDS -- IDENTICAL to v1 (scripts/blinded/_common.R + _config.R).
# The strict v2 primary run does NOT relax any of these.
# ===========================================================================
RETENTION_MIN         <- 0.60
MIN_CELLS_PER_WELL    <- 50L
DENOM_GATE_T          <- 3.2
RSTUDENT_MAX          <- 3
ALPHA                 <- 0.05
ATEAM_CEIL            <- 2.9      # reporter saturation ceiling (mathematical; applied to per-cell A_level)
ATEAM_FLOOR           <- 0.30
ACCUM_TAU             <- 0.05     # ceiling/floor accumulation fraction gate
LOGIT_EPS             <- 1e-4     # eccentricity logit clip
ENTROPY_CLIP_EPS      <- 1e-6     # bounded-entropy logit clip (spec Section 5)
PLATE_OUTLIER_K       <- 3.5
PLATE_OUTLIER_MINWELLS<- 6L
WINSOR_LO             <- 0.01     # across-cell Winsorized mean P1-P99 (well-level aggregation)
WINSOR_HI             <- 0.99

# ---- Winsorized mean P1-P99 (across a vector; used for well-level aggregation) ----
winsor_mean <- function(x, lo = WINSOR_LO, hi = WINSOR_HI) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  ql <- as.numeric(quantile(x, lo, names = FALSE, type = 7))
  qh <- as.numeric(quantile(x, hi, names = FALSE, type = 7))
  mean(pmin(pmax(x, ql), qh))
}

# ===========================================================================
# REQUESTED NAMED WINDOWS -- CONSOLIDATED v2 set (paper-consistent, 13 windows; BLINDED ids only).
# Kept/added: Compound_018 / Compound_015 / Compound_011 keep their sub-range window(s) AND gain a
# full-range window; Compound_017 gets full range AND a high window (3-10); Compound_016 / Compound_002 /
# Compound_009 full range. Compound_014 / Compound_022 / Compound_012 dropped vs the prior v2 set.
# (Real identities live only in the gitignored decode key. Compound_017's full range has no 0.09 dose,
#  reported not silently dropped.)
# ===========================================================================
WINDOWS <- data.table(
  regime_tag = c("low_range","high_range","full_range",
                 "low_range","mid_range","full_range",
                 "high3_range","full_range",
                 "full_range",
                 "full_range","high3_range",
                 "full_range",
                 "full_range"),
  blind_compound_id = c("Compound_018","Compound_018","Compound_018",
                        "Compound_015","Compound_015","Compound_015",
                        "Compound_011","Compound_011",
                        "Compound_009",
                        "Compound_017","Compound_017",
                        "Compound_016",
                        "Compound_002"),
  selector = c("range","range","full",
               "range","range","full",
               "range","full",
               "full",
               "full","range",
               "full",
               "full"),
  dose_min = c(0.3, 1.5, 0.0,
               0.15, 1.0, 0.0,
               3.0, 0.0,
               0.0,
               0.0, 3.0,
               0.0,
               0.0),
  dose_max = c(1.0, 10.0, Inf,
               1.0, 3.0, Inf,
               10.0, Inf,
               Inf,
               Inf, 10.0,
               Inf,
               Inf),
  role = c("primary","primary","primary",
           "primary","primary","primary",
           "primary","primary",
           "primary",
           "primary","sensitivity",
           "primary",
           "primary"))
WINDOWS[, analysis_id := sprintf("NW%03d", .I)]
WINDOWS[, window_label_blinded := sprintf("Window_%03d", .I)]

# ===========================================================================
# ENDPOINT FAMILIES (spec Section 6). Each maps to WELL-SUMMARY columns built in
# v2_02_build_well_summary.R. Primary + entropy families are strict-gated; the
# fiber/ln_area families are optional/secondary.
# ===========================================================================
ENDPOINT_FAMILIES <- data.table(
  endpoint_family = c(
    "A_winsor_mean_to_M_ecc_winsor_mean",              # PRIMARY level
    "A_variance_to_M_ecc_variance",                    # PRIMARY within-cell variance/dispersion
    "A_winsor_mean_to_thickness_entropy_winsor_mean",  # NEW entropy family (primary interpretability)
    "A_winsor_mean_to_thickness_entropy_logit_winsor_mean", # entropy bounded sensitivity
    "A_winsor_mean_to_M_fiber_length_winsor_mean",     # optional morphology
    "A_winsor_mean_to_M_ln_area_winsor_mean",          # optional morphology
    "A_variance_to_M_fiber_length_variance",           # optional
    "A_variance_to_M_ln_area_variance"),               # optional
  A_endpoint = c(
    "A_level_well_winsor_mean",
    "A_within_cell_variance_well_winsor_mean",
    "A_level_well_winsor_mean",
    "A_level_well_winsor_mean",
    "A_level_well_winsor_mean",
    "A_level_well_winsor_mean",
    "A_within_cell_variance_well_winsor_mean",
    "A_within_cell_variance_well_winsor_mean"),
  M_endpoint = c(
    "M_ecc_level_well_winsor_mean",
    "M_ecc_within_cell_variance_well_winsor_mean",
    "M_thickness_entropy_level_well_winsor_mean",
    "M_thickness_entropy_logit_well_winsor_mean",
    "M_fiber_length_level_well_winsor_mean",
    "M_ln_area_level_well_winsor_mean",
    "M_fiber_length_within_cell_variance_well_winsor_mean",
    "M_ln_area_within_cell_variance_well_winsor_mean"),
  tier = c("primary","primary","primary","sensitivity","optional","optional","optional","optional"))

# The single "central" family that drives the L0-L4 evidence ladder (analogous to
# v1's level_to_level A_level_median/M_level_median), now on the winsor-mean level.
CENTRAL_FAMILY <- "A_winsor_mean_to_M_ecc_winsor_mean"

# ===========================================================================
# PUBLIC LEAK DENY LIST (real names must never reach a public v2 artifact).
# Static curated blocklist (verbatim from v1 _config.R): all 24 decode-key
# compounds + structural raw tokens. deny_scan_named() runs before every public
# write. Generic chem words excluded to avoid false positives (e.g. "baseline").
# ===========================================================================
PUBLIC_DENY <- c(
  "positionname","barcode","dst","dst1","dst2","dst3","dmso","oligomycin","oligo",
  "ampk","asp4132","betulinic","cil56","cl097","coh-sr4","cohsr4","chelerythrine","dihydrorotenone","rotenone",
  "doxazosin","fccp","ibrutinib","ivermectin","ketoconazole","lp-pla2","pla2-in","masitinib","mic-100","pyridaben",
  "r162","tw-37","ua-100","vbit","vbit-4","visomitin")
# HARD raw-identifier column-name rejection (type-independent). These columns re-join a blinded
# table straight back to the raw well file (chronic_v2.csv) and must NEVER appear in a public
# artifact, even as INTEGER columns whose values the token-scan skips (row_id is the key example).
# This is the defense-in-depth backstop the review flagged as missing.
RAW_ID_COLNAMES <- c("row_id", "well label", "base name", "position name", "barcode", "folder name", "dataset_key")
assert_no_raw_id_columns <- function(x, ctx) {
  bad <- names(x)[tolower(trimws(names(x))) %in% RAW_ID_COLNAMES]
  if (length(bad)) stop(sprintf("PUBLIC LEAK in %s: raw-identifier column(s): %s", ctx, paste(bad, collapse = ", ")), call. = FALSE)
  invisible(TRUE)
}
deny_scan_named <- function(x, ctx) {
  assert_no_raw_id_columns(x, ctx)
  # Efficient for very large tables: scan column NAMES + the UNIQUE values of
  # character/factor columns only (numeric feature columns cannot carry a name).
  parts <- names(x)
  if (is.data.frame(x)) {
    chr <- names(x)[vapply(x, function(c) is.character(c) || is.factor(c), logical(1))]
    for (cc in chr) parts <- c(parts, unique(as.character(x[[cc]])))
  } else {
    parts <- c(parts, unique(as.character(unlist(x, use.names = FALSE))))
  }
  hay <- tolower(paste(parts, collapse = " "))
  hit <- PUBLIC_DENY[vapply(PUBLIC_DENY, function(t) grepl(t, hay, fixed = TRUE), logical(1))]
  if (length(hit)) stop(sprintf("PUBLIC LEAK in %s: %s", ctx, paste(hit, collapse = ", ")), call. = FALSE)
  invisible(TRUE)
}

# ---- safe public write: firewall (never touch v1 tree) + deny-scan ----------
.norm <- function(p) normalizePath(p, winslash = "/", mustWork = FALSE)
.inside <- function(p, r) { p <- .norm(p); r <- .norm(r); identical(p, r) || startsWith(p, paste0(r, "/")) }
assert_write_path_v2 <- function(path) {
  np <- .norm(path)
  if (.inside(np, .norm(V1_PUB)))
    stop(sprintf("FIREWALL: refusing to write into the v1 frozen deliverable: %s", path), call. = FALSE)
  if (!.inside(np, PUB) && !.inside(np, PRIV))
    stop(sprintf("Refusing to write outside configured v2 output/private roots: %s", path), call. = FALSE)
  invisible(TRUE)
}
is_public_v2 <- function(path) .inside(path, PUB) && !.inside(path, INTERNAL_UNBLINDED)
safe_fwrite_v2 <- function(x, path) {
  assert_write_path_v2(path)
  if (is_public_v2(path)) deny_scan_named(x, basename(path))
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  fwrite(x, path)
}
safe_write_lines_v2 <- function(lines, path) {
  assert_write_path_v2(path)
  if (is_public_v2(path)) deny_scan_named(data.table(line = lines), basename(path))
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  writeLines(lines, path)
}
# RDS writes into the public tree must clear the SAME firewall + deny-scan as CSV/text writes
# (the review flagged raw saveRDS as bypassing both). For public paths this also runs the
# raw-identifier column-name rejection, so a blinded .rds can never silently carry row_id etc.
safe_saveRDS_v2 <- function(object, path, ...) {
  assert_write_path_v2(path)
  if (is_public_v2(path) && is.data.frame(object)) deny_scan_named(object, basename(path))
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  saveRDS(object, path, ...)
}

# expected dims (from provenance check)
EXPECT_WELLS <- 720L; EXPECT_PLATES <- 3L; EXPECT_CONDITIONS <- 218L

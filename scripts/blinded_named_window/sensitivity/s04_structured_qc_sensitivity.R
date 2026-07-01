#!/usr/bin/env Rscript
# s04_structured_qc_sensitivity.R
#
# TASKS 5-6: STRUCTURED QC-THRESHOLD RELAXATION LADDER + sensitivity labels.
#
# This script does NOT re-fit anything. It READS the refreshed 900-config factorial
# grid produced by s01_qc_threshold_sensitivity.R (qc_threshold_sensitivity.csv,
# 10 windows x 900 configs) and PROJECTS it onto five NAMED ORDINAL relaxation
# levels (0 strict .. 4 unsafe). Each level is an explicit five-gate threshold
# tuple that already exists as a row of the grid for every window, so the levels
# are a documented re-indexing of the grid -- no thresholds are invented here.
#
# The five levels are nested (superset relaxation): each level loosens a superset
# of the gates loosened by the previous level. We ASSERT (i) every (window x level)
# tuple is present exactly once in the grid, (ii) level 0 reproduces the
# authoritative strict package (NW002/NW003 evidence_level 3; all other windows 2;
# 0 reportable; 0 windows at Level 4), (iii) each per-gate pass flag and
# reportability are monotone non-decreasing along the ladder, and (iv) the level-0
# recomputed coupling_class equals the published coupling_class.
#
# LANGUAGE: descriptive co-response vocabulary only. "Level 4 needs large/unsafe
# relaxation" means "no robust proportional local coupling", NOT "no effect".
# Multi-regime / leave-one-plate / unbounded-Fieller blockers are STRUCTURAL (not
# relaxable QC dials); windows carrying them can never reach Level 4 (reportable).
#
# Inputs  (READ-ONLY): sensitivity/qc_threshold_sensitivity.csv  (refreshed s01 grid)
#                      conclusions_with_coupling_class.csv         (published anchor)
# Outputs (sensitivity/): qc_relaxation_levels.csv, sensitivity_labels.csv,
#                         relaxation_level_definitions.csv
# All outputs are BLINDED (Compound_NN / Window_NNN) and pass deny_scan_named().

suppressPackageStartupMessages(library(data.table))

args0 <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)[1]
SDIR <- if (!is.na(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)) else getwd()
ROOT <- normalizePath(file.path(SDIR, "..", "..", ".."), mustWork = TRUE)
Sys.setenv(ATPMM_ROOT = ROOT)
source(file.path(SDIR, "..", "_config.R"))   # RETENTION_MIN, DENOM_GATE_T, ALPHA, WINDOWS, deny_scan_named, PUB

SENS <- file.path(PUB, "sensitivity")
dir.create(SENS, showWarnings = FALSE, recursive = TRUE)
STOP   <- function(...) stop(sprintf(...), call. = FALSE)
assert <- function(cond, ...) if (!isTRUE(cond)) STOP(...) else invisible(TRUE)

# ALPHA_RELAXED mirrors s01_qc_threshold_sensitivity.R: the relaxed one-slope
# lack-of-fit curvature threshold (a smaller alpha is EASIER to pass, i.e. more
# permissive than the strict ALPHA). warn_only / ignored bypass the lack-of-fit
# test entirely (alpha not applicable -> NA in the definitions table).
ALPHA_RELAXED <- 0.01
PLATE_TWO_THIRDS <- 2/3                               # primary plate sign-agreement floor

# anchor the strict numeric dials to the frozen _config.R constants
assert(isTRUE(all.equal(RETENTION_MIN, 0.60)), "RETENTION_MIN drifted from 0.60 (got %s)", RETENTION_MIN)
assert(isTRUE(all.equal(DENOM_GATE_T, 3.2)),   "DENOM_GATE_T drifted from 3.2 (got %s)",  DENOM_GATE_T)
assert(isTRUE(all.equal(ALPHA, 0.05)),         "ALPHA drifted from 0.05 (got %s)",        ALPHA)

# ---- inputs ----------------------------------------------------------------
grid_path <- file.path(SENS, "qc_threshold_sensitivity.csv")
pub_path  <- file.path(PUB,  "conclusions_with_coupling_class.csv")
for (p in c(grid_path, pub_path)) if (!file.exists(p)) STOP("Missing required input: %s", p)
grid <- fread(grid_path)
pub  <- fread(pub_path)[blind_window_id != "" & grepl("^Window_", blind_window_id),
                        .(blind_window_id,
                          published_evidence_level = as.integer(evidence_level_0_to_4),
                          published_coupling_class = coupling_class)]

# ---- the five NAMED ORDINAL relaxation levels (exact grid-label tuples) -----
# Each row is a five-gate setting that is guaranteed to be a row of the grid (the
# grid is the full CJ of these label sets). Numeric thresholds are derived from
# _config.R constants (level 0) and the documented ordinal relaxation schedule.
levels <- data.table(
  relaxation_level       = 0:4,
  relaxation_level_name  = c("strict", "mild", "moderate", "large", "unsafe"),
  retention_threshold    = c("primary(0.60)", "0.50", "0.40", "0.30", "none"),
  denominator_gate       = c("primary(|t|>=3.2)", "|t|>=2.5", "|t|>=2.0", "|t|>=1.5", "none"),
  one_slope_rule         = c("strict", "strict", "relaxed", "warn_only", "ignored"),
  plate_consistency_rule = c("two_thirds", "two_thirds", "two_thirds", "none", "none"),
  saturation_floor_rule  = c("primary", "primary", "relaxed", "relaxed", "ignored"))

gate_cols <- c("retention_threshold", "denominator_gate", "one_slope_rule",
               "plate_consistency_rule", "saturation_floor_rule")

# n_upstream_gates_relaxed = number of the five dials moved off their level-0
# (strict) setting at this level. Yields 0,2,4,5,5 -- monotone non-decreasing.
L0 <- unlist(levels[relaxation_level == 0, ..gate_cols])
levels[, n_upstream_gates_relaxed := apply(.SD, 1, function(r) sum(r != L0)), .SDcols = gate_cols]

# ---- project the grid onto the ladder -> LONG (window x level) --------------
m <- merge(grid, levels, by = gate_cols, all = FALSE)
assert(nrow(m) == nrow(levels) * uniqueN(grid$blind_window_id),
       "ladder projection produced %d rows; expected %d (each window x level must exist exactly once)",
       nrow(m), nrow(levels) * uniqueN(grid$blind_window_id))
assert(nrow(m[, .N, by = .(blind_window_id, relaxation_level)][N != 1L]) == 0L,
       "a (window,level) tuple matched the grid more than once")
setorder(m, blind_window_id, relaxation_level)

# ---- derive per-gate pass/fail from the grid's gates_failed token string ----
# gates_failed vocabulary (confirmed against the grid): denominator, one_slope,
# plate_consistency, retention, saturation (relaxable); fieller_unbounded,
# multi_regime_structural, leave_one_plate, n_dose<3 (structural).
has_tok <- function(s, tok) {
  vapply(strsplit(s, ";", fixed = TRUE), function(z) tok %in% trimws(z), logical(1))
}
m[, `:=`(
  A_resp_l            = as.logical(A_response_detected),
  M_resp_l            = as.logical(M_response_detected),
  retention_pass      = !has_tok(gates_failed, "retention"),
  denominator_pass    = !has_tok(gates_failed, "denominator"),
  one_slope_pass      = !has_tok(gates_failed, "one_slope"),
  plate_pass          = !has_tok(gates_failed, "plate_consistency"),
  saturation_pass     = !has_tok(gates_failed, "saturation"),
  fieller_bounded_l   = !has_tok(gates_failed, "fieller_unbounded"),
  single_regime_l     = !has_tok(gates_failed, "multi_regime_structural"),
  reportable_l        = as.logical(slope_ratio_reportable))]

# internal consistency: a reportable row must have NO failed gates
assert(nrow(m[reportable_l & nzchar(gates_failed)]) == 0L,
       "found reportable rows with non-empty gates_failed (grid inconsistency)")

# QC-limited = the retention/saturation/plate QC envelope fails. This is exactly
# the distinction the published package uses between 'indeterminate' (QC-limited)
# and the structural classes (decoupled / nonproportional co-response).
m[, qc_limited := !(retention_pass & saturation_pass & plate_pass)]

# ---- recompute coupling_class per level (strict decision logic) -------------
# Priority reproduces the published level-0 labels and extends coherently under
# relaxation:
#   reportable                         -> proportional_local_coupling   (Level 4)
#   QC-limited                         -> indeterminate                 (QC envelope fails)
#   both respond, ratio withheld       -> nonproportional_multi_regime  (coordinated co-response, no single ratio)
#   only M responds                    -> decoupled_M_only
#   only A responds                    -> decoupled_A_only
#   neither responds                   -> indeterminate
m[, coupling_class := fcase(
  reportable_l,            "proportional_local_coupling",
  qc_limited,              "indeterminate",
  A_resp_l & M_resp_l,     "nonproportional_multi_regime",
  M_resp_l & !A_resp_l,    "decoupled_M_only",
  A_resp_l & !M_resp_l,    "decoupled_A_only",
  default =                "indeterminate")]

# ---- ASSERTIONS ------------------------------------------------------------
# (1) level 0 reproduces the authoritative strict package
l0 <- m[relaxation_level == 0]
chk <- merge(l0[, .(blind_window_id, evidence_level, reportable_l, coupling_class)],
             pub, by = "blind_window_id")
assert(nrow(chk) == 10L, "expected 10 named windows after anchor join; got %d", nrow(chk))
assert(all(chk$evidence_level == chk$published_evidence_level),
       "level-0 evidence_level disagrees with published evidence_level_0_to_4")
assert(all(chk$coupling_class == chk$published_coupling_class),
       "level-0 recomputed coupling_class disagrees with published coupling_class:\n%s",
       paste(capture.output(print(chk[coupling_class != published_coupling_class])), collapse = "\n"))
assert(sum(l0$reportable_l) == 0L, "level 0 has %d reportable windows; expected 0", sum(l0$reportable_l))
assert(sum(l0$evidence_level == 4L) == 0L, "level 0 has windows at Level 4; expected 0")
assert(identical(sort(l0[evidence_level == 3L]$blind_window_id), c("Window_002", "Window_003")),
       "level-0 evidence_level-3 windows are not exactly {Window_002, Window_003}")

# (2) superset relaxation: per window, each per-gate pass flag and reportability
#     must be monotone non-decreasing along the ladder (once it passes it stays
#     passing). A_response / M_response are window-constant (sanity).
mono <- function(v) all(diff(as.integer(v)) >= 0)
pass_cols <- c("retention_pass", "denominator_pass", "one_slope_pass", "plate_pass",
               "saturation_pass", "fieller_bounded_l", "single_regime_l", "reportable_l")
for (wid in unique(m$blind_window_id)) {
  mw <- m[blind_window_id == wid][order(relaxation_level)]
  for (pc in pass_cols)
    assert(mono(mw[[pc]]), "non-monotone relaxation for %s in %s", pc, wid)
  assert(uniqueN(mw$A_resp_l) == 1L && uniqueN(mw$M_resp_l) == 1L,
         "A/M response detection varies across levels for %s (should be window-constant)", wid)
}
# (3) n_upstream_gates_relaxed schedule
assert(identical(levels$n_upstream_gates_relaxed, c(0L, 2L, 4L, 5L, 5L)),
       "n_upstream_gates_relaxed schedule != 0,2,4,5,5")

# ---- OUTPUT 1: qc_relaxation_levels.csv (LONG, window x level) --------------
yn <- function(b) fifelse(b, "yes", "no")
pf <- function(b) fifelse(b, "pass", "fail")
HAC_ORDER <- c("no_usable_response", "single_endpoint_response", "simple_association",
               "coordinated_dose_associated_co_response", "proportional_local_coupling")
qc_rel <- m[, .(
  blind_window_id, blind_compound_id,
  relaxation_level, relaxation_level_name,
  retention_threshold, denominator_gate, one_slope_rule,
  plate_consistency_rule, saturation_floor_rule,
  A_response          = pf(A_resp_l),
  M_response          = pf(M_resp_l),
  retention           = pf(retention_pass),
  denominator_strength = pf(denominator_pass),
  one_slope_adequacy  = pf(one_slope_pass),
  single_regime       = pf(single_regime_l),
  plate_consistency   = pf(plate_pass),
  saturation_floor    = pf(saturation_pass),
  fieller_bounded     = pf(fieller_bounded_l),
  ratio_reportable    = yn(reportable_l),
  highest_allowed_conclusion,
  coupling_class,
  n_upstream_gates_relaxed)]
setorder(qc_rel, blind_window_id, relaxation_level)

# ---- OUTPUT 2: sensitivity_labels.csv (one row per window) ------------------
lvl_name <- setNames(levels$relaxation_level_name, as.character(levels$relaxation_level))
nrel_at  <- setNames(levels$n_upstream_gates_relaxed, as.character(levels$relaxation_level))
lab <- m[, {
  l4   <- relaxation_level[reportable_l]               # levels at which Level 4 is reached
  minL4 <- if (length(l4)) min(l4) else NA_integer_
  maxev <- max(evidence_level)
  .(blind_compound_id = blind_compound_id[1],
    strict_evidence_level = evidence_level[relaxation_level == 0],
    strict_coupling_class = coupling_class[relaxation_level == 0],
    min_relaxation_level_for_Level4 = minL4,
    min_relaxation_level_name_for_Level4 = if (is.na(minL4)) NA_character_ else lvl_name[as.character(minL4)],
    strongest_conclusion_reached = HAC_ORDER[maxev + 1L],
    n_upstream_gates_relaxed_at_min_L4 = if (is.na(minL4)) NA_integer_ else as.integer(nrel_at[as.character(minL4)]),
    Level4_only_under_unsafe = !is.na(minL4) && minL4 == 4L)
}, by = blind_window_id]
lab[, sensitivity_label := fcase(
  !is.na(min_relaxation_level_for_Level4) & min_relaxation_level_for_Level4 == 0L, "strict_Level4",
  !is.na(min_relaxation_level_for_Level4) & min_relaxation_level_for_Level4 %in% c(1L, 2L), "near_threshold_reasonable",
  !is.na(min_relaxation_level_for_Level4) & min_relaxation_level_for_Level4 == 3L, "fragile_only_large_relaxation",
  !is.na(min_relaxation_level_for_Level4) & min_relaxation_level_for_Level4 == 4L, "unsafe_only",
  default = "no_Level4_even_relaxed")]
setorder(lab, blind_window_id)
setcolorder(lab, c("blind_window_id", "blind_compound_id", "strict_evidence_level",
                   "strict_coupling_class", "min_relaxation_level_for_Level4",
                   "min_relaxation_level_name_for_Level4", "strongest_conclusion_reached",
                   "n_upstream_gates_relaxed_at_min_L4", "Level4_only_under_unsafe",
                   "sensitivity_label"))

# ---- OUTPUT 3: relaxation_level_definitions.csv -----------------------------
defs <- data.table(
  relaxation_level             = levels$relaxation_level,
  relaxation_level_name        = levels$relaxation_level_name,
  retention_threshold_label    = levels$retention_threshold,
  retention_min_fraction       = c(RETENTION_MIN, 0.50, 0.40, 0.30, NA_real_),
  denominator_gate_label       = levels$denominator_gate,
  denominator_abs_t_cutoff     = c(DENOM_GATE_T, 2.5, 2.0, 1.5, NA_real_),
  one_slope_rule               = levels$one_slope_rule,
  one_slope_lack_of_fit_alpha  = c(ALPHA, ALPHA, ALPHA_RELAXED, NA_real_, NA_real_),
  plate_consistency_rule       = levels$plate_consistency_rule,
  plate_consistency_min_fraction = c(PLATE_TWO_THIRDS, PLATE_TWO_THIRDS, PLATE_TWO_THIRDS, NA_real_, NA_real_),
  saturation_floor_rule        = levels$saturation_floor_rule,
  saturation_floor_definition  = c(
    "ATeam ceiling/floor accumulation flag must be absent (primary)",
    "ATeam ceiling/floor accumulation flag must be absent (primary)",
    "max ATeam ceiling/floor fraction < 0.5 (relaxed)",
    "max ATeam ceiling/floor fraction < 0.5 (relaxed)",
    "saturation/floor gate ignored"),
  n_upstream_gates_relaxed     = levels$n_upstream_gates_relaxed,
  is_strict_primary            = levels$relaxation_level == 0L,
  source_constants             = c(
    "RETENTION_MIN=0.60; DENOM_GATE_T=3.2; ALPHA=0.05; plate=2/3 (_config.R frozen strict primary)",
    "retention 0.50; |t|>=2.5; ALPHA=0.05; plate=2/3; saturation primary",
    "retention 0.40; |t|>=2.0; ALPHA_RELAXED=0.01; plate=2/3; saturation relaxed",
    "retention 0.30; |t|>=1.5; one_slope warn_only (no lack-of-fit test); plate none; saturation relaxed",
    "all relaxable QC dials disabled (none/ignored); structural blockers still apply"),
  level_description            = c(
    "strict primary = frozen authoritative gate tuple; reproduces the published package",
    "mild = loosen retention + denominator strength only; one_slope/plate/saturation still strict",
    "moderate = loosen retention, denominator, one_slope (relaxed curvature), saturation (fraction)",
    "large = loosen retention, denominator, one_slope (warn-only), plate (none), saturation (fraction)",
    "unsafe = all relaxable QC gates off; reportability now limited ONLY by structural blockers"))

# ---- firewall: blinded public outputs only ---------------------------------
deny_scan_named(qc_rel, "qc_relaxation_levels.csv")
deny_scan_named(lab,    "sensitivity_labels.csv")
deny_scan_named(defs,   "relaxation_level_definitions.csv")

fwrite(qc_rel, file.path(SENS, "qc_relaxation_levels.csv"))
fwrite(lab,    file.path(SENS, "sensitivity_labels.csv"), na = "NA")
fwrite(defs,   file.path(SENS, "relaxation_level_definitions.csv"), na = "NA")

# ---- console summary -------------------------------------------------------
cat(sprintf("s04: ASSERTIONS PASSED. Level 0 reproduces strict package (NW002/NW003 evidence 3; others 2; 0 reportable; 0 at Level 4).\n"))
cat(sprintf("s04: qc_relaxation_levels.csv      -> %d rows (10 windows x 5 levels)\n", nrow(qc_rel)))
cat(sprintf("s04: sensitivity_labels.csv        -> %d rows (one per window)\n", nrow(lab)))
cat(sprintf("s04: relaxation_level_definitions.csv -> %d rows (one per level)\n", nrow(defs)))
cat("s04: deny_scan_named passed on all three outputs.\n\n")
cat("=== relaxation level definitions ===\n")
print(defs[, .(relaxation_level, relaxation_level_name, retention_min_fraction,
               denominator_abs_t_cutoff, one_slope_rule, one_slope_lack_of_fit_alpha,
               plate_consistency_rule, saturation_floor_rule, n_upstream_gates_relaxed)])
cat("\n=== sensitivity labels per window ===\n")
print(lab[, .(blind_window_id, blind_compound_id, strict_evidence_level, strict_coupling_class,
              min_relaxation_level_for_Level4, min_relaxation_level_name_for_Level4,
              strongest_conclusion_reached, n_upstream_gates_relaxed_at_min_L4,
              Level4_only_under_unsafe, sensitivity_label)])
cat("\n=== sensitivity_label tally ===\n")
print(lab[, .N, by = sensitivity_label][order(-N)])

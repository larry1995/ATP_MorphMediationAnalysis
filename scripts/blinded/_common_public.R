# _common_public.R - PUBLIC-SAFE shared module for the BLINDED ANALYSIS tier (Phases 04-13).
# The fresh blinded agent sources ONLY this module. It deliberately does NOT define the private key
# directory, the source-MetaData paths, the source readers, or any decoder. It can read only the public
# results/blinded/ artifacts and can write only under the public output root. This is the data firewall:
# Phases 04+ literally have no name for the key or the source data.

suppressPackageStartupMessages({ library(data.table) })

PIPE_SEED <- 20260624L

# ---- path resolution (public output only; no KEYDIR, no META) ----
script_dir_from_phase <- function() {
  if (exists(".phase_script_dir", envir = .GlobalEnv, inherits = FALSE))
    return(normalizePath(get(".phase_script_dir", envir = .GlobalEnv), mustWork = TRUE))
  args <- commandArgs(FALSE); file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  stop("Cannot resolve phase script directory; source _common_public.R from a phase script prelude", call. = FALSE)
}
SCRIPT_DIR   <- script_dir_from_phase()
DEFAULT_ROOT <- normalizePath(file.path(SCRIPT_DIR, "..", ".."), mustWork = TRUE)
cmd_arg <- function(keys) {
  args <- commandArgs(TRUE)
  for (key in keys) { hit <- args[grepl(paste0("^--", key, "="), args)]
    if (length(hit)) return(sub(paste0("^--", key, "="), "", hit[1])) }
  NA_character_
}
resolve_dir <- function(keys, envvar, default, must_work = FALSE) {
  val <- cmd_arg(keys); if (is.na(val) || val == "") val <- Sys.getenv(envvar, unset = NA_character_)
  if (is.na(val) || val == "") val <- default
  val <- path.expand(val); if (must_work) normalizePath(val, mustWork = TRUE) else normalizePath(val, mustWork = FALSE)
}
ROOT   <- resolve_dir(c("root", "atpmm-root"), "ATPMM_ROOT", DEFAULT_ROOT, must_work = TRUE)
OUT    <- resolve_dir(c("output-dir", "out", "atpmm-output-dir"), "ATPMM_OUTPUT_DIR",
                      file.path(ROOT, "results", "blinded"), must_work = FALSE)
LOGDIR <- file.path(OUT, "logs")

# ---- write guard: refuse to write anywhere except the public output root ----
assert_or_stop <- function(cond, msg) if (!isTRUE(cond)) stop(msg, call. = FALSE)
normalize_for_guard <- function(path) {
  path <- path.expand(path); if (!grepl("^/", path)) path <- file.path(getwd(), path)
  probe <- path; missing <- character()
  while (!file.exists(probe) && dirname(probe) != probe) { missing <- c(basename(probe), missing); probe <- dirname(probe) }
  base <- normalizePath(probe, mustWork = TRUE)
  if (length(missing)) do.call(file.path, as.list(c(base, missing))) else base
}
is_subpath <- function(path, root) { path <- normalize_for_guard(path); root <- normalize_for_guard(root)
  identical(path, root) || startsWith(path, paste0(root, .Platform$file.sep)) }
guard_write_path <- function(path, roots = OUT) {
  norm <- normalize_for_guard(path)
  assert_or_stop(any(vapply(roots, function(r) is_subpath(norm, r), logical(1))),
                 sprintf("Refusing to write outside the public output root: %s", norm)); norm
}
dir_create_guarded <- function(path, roots = OUT) { norm <- guard_write_path(path, roots); dir.create(norm, showWarnings = FALSE, recursive = TRUE); invisible(norm) }
safe_fwrite  <- function(x, path, ...) { p <- guard_write_path(path); dir_create_guarded(dirname(p)); fwrite(x, p, ...); invisible(p) }
safe_saveRDS <- function(object, path, ...) { p <- guard_write_path(path); dir_create_guarded(dirname(p)); saveRDS(object, p, ...); invisible(p) }
dir_create_guarded(OUT); dir_create_guarded(LOGDIR)

# ---- public input artifacts (Phases 04+ read ONLY these) ----
PUB_MANIFEST <- file.path(OUT, "01_blinded_condition_manifest.csv")
PUB_CELLS    <- file.path(OUT, "02_cell_table.rds")
PUB_METRICS  <- file.path(OUT, "03_well_level_metrics.csv")
PUB_FLAGS    <- file.path(OUT, "03_well_survival_flags.csv")

# ---- expected dimensions / feature + label vocabulary ----
EXPECT <- list(n_cells = 538455L, n_wells = 720L, n_plates = 3L, n_conditions = 218L)
SPEC_FEATURES <- c(A_level = "ateam_median", A_within_cell_variance = "ateam_var", A_within_cell_MAD = "ateam_mad",
                   M_level = "morph_med_ecc", M_within_cell_variance = "morph_var_ecc", M_within_cell_MAD = "morph_mad_ecc",
                   cell_area = "cell_area")
SPEC_FEATURE_NAMES <- names(SPEC_FEATURES)
ECC_BOUNDED <- c("M_level"); CV_FEATURES <- c("A_level", "cell_area")
ATEAM_SAT_CEIL <- 2.9; ATEAM_SAT_FLOOR <- 0.30
# anonymized regime grid (SolventRegime_04 = controls, off-axis). Boundary enforced by partitioning on solvent_regime.
PUBLIC_REGIME_GRID <- list(SolventRegime_01 = 1:3, SolventRegime_02 = 1:6, SolventRegime_03 = 1:9, SolventRegime_04 = integer())

# ---- locked thresholds (PRIMARY prespecified) ----
RETENTION_MIN <- 0.60; DENOM_GATE_T <- 3.2; MIN_CELLS_PER_WELL <- 50L; ACCUM_TAU <- 0.05
PLATE_OUTLIER_K <- 3.5; PLATE_OUTLIER_MINWELLS <- 6L; DEADBAND_EPS <- 0.25
EFFECT_FLOOR <- 1.0; STABLE_EPS <- 1.0; SEP_MIN <- 0.5; CONCORD_MIN_PLATES <- 2L

# ---- logging (truncate per run -> self-consistent audit trail) ----
log_line <- function(script, msg) {
  line <- sprintf("[%s] %-30s | %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), script, msg)
  cat(line, "\n"); cat(line, "\n", file = guard_write_path(file.path(LOGDIR, paste0(script, ".log"))), append = TRUE)
}
log_init <- function(script) cat("", file = guard_write_path(file.path(LOGDIR, paste0(script, ".log"))))

# ---- source-free leak tripwire: a blinded output must contain ONLY blinded ID vocabulary + numbers ----
# Positive allowlist (no source compound identities embedded): every character value must match one of these.
PUBLIC_ID_PATTERNS <- c("^Compound_[0-9]+$", "^Condition_[0-9]+$", "^BG_[0-9]+$", "^SolventRegime_[0-9]+$",
                        "^Plate_[0-9]+$", "^W[0-9]+$")
# plus the known controlled vocabularies emitted by the pipeline:
PUBLIC_VOCAB <- c(SPEC_FEATURE_NAMES,
                  "single_compound","background_titration","fixed_point_combination","main_vehicle_control",
                  "matched_background_vehicle","solvent_matched_vehicle_control",
                  "dose_axis_eligible","not_dose_classifiable","reference_condition",
                  "matched_condition_plate_mean_cells_per_well",
                  "monotonic","plateau","reversal","biphasic","multi_transition","insufficient_doses",
                  "TRUE","FALSE","NA","")
# structural source tokens that must NEVER appear (backstop denylist; no specific titrated-compound names):
PUBLIC_DENY <- c("dmso","oligomycin","oligo","fccp","dst","barcode","positionname",
                 "position_category","cond_code","row_id","base_category","folder_category","plate_code")

assert_public_clean <- function(dt, allow_vocab = character(), context = "phase output") {
  ccols <- names(dt)[vapply(dt, function(c) is.character(c) || is.factor(c), logical(1))]
  vals  <- unique(unlist(lapply(ccols, function(c) as.character(dt[[c]])), use.names = FALSE))
  vals  <- vals[!is.na(vals)]
  ok_id <- function(v) any(vapply(PUBLIC_ID_PATTERNS, function(p) grepl(p, v), logical(1)))
  vocab <- c(PUBLIC_VOCAB, allow_vocab)
  bad   <- vals[!(vals %in% vocab | vapply(vals, ok_id, logical(1)))]
  # backstop: explicit denylist hit anywhere
  hay   <- tolower(paste(vals, collapse = " "))
  deny  <- PUBLIC_DENY[vapply(PUBLIC_DENY, function(t) grepl(paste0("(^| |_)", t, "($| |_)"), hay), logical(1))]
  assert_or_stop(length(bad) == 0 && length(deny) == 0,
                 sprintf("PUBLIC LEAK in %s: %s%s", context,
                         if (length(bad)) paste0("non-vocab values {", paste(head(bad, 8), collapse = ", "), "}") else "",
                         if (length(deny)) paste0(" denylist {", paste(deny, collapse = ", "), "}") else ""))
  invisible(TRUE)
}

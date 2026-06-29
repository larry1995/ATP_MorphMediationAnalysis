# _common.R - shared conventions for the blinded ATeam(A) x morphology(M) pipeline.
# This module is sourced by phase scripts through a path relative to the executing
# script. It owns configuration, path guards, source-file readers, schema constants,
# and validation helpers. It contains no unblinded analysis output.

suppressPackageStartupMessages({ library(data.table) })

PIPE_SEED <- 20260624L

script_dir_from_phase <- function() {
  if (exists(".phase_script_dir", envir = .GlobalEnv, inherits = FALSE)) {
    return(normalizePath(get(".phase_script_dir", envir = .GlobalEnv), mustWork = TRUE))
  }
  args <- commandArgs(FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg)) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  }
  stop("Cannot resolve phase script directory; source _common.R from a phase script prelude", call. = FALSE)
}

SCRIPT_DIR <- script_dir_from_phase()
DEFAULT_ROOT <- normalizePath(file.path(SCRIPT_DIR, "..", ".."), mustWork = TRUE)

cmd_arg <- function(keys) {
  args <- commandArgs(TRUE)
  for (key in keys) {
    pat <- paste0("^--", key, "=")
    hit <- args[grepl(pat, args)]
    if (length(hit)) return(sub(pat, "", hit[1]))
  }
  NA_character_
}

resolve_dir <- function(keys, envvar, default, must_work = FALSE) {
  val <- cmd_arg(keys)
  if (is.na(val) || val == "") val <- Sys.getenv(envvar, unset = NA_character_)
  if (is.na(val) || val == "") val <- default
  val <- path.expand(val)
  if (must_work) normalizePath(val, mustWork = TRUE) else normalizePath(val, mustWork = FALSE)
}

ROOT <- resolve_dir(c("root", "atpmm-root"), "ATPMM_ROOT", DEFAULT_ROOT, must_work = TRUE)
META <- file.path(ROOT, "MetaData")
OUT <- resolve_dir(c("output-dir", "out", "atpmm-output-dir"), "ATPMM_OUTPUT_DIR",
                   file.path(ROOT, "results", "blinded"), must_work = FALSE)
KEYDIR <- resolve_dir(c("keydir", "key-dir", "atpmm-keydir"), "ATPMM_KEYDIR",
                      file.path(ROOT, ".atpmm_private", "keys"), must_work = FALSE)
LOGDIR <- file.path(OUT, "logs")

normalize_for_guard <- function(path) {
  path <- path.expand(path)
  if (!grepl("^/", path)) path <- file.path(getwd(), path)
  probe <- path
  missing <- character()
  while (!file.exists(probe) && dirname(probe) != probe) {
    missing <- c(basename(probe), missing)
    probe <- dirname(probe)
  }
  base <- normalizePath(probe, mustWork = TRUE)
  if (length(missing)) do.call(file.path, as.list(c(base, missing))) else base
}

is_subpath <- function(path, root) {
  path <- normalize_for_guard(path)
  root <- normalize_for_guard(root)
  identical(path, root) || startsWith(path, paste0(root, .Platform$file.sep))
}

assert_or_stop <- function(cond, msg) if (!isTRUE(cond)) stop(msg, call. = FALSE)

guard_write_path <- function(path, roots = c(OUT, KEYDIR)) {
  norm <- normalize_for_guard(path)
  ok <- any(vapply(roots, function(root) is_subpath(norm, root), logical(1)))
  assert_or_stop(ok, sprintf("Refusing to write outside configured output/key roots: %s", norm))
  norm
}

dir_create_guarded <- function(path, roots = c(OUT, KEYDIR)) {
  norm <- guard_write_path(path, roots = roots)
  dir.create(norm, showWarnings = FALSE, recursive = TRUE)
  invisible(norm)
}

safe_public_path <- function(...) guard_write_path(file.path(OUT, ...), roots = OUT)
safe_private_path <- function(...) guard_write_path(file.path(KEYDIR, ...), roots = KEYDIR)

safe_fwrite <- function(x, path, ...) {
  path <- guard_write_path(path)
  dir_create_guarded(dirname(path))
  fwrite(x, path, ...)
  invisible(path)
}

safe_saveRDS <- function(object, path, ...) {
  path <- guard_write_path(path)
  dir_create_guarded(dirname(path))
  saveRDS(object, path, ...)
  invisible(path)
}

dir_create_guarded(OUT, roots = OUT)
dir_create_guarded(KEYDIR, roots = KEYDIR)
dir_create_guarded(LOGDIR, roots = OUT)
assert_or_stop(!is_subpath(KEYDIR, OUT), "Configured private key directory must not be inside public output directory")

# ---- source data files ----
F_OBJECTS <- file.path(META, "chronic-single-cell_objects.csv")
F_WELLS <- file.path(META, "chronic-single-cell.csv")
F_CATEGORIES <- file.path(META, "chronic-single-cell_categories.csv")

# ---- expected dimensions (production defaults; tests may override through env/args) ----
int_cfg <- function(key, envvar, default) {
  val <- cmd_arg(key)
  if (is.na(val) || val == "") val <- Sys.getenv(envvar, unset = NA_character_)
  if (is.na(val) || val == "") return(as.integer(default))
  as.integer(val)
}
EXPECT <- list(
  n_cells = int_cfg("expect-cells", "ATPMM_EXPECT_N_CELLS", 538455L),
  n_wells = int_cfg("expect-wells", "ATPMM_EXPECT_N_WELLS", 720L),
  n_plates = int_cfg("expect-plates", "ATPMM_EXPECT_N_PLATES", 3L),
  n_conditions = int_cfg("expect-conditions", "ATPMM_EXPECT_N_CONDITIONS", 218L)
)

# ---- raw headers ----
OBJ_RAW <- c("row_id", "object_id", "frame", "timestamp", "folder_category", "base_category", "position_category",
             "Median of fiber length in Morph Subcellular", "MAD of fiber length in Morph Subcellular",
             "Median of eccentricity in Morph Subcellular", "MAD of eccentricity in Morph Subcellular",
             "Variance of fiber length in Morph Subcellular", "Variance of eccentricity in Morph Subcellular",
             "Each of eccentricity in Cells", "Each of area in Cells",
             "Median of pixel values in ATeam Subcellular", "Mean of pixel values in ATeam Subcellular",
             "MAD of pixel values in ATeam Subcellular", "Variance of pixel values in ATeam Subcellular")
CAT_RAW <- c("category_index", "Folder Name", "Base Name", "Position Name")

OBJ_CLEAN <- c("well_id", "cell_id", "frame", "timestamp", "folder_code", "plate_code", "cond_code",
               "morph_med_fiberlen", "morph_mad_fiberlen", "morph_med_ecc", "morph_mad_ecc",
               "morph_var_fiberlen", "morph_var_ecc", "cell_ecc", "cell_area",
               "ateam_median", "ateam_mean", "ateam_mad", "ateam_var")

SPEC_FEATURES <- c(
  A_level = "ateam_median",
  A_within_cell_variance = "ateam_var",
  A_within_cell_MAD = "ateam_mad",
  M_level = "morph_med_ecc",
  M_within_cell_variance = "morph_var_ecc",
  M_within_cell_MAD = "morph_mad_ecc",
  cell_area = "cell_area"
)
ECC_BOUNDED <- c("M_level")
ATEAM_SAT_CEIL <- 2.9

# ---- locked thresholds ----
RETENTION_MIN <- 0.60
DENOM_GATE_T <- 3.2
MIN_CELLS_PER_WELL <- 50L
ATEAM_SAT_FLOOR <- 0.30
ACCUM_TAU <- 0.05
CV_FEATURES <- c("A_level", "cell_area")
PLATE_OUTLIER_K <- 3.5
PLATE_OUTLIER_MINWELLS <- 6L
DEADBAND_EPS <- 0.25
EFFECT_FLOOR <- 1.0
STABLE_EPS <- 1.0
SEP_MIN <- 0.5
CONCORD_MIN_PLATES <- 2L

PUBLIC_REGIME_GRID <- list(
  SolventRegime_01 = 1:3,
  SolventRegime_02 = 1:6,
  SolventRegime_03 = 1:9,
  SolventRegime_04 = integer()
)

MANIFEST_COLUMNS <- c(
  "blind_compound_id", "blind_condition_id", "chemical_arity", "analysis_role",
  "titrated_agent_count", "constant_background_count", "is_combination",
  "eligible_for_dose_axis", "eligible_for_transition_analysis",
  "eligible_for_local_slope", "eligible_for_slope_ratio", "analysis_status",
  "background_id", "solvent_regime", "matched_baseline_condition_id",
  "local_reference_condition_id", "dose_uM", "dose_rank",
  "within_regime_dose_rank", "plate_id", "well_id"
)

log_line <- function(script, msg) {
  line <- sprintf("[%s] %-26s | %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), script, msg)
  cat(line, "\n")
  cat(line, "\n", file = guard_write_path(file.path(LOGDIR, paste0(script, ".log")), roots = OUT), append = TRUE)
}

log_init <- function(script) {
  cat("", file = guard_write_path(file.path(LOGDIR, paste0(script, ".log")), roots = OUT))
}

read_objects <- function() {
  o <- fread(F_OBJECTS, showProgress = FALSE)
  assert_or_stop(identical(names(o), OBJ_RAW),
                 "objects.csv header changed/reordered vs frozen OBJ_RAW; positional rename would mislabel columns")
  assert_or_stop(all(vapply(8:19, function(j) is.numeric(o[[j]]), logical(1))),
                 "objects.csv feature columns (8:19) are not all numeric")
  setnames(o, OBJ_CLEAN)
  o[]
}

validate_decoder_axis <- function(ct, label_col, code_name, label_name) {
  assert_or_stop("category_index" %in% names(ct), "categories.csv missing category_index")
  assert_or_stop(label_col %in% names(ct), sprintf("categories.csv missing %s", label_col))
  axis <- ct[!is.na(get(label_col)) & trimws(get(label_col)) != "",
             .(code = category_index, label = trimws(as.character(get(label_col))))]
  setnames(axis, c(code_name, label_name))
  code_values <- axis[[code_name]]
  label_values <- axis[[label_name]]
  assert_or_stop(!anyNA(code_values), sprintf("%s contains missing codes", code_name))
  assert_or_stop(!anyNA(label_values) && all(label_values != ""), sprintf("%s contains missing labels", label_name))
  assert_or_stop(uniqueN(axis, by = code_name) == nrow(axis),
                 sprintf("%s has duplicate/conflicting code-to-label mappings", label_col))
  axis[]
}

read_category_decoder <- function() {
  ct <- fread(F_CATEGORIES, showProgress = FALSE)
  assert_or_stop(ncol(ct) == 4L, sprintf("categories.csv has %d cols, expected 4", ncol(ct)))
  assert_or_stop(identical(names(ct), CAT_RAW), "categories.csv header changed/reordered vs frozen CAT_RAW")
  list(
    folder = validate_decoder_axis(ct, "Folder Name", "folder_code", "folder_label"),
    plate = validate_decoder_axis(ct, "Base Name", "plate_code", "plate_label"),
    cond = validate_decoder_axis(ct, "Position Name", "cond_code", "position_name")
  )
}

normalize_public_text <- function(x) {
  x <- tolower(enc2utf8(paste(x, collapse = "\n")))
  x <- gsub("[^a-z0-9]+", " ", x)
  gsub("\\s+", " ", trimws(x))
}

condition_stems <- function(labels) {
  toks <- unlist(strsplit(labels, "+", fixed = TRUE), use.names = FALSE)
  trimws(sub("_[0-9.]+$", "", toks))
}

build_forbidden_dictionary <- function(dec, wells = NULL, extra = character()) {
  terms <- unique(c(
    dec$folder$folder_label,
    dec$plate$plate_label,
    dec$cond$position_name,
    condition_stems(dec$cond$position_name),
    "DMSO", "Oligomycin", "Oligo", "FCCP", "PositionName", "Position Name",
    "Barcode", "row_id", "base_category", "position_category", "folder_category",
    "plate_code", "cond_code", "folder_code", extra
  ))
  if (!is.null(wells) && "Barcode" %in% names(wells)) {
    terms <- unique(c(terms, as.character(wells$Barcode)))
  }
  terms <- terms[!is.na(terms) & trimws(terms) != ""]
  norm <- vapply(terms, normalize_public_text, character(1))
  norm <- norm[nchar(norm) >= 3]
  data.table(term = unique(norm))[
    , mode := fifelse(nchar(term) <= 5 & !grepl(" ", term), "token", "phrase")
  ][]
}

scan_text_for_forbidden <- function(text, forbidden) {
  hay <- normalize_public_text(text)
  if (!nzchar(hay) || !nrow(forbidden)) return(character())
  idx <- which(vapply(seq_len(nrow(forbidden)), function(i) {
    term <- forbidden$term[i]
    pat <- paste0("(^| )", gsub("([\\^$.|?*+(){}\\[\\]\\\\])", "\\\\\\1", term), "($| )")
    grepl(pat, hay, perl = TRUE)
  }, logical(1)))
  forbidden$term[idx]
}

object_public_text <- function(x) {
  out <- names(x)
  if (is.data.frame(x)) {
    char_cols <- names(x)[vapply(x, is.character, logical(1))]
    out <- c(out, unlist(as.data.frame(x)[, char_cols, drop = FALSE], use.names = FALSE))
  } else if (is.list(x)) {
    out <- c(out, unlist(lapply(x, object_public_text), use.names = FALSE))
  } else if (is.character(x) || is.factor(x)) {
    out <- c(out, as.character(x))
  }
  out[!is.na(out)]
}

scan_public_blinded_artifacts <- function(forbidden, root = OUT) {
  if (!dir.exists(root)) return(data.table())
  files <- list.files(root, recursive = TRUE, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  files <- files[file.info(files)$isdir == FALSE]
  hits <- list()
  for (f in files) {
    rel <- substring(normalize_for_guard(f), nchar(normalize_for_guard(root)) + 2)
    text <- rel
    ext <- tolower(tools::file_ext(f))
    if (ext == "rds") {
      obj <- tryCatch(readRDS(f), error = function(e) NULL)
      text <- c(text, if (is.null(obj)) character() else object_public_text(obj))
    } else {
      text <- c(text, tryCatch(readLines(f, warn = FALSE), error = function(e) character()))
    }
    found <- scan_text_for_forbidden(text, forbidden)
    if (length(found)) hits[[length(hits) + 1L]] <- data.table(file = rel, forbidden_term = found)
  }
  rbindlist(hits, fill = TRUE)
}

assert_no_public_leaks <- function(forbidden, context = "public blinded artifacts") {
  hits <- scan_public_blinded_artifacts(forbidden, OUT)
  if (nrow(hits)) {
    stop(sprintf("Forbidden raw-label leak in %s:\n%s", context,
                 paste(sprintf("  - %s :: %s", hits$file, hits$forbidden_term), collapse = "\n")),
         call. = FALSE)
  }
  invisible(TRUE)
}

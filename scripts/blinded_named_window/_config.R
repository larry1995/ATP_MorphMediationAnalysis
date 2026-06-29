# _config.R — central config for the BLINDED NAMED-WINDOW SINGLE-CELL analysis layer (docs/Blinded_NamedWindow...).
# A NEW output layer that REUSES the existing validated blinded cell table; it never modifies the frozen discovery
# bundle (results/blinded/, BLINDED_FREEZE.sha256). Public outputs are blinded (Compound_NN / Window_NNN); the decode
# key is used ONLY in the trusted private selector step to map requested names -> Compound_NN + dose ranges.
suppressPackageStartupMessages(library(data.table))

arg_value <- function(key) {
  args <- commandArgs(trailingOnly = FALSE)
  pat <- paste0("^--", key, "=")
  hit <- args[grepl(pat, args)]
  if (length(hit)) sub(pat, "", hit[[length(hit)]]) else NA_character_
}
script_dir_from_args <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- args[grepl("^--file=", args)]
  if (length(hit)) return(dirname(normalizePath(sub("^--file=", "", hit[[length(hit)]]), mustWork = TRUE)))
  getwd()
}
resolve_root <- function() {
  cli <- arg_value("root")
  if (!is.na(cli) && nzchar(cli)) return(normalizePath(cli, mustWork = TRUE))
  env <- Sys.getenv("ATPMM_ROOT", unset = "")
  if (nzchar(env)) return(normalizePath(env, mustWork = TRUE))
  normalizePath(file.path(script_dir_from_args(), "..", ".."), mustWork = TRUE)
}

ROOT <- resolve_root()
PUB  <- normalizePath(Sys.getenv("ATPMM_OUTPUT_DIR",
                                 file.path(ROOT, "results", "blinded_named_window_single_cell")),
                      mustWork = FALSE)
# PRIVATE (name-bearing) outputs go under .atpmm_private/ — the repo's gitignored private quarantine root — NOT under
# results/ or a bare private/ (which is NOT gitignored here). This keeps the real<->blind decode map out of every
# git-trackable ship path. The spec wrote private/...; remapped to .atpmm_private/ for firewall safety (logged in Phase 0).
PRIV <- normalizePath(Sys.getenv("ATPMM_KEYDIR",
                                  file.path(ROOT, ".atpmm_private", "blinded_named_window_single_cell")),
                       mustWork = FALSE)
FIG  <- file.path(PUB, "figures")
for (d in c(PUB, PRIV, FIG)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
SEED <- 20260624L

# ---- reused, already-validated blinded artifacts (READ-ONLY; never written by this layer) ----
CELLS_RDS <- file.path(ROOT, "results/blinded/02_cell_table.rds")   # 538,455 cells; all 7 features + blinded IDs
FLAGS_CSV <- file.path(ROOT, "results/blinded/03_well_survival_flags.csv")
LAND_CSV  <- file.path(ROOT, "results/blinded/04_categorical_dose_landscape.csv")
MANIFEST  <- file.path(ROOT, "results/blinded/01_blinded_condition_manifest.csv")
KEY_CSV   <- file.path(ROOT, ".atpmm_private/keys/01_unblinding_key_compounds.csv")  # TRUSTED selector input ONLY
# TRUSTED private named-window selector spec (carries real names) — gitignored under .atpmm_private/; read ONLY in Phase 2.
PRIV_SELECTOR <- Sys.getenv("ATPMM_NAMED_WINDOW_SELECTOR",
                            file.path(ROOT, ".atpmm_private/blinded_named_window/named_window_selector_PRIVATE.csv"))

EXPECT_CELLS <- 538455L; EXPECT_WELLS <- 720L; EXPECT_PLATES <- 3L; EXPECT_CONDITIONS <- 218L

# ---- central feature schema (do NOT hand-type source columns elsewhere) ----
A_LEVEL <- "A_level"; M_LEVEL <- "M_level"; AREA <- "cell_area"
A_VAR <- "A_within_cell_variance"; A_MAD <- "A_within_cell_MAD"
M_VAR <- "M_within_cell_variance"; M_MAD <- "M_within_cell_MAD"
FEATURES   <- c(A_LEVEL, A_VAR, A_MAD, M_LEVEL, M_VAR, M_MAD, AREA)
A_FEATURES <- c(A_LEVEL, A_VAR, A_MAD); M_FEATURES <- c(M_LEVEL, M_VAR, M_MAD)
ECC_BOUNDED <- M_LEVEL                                  # eccentricity in [0,1] -> logit-scale spread
ATEAM_CEIL <- 2.9; ATEAM_FLOOR <- 0.30; LOGIT_EPS <- 1e-4

# ---- locked thresholds (mirror the frozen pipeline) ----
RETENTION_MIN <- 0.60; MIN_CELLS_PER_WELL <- 50L; DENOM_GATE_T <- 3.2; RSTUDENT_MAX <- 3; ALPHA <- 0.05

# ---- REQUESTED NAMED WINDOWS (spec Section 4.1) — BLINDED definition only; NO real names in this tracked file.
#      Real names + the literal "Private requested label" live in the gitignored PRIV_SELECTOR file and are joined by
#      analysis_id in the Phase 2 trusted private step. Everything here (Window_NNN / Compound_NNN / regime_tag / doses /
#      selector / role) is blinded and safe to ship. Row order MUST stay aligned with PRIV_SELECTOR's analysis_ids
#      (NW001..NW010). NW008/NW009 share one blinded compound: per Decision 2 the LAST-THREE window (NW009, last_three
#      selector) is PRIMARY; the 1-5 range window (NW008) is the SENSITIVITY/alternate-range check. ----
WINDOWS <- data.table(
  regime_tag = c("low_range","high_range","low_range","high_range","full_range","high3_range","broad_range",
    "mid_range_sensitivity","high3_range_primary","broad_range"),
  blind_compound_id = c("Compound_018","Compound_018","Compound_015","Compound_015","Compound_009","Compound_011",
    "Compound_014","Compound_022","Compound_022","Compound_012"),
  selector = c("range","range","range","range","full","range","range","range","last_three","range"),
  dose_min = c(0.3, 1.5, 0.15, 1.0, 0.0, 3.0, 0.5, 1.0, NA, 0.5),
  dose_max = c(1.0, 10.0, 1.0, 3.0, Inf, 10.0, 3.0, 5.0, NA, 3.0),
  role = c("primary","primary","primary","primary","primary","primary","primary","sensitivity","primary","primary"))
WINDOWS[, analysis_id := sprintf("NW%03d", .I)]
WINDOWS[, window_label_blinded := sprintf("Window_%03d", .I)]

# ---- deny-token scan for public outputs (no real names leak). STATIC curated blocklist covering ALL 24 decode-key
#      compounds + structural raw tokens. Kept STATIC (deliberately NOT key-derived) so _config.R never reads the
#      private key: the named-window public phases must stay key-free; only the trusted private selector (Phase 2)
#      reads the key. Generic chem words (free/base/acid/salt/mesylate/chloride) are excluded to avoid false positives
#      (e.g. "baseline"). Scans BOTH column names and cell values. ----
PUBLIC_DENY <- c(
  # structural / raw-label tokens
  "positionname","barcode","dst","dst1","dst2","dst3","dmso","oligomycin","oligo",
  # all 24 blinded compounds (distinctive fragments only)
  "ampk","asp4132","betulinic","cil56","cl097","coh-sr4","cohsr4","chelerythrine","dihydrorotenone","rotenone",
  "doxazosin","fccp","ibrutinib","ivermectin","ketoconazole","lp-pla2","pla2-in","masitinib","mic-100","pyridaben",
  "r162","tw-37","ua-100","vbit","vbit-4","visomitin")
deny_scan_named <- function(x, ctx) {                  # scan column NAMES and cell VALUES (mirror the Phase 1 scan)
  hay <- tolower(paste(c(names(x), unlist(x, use.names = FALSE)), collapse = " "))
  hit <- PUBLIC_DENY[vapply(PUBLIC_DENY, function(t) grepl(t, hay, fixed = TRUE), logical(1))]
  if (length(hit)) stop(sprintf("PUBLIC LEAK in %s: %s", ctx, paste(hit, collapse=", ")), call. = FALSE); invisible(TRUE) }

log_append <- function(path, ...) cat(paste0(..., collapse=""), "\n", sep = "", file = path, append = TRUE)

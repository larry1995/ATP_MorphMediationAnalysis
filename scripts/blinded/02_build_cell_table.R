#!/usr/bin/env Rscript
# 02_build_cell_table.R — PHASE 3: build the blinded cell-level analysis table. This is the BLINDING
# BOUNDARY for cell data (last phase that may touch the private key): it joins raw cells to the
# surrogate-keyed manifest and emits a fully surrogate-keyed, name-free cell table. Phases 4+ read only
# results/blinded/ artifacts.
#
# Per-cell primary key is the COMPOSITE (well_id, cell_id): cell_id (object_id) is unique only WITHIN a
# well. The 7 primary features are CELL-LEVEL (within-cell); across-cell heterogeneity is Phase 4.
# cell_ecc ("Each of eccentricity in Cells") is deliberately NOT carried: M_level = the sub-cellular
# median eccentricity (morph_med_ecc).
#
# Inputs : MetaData/chronic-single-cell_objects.csv (raw cell features) + MetaData/chronic-single-cell_categories.csv
#          (plate decode) + results/blinded/01_blinded_condition_manifest.csv + <KEYDIR>/01_unblinding_key_wells.csv.
# Outputs: results/blinded/02_cell_table.rds (538,455 blinded cells) + results/blinded/02_cell_table_qc.csv.

.phase_script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
if (is.na(.phase_script_path) || !nzchar(.phase_script_path)) stop("Cannot resolve script path", call. = FALSE)
.phase_script_dir <- dirname(normalizePath(.phase_script_path, mustWork = TRUE))
source(file.path(.phase_script_dir, "_common.R"))
SCRIPT <- "02_build_cell_table"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")
NEG_TOL <- 1e-9

# ---- load ----
obj <- read_objects()
assert_or_stop(nrow(unique(obj[, .(well_id, cell_id)])) == EXPECT$n_cells,
               "composite (well_id, cell_id) is not unique at 538,455 — cell_id is only unique within a well")
dec <- read_category_decoder()
man <- fread(file.path(OUT, "01_blinded_condition_manifest.csv"))
wmap <- fread(file.path(KEYDIR, "01_unblinding_key_wells.csv"))   # surrogate_well_id <-> real_well_id
plate_key <- fread(file.path(KEYDIR, "01_unblinding_key_plates.csv"))
assert_or_stop(identical(names(man), MANIFEST_COLUMNS), "manifest schema mismatch - re-run Phase 01")

# ---- select + rename the 7 primary features (via SPEC_FEATURES; never hand-written) ----
sel <- c(well_id = "well_id", cell_id = "cell_id", plate_code = "plate_code", SPEC_FEATURES)
cells <- obj[, sel, with = FALSE]; setnames(cells, names(sel))
feat <- names(SPEC_FEATURES)
assert_or_stop(all(vapply(feat, function(f) is.numeric(cells[[f]]), logical(1))),
               "a primary feature column is not numeric (class check)")   # CLASS check, not finiteness

# ---- map raw well_id -> surrogate (blinding boundary); join to surrogate-keyed manifest ----
cells <- merge(cells, wmap, by.x = "well_id", by.y = "real_well_id", all.x = TRUE)
assert_or_stop(!anyNA(cells$surrogate_well_id), "a raw well_id has no surrogate in the key well map")
cells <- merge(cells, plate_key[, .(plate_code, plate_id_from_key = plate_id)], by = "plate_code", all.x = TRUE)
assert_or_stop(!anyNA(cells$plate_id_from_key), "a raw plate_code has no anonymous plate_id in the private key")
cells[, well_id := surrogate_well_id]; cells[, surrogate_well_id := NULL]
cells <- merge(cells, man, by = "well_id", all.x = TRUE)
n_orphan <- cells[is.na(blind_condition_id), .N]

# ---- plate round-trip integrity tripwire: a cell's OWN decoded plate must equal the plate it inherited
#      via the surrogate->manifest join (plate granularity; catches a divergent/stale join, not decode redundancy) ----
plate_mismatch <- cells[plate_id_from_key != plate_id, .N]

# ---- drop ALL raw category-code identifier columns; keep only blinded-tier plate_id + surrogate well_id ----
drop_cols <- intersect(c("plate_code", "plate_id_from_key", "folder_code", "cond_code", "position_category"), names(cells))
cells[, (drop_cols) := NULL]
cell_prefix <- c(MANIFEST_COLUMNS, "cell_id")
cell_prefix <- c("blind_compound_id", "blind_condition_id", "chemical_arity", "analysis_role",
                 "titrated_agent_count", "constant_background_count", "is_combination",
                 "eligible_for_dose_axis", "eligible_for_transition_analysis",
                 "eligible_for_local_slope", "eligible_for_slope_ratio", "analysis_status",
                 "background_id", "solvent_regime", "matched_baseline_condition_id",
                 "local_reference_condition_id", "dose_uM", "dose_rank", "within_regime_dose_rank",
                 "plate_id", "well_id", "cell_id")
setcolorder(cells, c(cell_prefix, feat))

# ============================ QC report (no hard gate) ============================
EPS_BND <- 1e-3   # near-unit-boundary tolerance for bounded eccentricity
qc <- rbindlist(lapply(feat, function(f) {
  x <- cells[[f]]; is_var <- grepl("variance", f); is_bounded <- f %in% ECC_BOUNDED
  data.table(feature = f,
             n_na  = sum(is.na(x)), n_inf = sum(is.infinite(x)),   # missing vs infinite, reported separately
             min = min(x, na.rm = TRUE), max = max(x, na.rm = TRUE),
             n_negative_beyond_tol = if (is_var) sum(x < -NEG_TOL, na.rm = TRUE) else NA_integer_,
             n_near_zero_neg       = if (is_var) sum(x >= -NEG_TOL & x < 0, na.rm = TRUE) else NA_integer_,
             n_ecc_out_of_unit     = if (is_bounded) sum(x < 0 | x > 1, na.rm = TRUE) else NA_integer_,
             n_near_unit_boundary  = if (is_bounded) sum(x < EPS_BND | x > 1 - EPS_BND, na.rm = TRUE) else NA_integer_,
             ateam_ceiling_frac    = if (f == "A_level") mean(x >= ATEAM_SAT_CEIL, na.rm = TRUE) else NA_real_)
}))
# cell_area has no prespecified physical bounds; min/max above expose any acquisition clamp endpoints.
safe_fwrite(qc, safe_public_path("02_cell_table_qc.csv"))

# ============================ stop-gates ============================
g <- list(); addg <- function(check, pass, detail = "") g[[length(g)+1]] <<- data.table(check=check, pass=isTRUE(pass), detail=detail)
addg("nrow_538455",          nrow(cells) == EXPECT$n_cells, sprintf("%d", nrow(cells)))
addg("composite_pk_unique",  nrow(unique(cells[, .(well_id, cell_id)])) == EXPECT$n_cells, "")
addg("features_numeric",     all(vapply(feat, function(f) is.numeric(cells[[f]]), logical(1))), "class check")
addg("no_orphan_cells",      n_orphan == 0, sprintf("%d", n_orphan))
addg("plate_crosscheck_0mismatch", plate_mismatch == 0, sprintf("%d", plate_mismatch))
addg("no_raw_code_columns",  !any(c("cond_code","position_category","folder_code","plate_code","plate_label") %in% names(cells)), "")
addg("surrogate_well_only",  all(grepl("^W[0-9]{4}$", cells$well_id)), "")
addg("variance_no_true_negative",
     all(vapply(feat[grepl("variance", feat)], function(f) sum(cells[[f]] < -NEG_TOL, na.rm = TRUE) == 0, logical(1))), "")
# no real-name leak across character columns
forbidden <- build_forbidden_dictionary(dec, fread(F_WELLS, showProgress = FALSE))
leak_hits <- scan_public_blinded_artifacts(forbidden, OUT)
addg("no_public_raw_label_leaks", nrow(leak_hits) == 0, sprintf("%d hits", nrow(leak_hits)))
gdt <- rbindlist(g)

log_line(SCRIPT, sprintf("cell table %d rows x %d cols | %d gates, %d fail | 19-NA features: A_level=%d A_within_cell_MAD=%d",
                         nrow(cells), ncol(cells), nrow(gdt), gdt[pass==FALSE,.N],
                         qc[feature=="A_level", n_na], qc[feature=="A_within_cell_MAD", n_na]))

cat("\n== PHASE 3 cell table (head) ==\n"); print(head(cells, 4))
cat("\n-- per-feature QC --\n"); print(qc)
cat("\n-- stop-gates --\n"); print(gdt)

fails <- gdt[pass == FALSE]
if (nrow(fails)) {
  log_line(SCRIPT, sprintf("FAIL: %d gates", nrow(fails)))
  stop(sprintf("PHASE 3 FAILED:\n%s", paste(sprintf("  - %s [%s]", fails$check, fails$detail), collapse="\n")), call. = FALSE)
}
safe_saveRDS(cells, safe_public_path("02_cell_table.rds"))   # fail-closed: persist ONLY after all gates pass
assert_no_public_leaks(forbidden, "Phase 02 public artifacts")
log_line(SCRIPT, "PASS: blinded cell table built (surrogate-keyed; no raw codes; 7 within-cell features)")
cat("\n== PHASE 3 PASSED ==\n")

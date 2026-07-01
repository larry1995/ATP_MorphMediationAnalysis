#!/usr/bin/env Rscript
# v2_01_build_cell_table.R
# Build the blinded v2 clean-cells per-cell table from chronic_v2_objects.csv +
# chronic_v2.csv, reusing the v1 per-well blinded manifest (same 720 physical
# wells) so Compound_NN / Plate_NN / dose labels are IDENTICAL to v1. Attaches the
# v2 (winsor-mean / variance / entropy) per-cell features. VERIFIES that v2's
# row_id -> (plate, condition) matches v1's assignment before trusting the reuse.
#
# BLINDING: the public cell table uses surrogate well_id + object_id only (NO
# row_id, NO Barcode/Well Label/Position Name), mirroring v1's 02_build_cell_table
# which drops row_id to break the raw-well de-blind join. Real identifiers are
# written ONLY to the gitignored internal package.
suppressPackageStartupMessages({ library(data.table) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_feature_config_v2_clean_cells.R"))
source(file.path(sd, "_v2_common.R"))
set.seed(SEED)
STOP <- function(...) stop(sprintf(...), call. = FALSE)

# ---------------------------------------------------------------------------
# 1. Well metadata (v2) + verify alignment against v1 manifest.
# ---------------------------------------------------------------------------
wells_key  <- fread(KEY_WELLS)                                   # surrogate_well_id, real_well_id
plates_key <- fread(KEY_PLATES)                                  # plate_id, plate_code, plate_label
cond_key   <- fread(KEY_CONDITIONS)                              # blind_condition_id, position_name, primary, ...
comp_key   <- fread(KEY_COMPOUNDS)                               # blind_compound_id, real_compound
manifest   <- fread(file.path(ROOT, "results", "blinded", "01_blinded_condition_manifest.csv"))
setnames(manifest, "well_id", "surrogate_well_id")

wf <- fread(INPUT_WELL_FILE)
req_well_cols <- c("row_id", "Base Name", "Position Name", "Well Label", "Barcode")
miss <- setdiff(req_well_cols, names(wf)); if (length(miss)) STOP("well file missing columns: %s", paste(miss, collapse=", "))
wells <- wf[, ..req_well_cols]
if (uniqueN(wells$row_id) != nrow(wells)) STOP("well file row_id is not unique (%d rows, %d unique)", nrow(wells), uniqueN(wells$row_id))
if (nrow(wells) != EXPECT_WELLS) STOP("expected %d wells, found %d", EXPECT_WELLS, nrow(wells))

# row_id -> surrogate
wells <- merge(wells, wells_key, by.x = "row_id", by.y = "real_well_id", all.x = TRUE)
if (anyNA(wells$surrogate_well_id)) STOP("%d well row_id(s) have no surrogate in v1 wells key", sum(is.na(wells$surrogate_well_id)))
# Base Name (plate) -> plate_id (derived, for verification)
wells <- merge(wells, plates_key[, .(plate_label, plate_id_derived = plate_id)],
               by.x = "Base Name", by.y = "plate_label", all.x = TRUE)
if (anyNA(wells$plate_id_derived)) STOP("%d well(s) have a Base Name not in v1 plates key", sum(is.na(wells$plate_id_derived)))
# Position Name (condition) -> blind_condition_id + role metadata (derived)
wells <- merge(wells, cond_key[, .(position_name, cond_blind_derived = blind_condition_id,
                                   primary, primary_dose, analysis_role_internal, internal_regime,
                                   solvent_regime_derived = solvent_regime,
                                   eligible_derived = eligible_for_dose_axis)],
               by.x = "Position Name", by.y = "position_name", all.x = TRUE)
if (anyNA(wells$cond_blind_derived)) STOP("%d well(s) have a Position Name not in v1 conditions key (novel condition?)", sum(is.na(wells$cond_blind_derived)))
# primary compound name -> blind_compound_id (derived)
wells <- merge(wells, comp_key, by.x = "primary", by.y = "real_compound", all.x = TRUE)   # blind_compound_id NA for DMSO/Oligomycin
setnames(wells, "blind_compound_id", "comp_blind_derived")

# authoritative manifest metadata by surrogate well_id
wells <- merge(wells, manifest, by = "surrogate_well_id", all.x = TRUE)
if (anyNA(wells$blind_condition_id)) STOP("%d surrogate well(s) not found in v1 manifest", sum(is.na(wells$blind_condition_id)))

# ---- ALIGNMENT VERIFICATION (STOP on any mismatch; do not guess) ----
mm_plate <- wells[plate_id_derived != plate_id]
mm_cond  <- wells[cond_blind_derived != blind_condition_id]
# compound cross-check applies ONLY on the dose axis (single_compound + background_titration). Off-axis
# conditions (fixed-point combinations, vehicles) carry blind_compound_id = NA in v1's manifest by design,
# while a naive first-active parse would pick a name -> those are not misalignments (condition id already matches).
mm_comp  <- wells[eligible_for_dose_axis == TRUE &
                    !((is.na(comp_blind_derived) & is.na(blind_compound_id)) | (comp_blind_derived == blind_compound_id))]
mm_dose  <- wells[eligible_for_dose_axis == TRUE & is.finite(primary_dose) & is.finite(dose_uM) & abs(primary_dose - dose_uM) > 1e-9]
if (nrow(mm_plate)) STOP("ALIGNMENT FAIL: %d wells where v2 Base Name plate != v1 manifest plate_id", nrow(mm_plate))
if (nrow(mm_cond))  STOP("ALIGNMENT FAIL: %d wells where v2 Position Name condition != v1 manifest blind_condition_id", nrow(mm_cond))
if (nrow(mm_comp))  STOP("ALIGNMENT FAIL: %d wells where v2 parsed compound != v1 manifest blind_compound_id", nrow(mm_comp))
if (nrow(mm_dose))  STOP("ALIGNMENT FAIL: %d dose-axis wells where v2 parsed dose != v1 manifest dose_uM", nrow(mm_dose))
cat(sprintf("[align] v2<->v1 well alignment verified for all %d wells (plate, condition, compound, dose).\n", nrow(wells)))

# authoritative per-well metadata (blinded)
well_meta <- wells[, .(
  well_id = surrogate_well_id, plate_id, blind_condition_id, blind_compound_id,
  dose_uM, dose_rank, within_regime_dose_rank, solvent_regime, background_id, analysis_role,
  eligible_for_dose_axis, eligible_for_transition_analysis, eligible_for_local_slope, eligible_for_slope_ratio,
  analysis_status, is_combination, chemical_arity,
  matched_baseline_condition_id, local_reference_condition_id)]
well_meta[, is_vehicle := analysis_role %in% c("main_vehicle_control", "solvent_matched_vehicle_control", "matched_background_vehicle")]
setkey(well_meta, well_id)

# real-name map (INTERNAL only) — links surrogate well_id back to raw identifiers + real compound
internal_well_map <- wells[, .(
  well_id = surrogate_well_id, row_id, plate_id, plate_label = `Base Name`, well_label = `Well Label`,
  barcode = Barcode, position_name = `Position Name`, real_compound = primary,
  blind_compound_id, blind_condition_id, dose_uM, analysis_role)]

# ---------------------------------------------------------------------------
# 2. Per-cell features (v2 objects) -> join to well metadata by row_id.
# ---------------------------------------------------------------------------
obj <- fread(INPUT_OBJECT_FILE, showProgress = FALSE)
raw_needed <- c("row_id", "object_id", unname(CELL_FEATURE_MAP))
miss <- setdiff(raw_needed, names(obj)); if (length(miss)) STOP("objects file missing required column(s): %s", paste(miss, collapse=" | "))
# ENTROPY GUARD: entropy median/MAD raw columns exist in the source but must NOT be selected as endpoints.
if (any(ENTROPY_FORBIDDEN_RAW %in% raw_needed)) STOP("entropy median/MAD column selected as an endpoint (forbidden)")

sel <- c("row_id", "object_id", unname(CELL_FEATURE_MAP))
cells <- obj[, ..sel]
setnames(cells, c("row_id", "object_id", names(CELL_FEATURE_MAP)))
rm(obj); invisible(gc())

# numeric class check on features
featv <- names(CELL_FEATURE_MAP)
notnum <- featv[!vapply(featv, function(f) is.numeric(cells[[f]]), logical(1))]
if (length(notnum)) STOP("non-numeric feature column(s): %s", paste(notnum, collapse=", "))

# join to surrogate well_id via row_id
cells <- merge(cells, wells[, .(row_id, well_id = surrogate_well_id)], by = "row_id", all.x = TRUE)
if (anyNA(cells$well_id)) STOP("%d object rows have a row_id absent from the well file", sum(is.na(cells$well_id)))
# composite (well_id, object_id) uniqueness + no row multiplication
if (uniqueN(cells[, .(well_id, object_id)]) != nrow(cells))
  STOP("composite (well_id, object_id) not unique after join (row multiplication?): %d rows, %d unique",
       nrow(cells), uniqueN(cells[, .(well_id, object_id)]))
cells[, n_cells_in_well := .N, by = well_id]

# attach blinded condition metadata
cells <- merge(cells, well_meta, by = "well_id", all.x = TRUE)
if (anyNA(cells$blind_condition_id)) STOP("%d cells failed to inherit condition metadata", sum(is.na(cells$blind_condition_id)))
cells[, `:=`(input_feature_profile = PROFILE_NAME, source_input_dir = paste0(METADATA_DIR, "/"))]

# ---------------------------------------------------------------------------
# 3. Feature QC report (per feature: n, missing frac, min, p1, median, mean, p99,
#    max, non-finite; variance non-negativity; entropy floor/ceiling behavior).
# ---------------------------------------------------------------------------
qc <- rbindlist(lapply(featv, function(f) {
  x <- cells[[f]]; n <- length(x); fin <- is.finite(x); xf <- x[fin]
  is_var <- grepl("variance", f)
  data.table(
    feature = f, raw_column = unname(CELL_FEATURE_MAP[f]),
    n = n, missing_frac = mean(is.na(x)), n_nonfinite = sum(!fin),
    min = if (length(xf)) min(xf) else NA_real_, p1 = qv(xf, 0.01), median = if (length(xf)) median(xf) else NA_real_,
    mean = if (length(xf)) mean(xf) else NA_real_, p99 = qv(xf, 0.99), max = if (length(xf)) max(xf) else NA_real_,
    n_negative = if (is_var) sum(xf < -1e-9) else NA_integer_,
    n_near_zero_neg = if (is_var) sum(xf >= -1e-9 & xf < 0) else NA_integer_)
}))
# A_level ceiling/floor accumulation context (per cell, reporter saturation)
A <- cells$A_level; A <- A[is.finite(A)]
ent <- cells$M_thickness_entropy_level; ent <- ent[is.finite(ent)]
qc_extra <- data.table(
  metric = c("A_level_cell_ceiling_frac_ge_2.9", "A_level_cell_floor_frac_le_0.30",
             "entropy_cell_frac_le_1e-6", "entropy_cell_frac_ge_1-1e-6",
             "entropy_min", "entropy_max"),
  value  = c(mean(A >= ATEAM_CEIL), mean(A <= ATEAM_FLOOR),
             mean(ent <= ENTROPY_CLIP_EPS), mean(ent >= 1 - ENTROPY_CLIP_EPS),
             min(ent), max(ent)))

safe_fwrite_v2(qc,       file.path(PUB, "cell_feature_qc_v2.csv"))
safe_fwrite_v2(qc_extra, file.path(PUB, "cell_feature_saturation_context_v2.csv"))

# ---------------------------------------------------------------------------
# 4. Write blinded public cell table (name-free) + compact RDS + downstream meta.
# ---------------------------------------------------------------------------
public_cols <- c("well_id", "object_id", "plate_id", "blind_condition_id", "blind_compound_id",
                 "dose_uM", "is_vehicle", "analysis_role", "eligible_for_dose_axis", "n_cells_in_well",
                 featv, "input_feature_profile", "source_input_dir")
cell_public <- cells[, ..public_cols]
setnames(cell_public, "object_id", "cell_id")     # object_id is a within-well cell index (like v1 cell_id)
safe_fwrite_v2(cell_public, file.path(PUB, "cell_table_v2_clean_cells.csv"))
safe_saveRDS_v2(cell_public, file.path(PUB, "cell_table_v2_clean_cells.rds"))  # gitignored (*.rds); fast downstream load
safe_saveRDS_v2(well_meta,   file.path(PUB, "well_meta_v2.rds"))

# internal real-name map (gitignored)
dir.create(INTERNAL_UNBLINDED, showWarnings = FALSE, recursive = TRUE)
fwrite(internal_well_map, file.path(INTERNAL_UNBLINDED, "well_real_name_map_v2.csv"))

cat(sprintf("[v2_01] cells=%d wells=%d plates=%d conditions=%d | profile=%s\n",
            nrow(cell_public), uniqueN(cell_public$well_id), uniqueN(cell_public$plate_id),
            uniqueN(cell_public$blind_condition_id), PROFILE_NAME))
cat("[v2_01] role tally:\n"); print(well_meta[, .N, by = analysis_role][order(-N)])
cat("[v2_01] feature QC:\n"); print(qc[, .(feature, n, missing_frac = round(missing_frac,4), n_nonfinite, min = round(min,4), p1 = round(p1,4), median = round(median,4), p99 = round(p99,4), max = round(max,4), n_negative)])
cat("[v2_01] saturation/entropy context:\n"); print(qc_extra)
cat("[v2_01] DONE\n")

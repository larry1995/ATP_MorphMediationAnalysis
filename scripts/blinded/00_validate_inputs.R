#!/usr/bin/env Rscript
# 00_validate_inputs.R  —  PHASE 1: inspect + validate the three source files.
# Confirms dimensions, identifier mappings and category decoding; writes a machine-readable QC
# report; STOPS with an informative error if any structural check fails. No analysis, no blinding.
# Inputs : raw source CSVs (MetaData/). Outputs: results/blinded/00_qc_report.csv (+ log).

.phase_script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
if (is.na(.phase_script_path) || !nzchar(.phase_script_path)) stop("Cannot resolve script path", call. = FALSE)
.phase_script_dir <- dirname(normalizePath(.phase_script_path, mustWork = TRUE))
source(file.path(.phase_script_dir, "_common.R"))
SCRIPT <- "00_validate_inputs"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")

# ---- load ----
obj <- read_objects()
dec <- read_category_decoder(); folder_map <- dec$folder; plate_map <- dec$plate; cond_map <- dec$cond
wells <- fread(F_WELLS, showProgress = FALSE)
setnames(wells, 1, "row_id")                                  # force first col (strip any BOM)
assert_or_stop(all(c("Base Name","Position Name") %in% names(wells)),
               "chronic-single-cell.csv missing 'Base Name' / 'Position Name'")
log_line(SCRIPT, sprintf("loaded objects=%d rows x %d cols | wells=%d rows | categories: %d folders, %d plates, %d conditions",
                         nrow(obj), ncol(obj), nrow(wells), nrow(folder_map), nrow(plate_map), nrow(cond_map)))

# ---- per-well decode (objects) and cross-file integrity table ----
well_obj <- unique(obj[, .(well_id, folder_code, plate_code, cond_code)])  # one row per (well,folder,plate,cond) combo seen
well_obj <- merge(well_obj, folder_map, by = "folder_code", all.x = TRUE)
well_obj <- merge(well_obj, plate_map, by = "plate_code", all.x = TRUE)
well_obj <- merge(well_obj, cond_map,  by = "cond_code",  all.x = TRUE)
chr <- wells[, .(well_id = row_id, chr_plate = `Base Name`, chr_pos = `Position Name`)]
xfile <- merge(well_obj, chr, by = "well_id", all = TRUE)

# ---- checks ----
qc <- list()
add <- function(check, expected, observed, pass, detail = "")
  qc[[length(qc) + 1]] <<- data.table(check = check, expected = as.character(expected),
                                      observed = as.character(observed), pass = isTRUE(pass), detail = detail)

add("n_cell_rows",        EXPECT$n_cells,      nrow(obj),                 nrow(obj)      == EXPECT$n_cells)
add("n_unique_wells",     EXPECT$n_wells,      uniqueN(obj$well_id),      uniqueN(obj$well_id) == EXPECT$n_wells)
add("n_plates",           EXPECT$n_plates,     uniqueN(obj$plate_code),   uniqueN(obj$plate_code) == EXPECT$n_plates)
add("n_conditions",       EXPECT$n_conditions, uniqueN(obj$cond_code),    uniqueN(obj$cond_code) == EXPECT$n_conditions)

# every cell maps to exactly one well, and each well has a single (plate,cond): so the unique
# (well,plate,cond) triple count must equal the unique well count.
one_well_per_combo <- nrow(well_obj) == uniqueN(obj$well_id)
add("cell_to_single_well", "nrow(well,plate,cond) == n_wells", sprintf("%d vs %d", nrow(well_obj), uniqueN(obj$well_id)),
    one_well_per_combo, if (one_well_per_combo) "" else "a well_id carries >1 plate/condition")

# category decoding is total + 1:1, validated independently by axis
folder_codes_ok <- all(obj$folder_code %in% folder_map$folder_code)
plate_codes_ok <- all(obj$plate_code %in% plate_map$plate_code)
cond_codes_ok  <- all(obj$cond_code  %in% cond_map$cond_code)
add("folder_axis_decodable", "all in decoder", sprintf("%s", folder_codes_ok), folder_codes_ok)
add("plate_axis_decodable", "all in decoder", sprintf("%s", plate_codes_ok), plate_codes_ok)
add("condition_axis_decodable", "all in decoder", sprintf("%s", cond_codes_ok), cond_codes_ok)
add("folder_axis_labels_unique", uniqueN(folder_map$folder_code), uniqueN(folder_map$folder_label),
    uniqueN(folder_map$folder_code) == uniqueN(folder_map$folder_label))
add("plate_axis_labels_unique", uniqueN(plate_map$plate_code), uniqueN(plate_map$plate_label),
    uniqueN(plate_map$plate_code) == uniqueN(plate_map$plate_label))
add("condition_axis_labels_unique", uniqueN(cond_map$cond_code), uniqueN(cond_map$position_name),
    uniqueN(cond_map$cond_code) == uniqueN(cond_map$position_name))

# well metadata table is one row per well, no duplicates/conflicts
add("wells_file_n",       EXPECT$n_wells, nrow(wells),            nrow(wells) == EXPECT$n_wells)
add("well_metadata_key_unique","unique", uniqueN(wells$row_id),  uniqueN(wells$row_id) == nrow(wells))

# well sets agree across files
miss_in_wells <- setdiff(unique(obj$well_id), wells$row_id)
miss_in_obj   <- setdiff(wells$row_id, unique(obj$well_id))
add("well_sets_match", "0 / 0 missing", sprintf("%d / %d", length(miss_in_wells), length(miss_in_obj)),
    length(miss_in_wells) == 0 && length(miss_in_obj) == 0)

# decoded labels (from objects+categories) AGREE with the well-file Position/Base names (stop-on-mismatch)
plate_agree <- xfile[, sum(plate_label != chr_plate, na.rm = TRUE)]
pos_agree   <- xfile[, sum(position_name != chr_pos,  na.rm = TRUE)]
na_join     <- xfile[is.na(folder_label) | is.na(plate_label) | is.na(position_name) | is.na(chr_plate) | is.na(chr_pos), .N]
add("decoded_plate_matches_wellfile", 0, plate_agree, plate_agree == 0,
    if (plate_agree) "decoded base_category disagrees with well-file Base Name" else "")
add("decoded_position_matches_wellfile", 0, pos_agree, pos_agree == 0,
    if (pos_agree) "decoded position_category disagrees with well-file Position Name" else "")
add("xfile_no_unmatched_wells", 0, na_join, na_join == 0)

# ---- feature finite/range/boundary REPORT (not a hard gate; spec Phase 1.? + 3.4) ----
feat_report <- rbindlist(lapply(names(SPEC_FEATURES), function(sp) {
  x <- obj[[SPEC_FEATURES[[sp]]]]
  data.table(check = paste0("feature:", sp), expected = "report",
             observed = sprintf("nonfinite=%d", sum(!is.finite(x))),
             pass = TRUE,
             detail = sprintf("min=%.4g max=%.4g | ecc_out_of_[0,1]=%s | ateam_ceiling>=%.2f frac=%s",
                              min(x, na.rm = TRUE), max(x, na.rm = TRUE),
                              if (sp %in% c("M_level")) as.character(sum(x < 0 | x > 1, na.rm = TRUE)) else "NA",
                              ATEAM_SAT_CEIL,
                              if (sp == "A_level") sprintf("%.4f", mean(x >= ATEAM_SAT_CEIL, na.rm = TRUE)) else "NA"))
}))

# multi-agent condition structure (reported here, formalized in Phase 2). De-identified: NO compound
# names in this analyst-visible QC artifact (Phase 2 audit major-2 fix).
combo_n <- cond_map[, sum(sapply(position_name, function(nm) {
  toks <- strsplit(nm, "+", fixed = TRUE)[[1]]; length(toks) > 1 && any(sub("_[0-9.]+$", "", toks[-1]) != "DMSO")
}))]
add("multi_agent_conditions_present", ">=1 multi-agent co-treatment expected", combo_n, combo_n >= 1, "informational")

qc_dt <- rbindlist(qc)
qc_all <- rbind(qc_dt, feat_report, fill = TRUE)
safe_fwrite(qc_all, safe_public_path("00_qc_report.csv"))
log_line(SCRIPT, sprintf("wrote 00_qc_report.csv (%d checks; %d structural failures)",
                         nrow(qc_all), qc_dt[pass == FALSE, .N]))

forbidden <- build_forbidden_dictionary(dec, wells)
assert_no_public_leaks(forbidden, "Phase 00 public artifacts")

# ---- console digest ----
cat("\n== PHASE 1 QC digest ==\n")
print(qc_dt[, .(check, expected, observed, pass)], nrows = 100)
cat("\n-- feature report --\n"); print(feat_report[, .(check, observed, detail)], nrows = 100)

fails <- qc_dt[pass == FALSE]
if (nrow(fails)) {
  log_line(SCRIPT, sprintf("FAIL: %d structural checks did not pass", nrow(fails)))
  stop(sprintf("PHASE 1 VALIDATION FAILED (%d checks):\n%s", nrow(fails),
               paste(sprintf("  - %s: expected %s, observed %s%s", fails$check, fails$expected, fails$observed,
                             ifelse(fails$detail == "", "", paste0(" [", fails$detail, "]"))), collapse = "\n")),
       call. = FALSE)
}
log_line(SCRIPT, "PASS: all structural checks ok")
cat("\n== PHASE 1 PASSED — all structural checks ok ==\n")

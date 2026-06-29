#!/usr/bin/env Rscript
# 01_create_blinded_manifest.R - PHASE 2: parse raw conditions in the trusted
# preprocessing layer, create anonymous IDs, write the public per-well manifest,
# and write the private decode keys under the configured private key root.

.phase_script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
if (is.na(.phase_script_path) || !nzchar(.phase_script_path)) stop("Cannot resolve script path", call. = FALSE)
.phase_script_dir <- dirname(normalizePath(.phase_script_path, mustWork = TRUE))
source(file.path(.phase_script_dir, "_common.R"))

SCRIPT <- "01_create_blinded_manifest"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")

DMSO_LOW_CTRL <- 104L
DMSO_HIGH_CTRL <- 3L
BACKGROUND_VEHICLE <- 1L
BACKGROUND_LOCAL_REF <- 37L
FIXED_POINT_COMBO <- 90L
R162_SERIES <- c(31L, 32L, 39L, 100L, 122L, 157L, 190L, 205L)

dec <- read_category_decoder(); plate_map <- dec$plate; cond_map <- dec$cond
obj <- read_objects()
well_cond <- unique(obj[, .(well_id, plate_code, cond_code)])
assert_or_stop(nrow(well_cond) == EXPECT$n_wells, "well->(plate,cond) not 1:1 - re-run Phase 00")

parse_condition <- function(nm) {
  toks <- strsplit(nm, "+", fixed = TRUE)[[1]]
  stems <- sub("_[0-9.]+$", "", toks)
  doses <- suppressWarnings(as.numeric(sub(".*_([0-9.]+)$", "\\1", toks)))
  is_constant_bg <- grepl("Oligomycin", stems)
  is_vehicle <- stems == "DMSO"
  active_idx <- which(!is_vehicle & !is_constant_bg)
  list(
    primary = if (length(active_idx) >= 1) stems[active_idx[1]] else if (any(is_constant_bg)) "Oligomycin" else "DMSO",
    primary_dose = if (length(active_idx) >= 1) doses[active_idx[1]] else NA_real_,
    second_active = if (length(active_idx) >= 2) stems[active_idx[2]] else NA_character_,
    has_constant_bg = any(is_constant_bg),
    is_vehicle_only = all(is_vehicle),
    n_active_nonbg = length(active_idx)
  )
}

pc <- rbindlist(lapply(cond_map$position_name, function(nm) as.data.table(parse_condition(nm))))
ci <- cbind(cond_map, pc)

ci[, analysis_role_internal := fifelse(is_vehicle_only & cond_code == DMSO_HIGH_CTRL, "main_vehicle_control",
                                fifelse(is_vehicle_only & cond_code == DMSO_LOW_CTRL, "solvent_matched_vehicle_control",
                                fifelse(cond_code == BACKGROUND_VEHICLE, "matched_background_vehicle",
                                fifelse(cond_code == FIXED_POINT_COMBO, "fixed_point_combination",
                                fifelse(has_constant_bg, "background_titration", "single_compound")))))]

ci[, chemical_arity := fifelse(analysis_role_internal %in% c("main_vehicle_control", "solvent_matched_vehicle_control"), 0L,
                        fifelse(analysis_role_internal == "matched_background_vehicle", 1L,
                        fifelse(analysis_role_internal %in% c("background_titration", "fixed_point_combination"), 2L, 1L)))]
ci[, titrated_agent_count := fifelse(analysis_role_internal %in% c("single_compound", "background_titration"), 1L, 0L)]
ci[, constant_background_count := fifelse(analysis_role_internal %in% c("matched_background_vehicle", "background_titration"), 1L, 0L)]
ci[analysis_role_internal == "fixed_point_combination", `:=`(
  titrated_agent_count = 0L,
  constant_background_count = 0L
)]
ci[, is_combination := chemical_arity > 1L]

ci[, internal_regime := fifelse(analysis_role_internal %in% c("matched_background_vehicle", "background_titration"), "constant_background",
                         fifelse(analysis_role_internal == "main_vehicle_control", "main_vehicle",
                         fifelse(analysis_role_internal == "solvent_matched_vehicle_control", "low_vehicle",
                         fifelse(primary_dose <= 0.3, "low", "high"))))]
regime_blind <- c(
  low = "SolventRegime_01",
  high = "SolventRegime_02",
  constant_background = "SolventRegime_03",
  main_vehicle = "SolventRegime_04",
  low_vehicle = "SolventRegime_04"
)
ci[, solvent_regime := unname(regime_blind[internal_regime])]

ci[, matched_baseline_ci := fifelse(analysis_role_internal %in% c("matched_background_vehicle", "background_titration"),
                                    BACKGROUND_VEHICLE,
                             fifelse(analysis_role_internal == "main_vehicle_control", DMSO_HIGH_CTRL,
                             fifelse(analysis_role_internal == "solvent_matched_vehicle_control", DMSO_LOW_CTRL,
                             fifelse(internal_regime == "low", DMSO_LOW_CTRL, DMSO_HIGH_CTRL))))]
ci[, local_reference_ci := matched_baseline_ci]
ci[analysis_role_internal == "background_titration", local_reference_ci := BACKGROUND_LOCAL_REF]
ci[analysis_role_internal == "fixed_point_combination", `:=`(
  matched_baseline_ci = DMSO_LOW_CTRL,
  local_reference_ci = DMSO_LOW_CTRL
)]

ci[, eligible_for_dose_axis := analysis_role_internal %in% c("single_compound", "background_titration")]
ci[, eligible_for_transition_analysis := eligible_for_dose_axis]
ci[, eligible_for_local_slope := eligible_for_dose_axis]
ci[, eligible_for_slope_ratio := eligible_for_dose_axis]
ci[analysis_role_internal == "fixed_point_combination",
   `:=`(eligible_for_dose_axis = FALSE,
        eligible_for_transition_analysis = FALSE,
        eligible_for_local_slope = FALSE,
        eligible_for_slope_ratio = FALSE)]

ci[, analysis_status := fifelse(analysis_role_internal == "fixed_point_combination", "not_dose_classifiable",
                         fifelse(eligible_for_dose_axis, "dose_axis_eligible", "reference_condition"))]

ci[, dose_rank := NA_integer_]
ci[eligible_for_dose_axis == TRUE, dose_rank := frank(primary_dose, ties.method = "dense"), by = primary]
ci[, within_regime_dose_rank := NA_integer_]
ci[eligible_for_dose_axis == TRUE,
   within_regime_dose_rank := frank(primary_dose, ties.method = "dense"), by = .(primary, solvent_regime)]

compounds <- sort(unique(ci[analysis_role_internal %in% c("single_compound", "background_titration"), primary]), method = "radix")
background_kinds <- c("vehicle_background", "constant_background")
real_wells <- sort(unique(well_cond$well_id), method = "radix")
plate_codes <- sort(unique(well_cond$plate_code), method = "radix")

set.seed(PIPE_SEED)
comp_blind <- setNames(sprintf("Compound_%03d", sample(length(compounds))), compounds)
bg_blind <- setNames(sprintf("BG_%02d", sample(length(background_kinds))), background_kinds)
cond_blind <- setNames(sprintf("Condition_%03d", sample(nrow(ci))), as.character(ci$cond_code))
well_blind <- setNames(sprintf("W%04d", sample(length(real_wells))), as.character(real_wells))
plate_blind <- setNames(sprintf("Plate_%02d", seq_along(plate_codes)), as.character(plate_codes))

ci[, blind_condition_id := cond_blind[as.character(cond_code)]]
ci[, blind_compound_id := fifelse(analysis_role_internal %in% c("single_compound", "background_titration"),
                                  comp_blind[primary], NA_character_)]
ci[, background_kind := fifelse(analysis_role_internal %in% c("matched_background_vehicle", "background_titration"),
                                "constant_background", "vehicle_background")]
ci[, background_id := bg_blind[background_kind]]
ci[, matched_baseline_condition_id := cond_blind[as.character(matched_baseline_ci)]]
ci[, local_reference_condition_id := cond_blind[as.character(local_reference_ci)]]
ci[, analysis_role := analysis_role_internal]

wc <- merge(well_cond, plate_map, by = "plate_code")
man <- merge(wc, ci, by = "cond_code")
manifest <- man[, .(
  blind_compound_id, blind_condition_id, chemical_arity, analysis_role,
  titrated_agent_count, constant_background_count, is_combination,
  eligible_for_dose_axis, eligible_for_transition_analysis,
  eligible_for_local_slope, eligible_for_slope_ratio, analysis_status,
  background_id, solvent_regime, matched_baseline_condition_id,
  local_reference_condition_id, dose_uM = primary_dose, dose_rank,
  within_regime_dose_rank,
  plate_id = plate_blind[as.character(plate_code)],
  well_id = well_blind[as.character(well_id)]
)]
manifest <- manifest[, ..MANIFEST_COLUMNS]
setorder(manifest, blind_condition_id, plate_id, well_id)
assert_or_stop(identical(names(manifest), MANIFEST_COLUMNS), "public manifest schema does not match MANIFEST_COLUMNS")

safe_fwrite(manifest, safe_public_path("01_blinded_condition_manifest.csv"))

safe_fwrite(ci[, .(blind_condition_id, cond_code, position_name, primary, second_active, primary_dose,
                   chemical_arity, analysis_role_internal, internal_regime, solvent_regime,
                   background_kind, background_id, eligible_for_dose_axis,
                   eligible_for_transition_analysis, eligible_for_local_slope, eligible_for_slope_ratio,
                   analysis_status, matched_baseline_ci, local_reference_ci)],
            safe_private_path("01_unblinding_key_conditions.csv"))
safe_fwrite(data.table(blind_compound_id = unname(comp_blind), real_compound = names(comp_blind)),
            safe_private_path("01_unblinding_key_compounds.csv"))
safe_fwrite(data.table(background_id = unname(bg_blind), background_kind = names(bg_blind)),
            safe_private_path("01_unblinding_key_backgrounds.csv"))
safe_fwrite(data.table(solvent_regime = unname(regime_blind), internal_regime = names(regime_blind)),
            safe_private_path("01_unblinding_key_solvent_regimes.csv"))
safe_fwrite(data.table(plate_id = unname(plate_blind), plate_code = as.integer(names(plate_blind)),
                       plate_label = plate_map$plate_label[match(as.integer(names(plate_blind)), plate_map$plate_code)]),
            safe_private_path("01_unblinding_key_plates.csv"))
safe_fwrite(data.table(surrogate_well_id = unname(well_blind), real_well_id = as.integer(names(well_blind))),
            safe_private_path("01_unblinding_key_wells.csv"))
safe_fwrite(data.table(parameter = c("seed", "rng", "root", "output_dir", "keydir"),
                       value = c(as.character(PIPE_SEED), RNGkind()[1], ROOT, OUT, KEYDIR)),
            safe_private_path("01_unblinding_key_seed_and_paths.csv"))

v <- list()
addv <- function(check, pass, detail = "") {
  v[[length(v) + 1L]] <<- data.table(check = check, pass = isTRUE(pass), detail = detail)
}
addv("manifest_n_wells", nrow(manifest) == EXPECT$n_wells, sprintf("%d", nrow(manifest)))
addv("all_conditions_present", uniqueN(manifest$blind_condition_id) == EXPECT$n_conditions, "")
addv("manifest_schema_allowlist", identical(names(manifest), MANIFEST_COLUMNS), "")
addv("surrogate_well_id_format", all(grepl("^W[0-9]{4}$", manifest$well_id)) &&
       uniqueN(manifest$well_id) == EXPECT$n_wells, "720 surrogates")
addv("anonymous_plate_ids", all(grepl("^Plate_[0-9]{2}$", manifest$plate_id)) &&
       uniqueN(manifest$plate_id) == EXPECT$n_plates, "")
addv("anonymous_background_ids", all(grepl("^BG_[0-9]{2}$", manifest$background_id)), "")
addv("anonymous_solvent_regimes", all(grepl("^SolventRegime_[0-9]{2}$", manifest$solvent_regime)), "")
rt <- merge(manifest, ci[, .(blind_condition_id, primary_dose)], by = "blind_condition_id")
addv("roundtrip_dose_consistent", rt[is.finite(dose_uM), all(abs(dose_uM - primary_dose) < 1e-9)], "")
addv("baseline_ids_valid", all(manifest$matched_baseline_condition_id %in% ci$blind_condition_id), "")
addv("localref_ids_valid", all(manifest$local_reference_condition_id %in% ci$blind_condition_id), "")
special_fixed <- ci[cond_code == FIXED_POINT_COMBO]
addv("fixed_point_special_excluded", nrow(special_fixed) == 1L &&
       special_fixed$chemical_arity == 2L &&
       special_fixed$analysis_role == "fixed_point_combination" &&
       isTRUE(special_fixed$is_combination) &&
       !isTRUE(special_fixed$eligible_for_dose_axis) &&
       !isTRUE(special_fixed$eligible_for_transition_analysis) &&
       !isTRUE(special_fixed$eligible_for_local_slope) &&
       !isTRUE(special_fixed$eligible_for_slope_ratio) &&
       special_fixed$analysis_status == "not_dose_classifiable" &&
       is.na(special_fixed$dose_rank) && is.na(special_fixed$within_regime_dose_rank) &&
       is.na(special_fixed$blind_compound_id) &&
       special_fixed$matched_baseline_ci == DMSO_LOW_CTRL, "")
special_bg_vehicle <- ci[cond_code == BACKGROUND_VEHICLE]
addv("matched_background_vehicle_special", nrow(special_bg_vehicle) == 1L &&
       special_bg_vehicle$analysis_role == "matched_background_vehicle" &&
       special_bg_vehicle$titrated_agent_count == 0L &&
       special_bg_vehicle$constant_background_count == 1L &&
       !isTRUE(special_bg_vehicle$eligible_for_dose_axis), "")
controls_ok <- ci[cond_code %in% c(DMSO_HIGH_CTRL, DMSO_LOW_CTRL),
                  all(analysis_role %in% c("main_vehicle_control", "solvent_matched_vehicle_control"))]
addv("two_vehicle_controls_represented", controls_ok, "")
r162_ok <- ci[cond_code %in% R162_SERIES,
              .N == 8L && all(analysis_role == "single_compound") && all(eligible_for_dose_axis == TRUE) &&
                uniqueN(primary) == 1L && uniqueN(dose_rank) == 8L]
addv("standalone_eight_dose_series_internal", r162_ok, "")
n_single_active <- ci[analysis_role_internal %in% c("single_compound", "matched_background_vehicle"), .N]
n_multi_active <- ci[analysis_role_internal %in% c("background_titration", "fixed_point_combination"), .N]
n_vehicle_only <- ci[analysis_role_internal %in% c("main_vehicle_control", "solvent_matched_vehicle_control"), .N]
addv("taxonomy_206_10_2", n_single_active == 206 && n_multi_active == 10 && n_vehicle_only == 2,
     sprintf("single=%d multi=%d vehicle=%d", n_single_active, n_multi_active, n_vehicle_only))

forbidden <- build_forbidden_dictionary(dec, fread(F_WELLS, showProgress = FALSE))
assert_no_public_leaks(forbidden, "Phase 01 public artifacts")
addv("no_public_raw_label_leaks", TRUE, "recursive scan")

vqc <- rbindlist(v)
safe_fwrite(vqc, safe_public_path("01_manifest_validation.csv"))
log_line(SCRIPT, sprintf("manifest %d wells / %d conditions / %d anonymous compounds / %d backgrounds | %d checks, %d fail",
                         nrow(manifest), uniqueN(manifest$blind_condition_id), length(compounds),
                         length(background_kinds), nrow(vqc), vqc[pass == FALSE, .N]))

cat("\n== PHASE 2 manifest (head) ==\n"); print(head(manifest, 6))
cat("\n-- validation --\n"); print(vqc)

fails <- vqc[pass == FALSE]
if (nrow(fails)) {
  log_line(SCRIPT, sprintf("FAIL: %d manifest validation checks", nrow(fails)))
  stop(sprintf("PHASE 2 VALIDATION FAILED:\n%s",
               paste(sprintf("  - %s [%s]", fails$check, fails$detail), collapse = "\n")), call. = FALSE)
}
log_line(SCRIPT, "PASS: blinded manifest + private key written through configured roots")
cat("\n== PHASE 2 PASSED ==\n")

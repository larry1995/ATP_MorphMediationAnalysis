#!/usr/bin/env Rscript
# exp_01_manifest_and_availability.R
# Master consolidated compound/window manifest (single source of truth for all
# expanded plots) + dose-availability audit + raw name-resolution audit. Public
# outputs are blinded; real-name-labelled internal copies go to the gitignored
# internal folder. Refined-spec 13-window consolidated set.
suppressPackageStartupMessages({ library(data.table) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_exp_common.R"))
STOP <- function(...) stop(sprintf(...), call. = FALSE)

ws <- readRDS(file.path(PUB, "well_summary_v2_clean_cells.rds")); setDT(ws)
key <- fread(KEY_COMPOUNDS)                                    # trusted decode: blind_compound_id <-> real_compound
raw_label_of <- function(bid) key$real_compound[match(bid, key$blind_compound_id)]

# actual OBSERVED analysis-eligible dose range per compound (do NOT assume the grid) --------
obs <- ws[eligible_for_dose_axis == TRUE & is.finite(dose_uM),
          .(obs_min = min(dose_uM), obs_max = max(dose_uM)), by = blind_compound_id]

# ---------------------------------------------------------------------------
# 1. Master manifest (public = blinded; internal = real display + exact raw label).
#    Full-window dose_min/max are set to the ACTUAL observed doses per compound.
# ---------------------------------------------------------------------------
man_cols <- c("compound_display","compound_key","blind_compound_id","matched_raw_compound_name","matched_raw_compound_id",
              "window_label","window_type","dose_min_uM","dose_max_uM","dose_rule",
              "include_in_main_effect_space","include_in_slope_space","include_in_dose_curve_panels",
              "include_in_heterogeneity_panels","include_in_entropy_panels","include_in_qc_matrix","notes")
base <- EXP_WINDOWS[, .(blind_compound_id, window_label, window_type, dose_min_uM = dose_min, dose_max_uM = dose_max,
                        dose_rule, include_in_main_effect_space, include_in_slope_space, include_in_dose_curve_panels,
                        include_in_heterogeneity_panels, include_in_entropy_panels, include_in_qc_matrix, notes,
                        real_display, real_key = compound_key)]
base <- merge(base, obs, by = "blind_compound_id", all.x = TRUE, sort = FALSE)
base[window_type == "full" & is.finite(obs_min), `:=`(dose_min_uM = obs_min, dose_max_uM = obs_max)]
base[, c("obs_min", "obs_max") := NULL]
setorder(base, blind_compound_id, dose_min_uM)

REDACT <- "see internal_unblinded_review_package"
man_public <- copy(base)[, `:=`(compound_display = blind_compound_id, compound_key = blind_compound_id,
                                matched_raw_compound_name = REDACT, matched_raw_compound_id = REDACT)][, ..man_cols]
man_internal <- copy(base)[, `:=`(compound_display = real_display, compound_key = real_key,
                                  matched_raw_compound_name = raw_label_of(blind_compound_id),
                                  matched_raw_compound_id = "raw Position-Name label (no single numeric id; see name_resolution)")][
  , ..man_cols]
exp_fwrite_pub(man_public, "expanded_window_manifest.csv")
exp_fwrite_int(man_internal, "expanded_window_manifest_UNBLINDED.csv")

# ---------------------------------------------------------------------------
# 2. Dose availability (per compound x dose): n wells, n cells, n plates,
#    retention/survival, and full / high-range analyzability.
# ---------------------------------------------------------------------------
avail_rows <- list()
for (bid in EXP_COMPOUNDS$blind_compound_id) {
  cm <- ws[blind_compound_id == bid & eligible_for_dose_axis == TRUE & is.finite(dose_uM)]
  by_dose <- cm[, .(n_wells = uniqueN(well_id), n_cells = sum(n_cells), n_plates = uniqueN(plate_id),
                    retention_mean = mean(retention, na.rm = TRUE)), by = dose_uM][order(dose_uM)]
  avail <- sort(unique(cm$dose_uM))
  missing <- setdiff(EXP_DOSE_GRID, avail)
  full_valid <- length(avail) >= 8L && uniqueN(cm$plate_id) >= 2L
  high_doses <- c(3, 5, 10)
  high_valid <- all(high_doses %in% avail) && cm[dose_uM %in% high_doses, uniqueN(plate_id)] >= 2L
  dfmt <- format(by_dose$dose_uM, trim = TRUE)
  avail_rows[[length(avail_rows) + 1L]] <- data.table(
    blind_compound_id = bid,
    available_doses = paste(format(avail, trim = TRUE), collapse = ";"),
    n_available_doses = length(avail),
    missing_doses = if (length(missing)) paste(format(missing, trim = TRUE), collapse = ";") else "",
    n_wells_total = uniqueN(cm$well_id), n_cells_total = sum(cm$n_cells),
    min_n_cells_per_dose = if (nrow(by_dose)) min(by_dose$n_cells) else NA_integer_,
    full_range_valid = full_valid, high_range_3_10_valid = high_valid,
    per_dose_n_wells   = paste(sprintf("%s:%d", dfmt, by_dose$n_wells),  collapse = ";"),
    per_dose_n_cells   = paste(sprintf("%s:%d", dfmt, by_dose$n_cells),  collapse = ";"),
    per_dose_n_plates  = paste(sprintf("%s:%d", dfmt, by_dose$n_plates), collapse = ";"),
    per_dose_retention = paste(sprintf("%s:%.2f", dfmt, by_dose$retention_mean), collapse = ";"),
    missing_dose_warning = if (length(missing))
      sprintf("dose(s) {%s} absent from analysis-eligible set (reported, not silently dropped)",
              paste(format(missing, trim = TRUE), collapse = ",")) else "")
}
avail <- rbindlist(avail_rows, fill = TRUE)
avail_pub <- copy(avail)[, compound_display := blind_compound_id]
setcolorder(avail_pub, c("compound_display", "blind_compound_id"))
exp_fwrite_pub(avail_pub, "expanded_compound_dose_availability.csv")
avail_int <- merge(avail, EXP_COMPOUNDS[, .(blind_compound_id, real_display, compound_key)], by = "blind_compound_id", sort = FALSE)
setcolorder(avail_int, c("real_display", "compound_key", "blind_compound_id"))
exp_fwrite_int(avail_int, "expanded_compound_dose_availability_UNBLINDED.csv")

# ---------------------------------------------------------------------------
# 3. FAIL LOUD if either required compound (Compound_017, Compound_016) is missing/invalid.
# ---------------------------------------------------------------------------
for (must in c("Compound_017", "Compound_016")) {
  r <- avail[blind_compound_id == must]
  if (!nrow(r)) STOP("REQUIRED compound %s absent from data - refusing to silently drop it", must)
  if (!isTRUE(r$full_range_valid)) STOP("REQUIRED compound %s full-range window is NOT valid (available: %s)", must, r$available_doses)
}

# ---------------------------------------------------------------------------
# 4. Name-resolution audit. BLINDED ids only are hardcoded here; each id's real raw label (and thus
#    the spelling-variant search pattern) is obtained AT RUNTIME from the gitignored decode key, so
#    this public source carries no blind<->real mapping. It searches the RAW Position Name for the
#    runtime-derived label, records dose/well provenance, and fails loud if a required compound cannot
#    be resolved. Real-name table -> INTERNAL; public gets a fully redacted (blinded) stub.
# ---------------------------------------------------------------------------
raw <- fread(INPUT_WELL_FILE)
pn_col <- names(raw)[tolower(trimws(names(raw))) == "position name"][1]
if (is.na(pn_col)) STOP("could not locate 'Position Name' column in %s", basename(INPUT_WELL_FILE))
rawpn <- data.table(position_name = as.character(raw[[pn_col]]))
rawpn[, token := sub("_.*$", "", position_name)]                                  # leading compound token
rawpn[, dose_raw := suppressWarnings(as.numeric(sub("^[^_]*_([0-9.]+).*$", "\\1", position_name)))]

# runtime helpers: leading-word search pattern + printable spelling variants, both derived from the
# real label (which itself comes from the gitignored key) -- NOTHING compound-specific is hardcoded.
lead_pat    <- function(real) paste0("^", tolower(sub("[^A-Za-z0-9].*$", "", real)))
variants_of <- function(real) paste(unique(c(real, gsub("[^A-Za-z0-9]+", "", real))), collapse = " / ")

nr <- rbindlist(lapply(EXP_COMPOUND_IDS, function(bid) {
  real <- raw_label_of(bid)                                       # real label from gitignored key (== bid if key absent)
  hits <- rawpn[grepl(lead_pat(real), tolower(token))]
  raw_labels <- sort(unique(hits$token))
  raw_doses  <- sort(unique(hits$dose_raw[is.finite(hits$dose_raw)]))
  elig_doses <- sort(unique(ws[blind_compound_id == bid & eligible_for_dose_axis == TRUE & is.finite(dose_uM), dose_uM]))
  not_elig   <- setdiff(raw_doses, elig_doses)
  data.table(
    requested_label = variants_of(real),                          # runtime spelling variants (real); redacted in public
    raw_label_matches = paste(raw_labels, collapse = " | "),
    selected_raw_label = real,
    selected_blind_compound_id = bid,
    n_rows = nrow(hits), n_wells = nrow(hits), n_doses = length(raw_doses),
    available_doses_uM = paste(format(raw_doses, trim = TRUE), collapse = ";"),
    n_analysis_eligible_doses = length(elig_doses),
    doses_not_analysis_eligible = if (length(not_elig)) paste(format(not_elig, trim = TRUE), collapse = ";") else "",
    decision = sprintf("resolved -> %s (included in consolidated set)", bid),
    notes = if (length(not_elig)) sprintf("raw dose(s) {%s} present but not analysis-eligible",
                                          paste(format(not_elig, trim = TRUE), collapse = ",")) else "")
}), fill = TRUE)
# FAIL LOUD: the two required compounds must resolve to >=1 raw match
for (bid in c("Compound_017", "Compound_016")) {
  nw <- nr[selected_blind_compound_id == bid, n_wells]
  if (!length(nw) || nw[1] < 1L) STOP("REQUIRED compound %s matched NO raw Position-Name token - refusing to silently drop", bid)
}

exp_fwrite_int(nr, "expanded_compound_name_resolution_UNBLINDED.csv")
# public stub: blind/redact EVERY column that can carry a real name (requested variants, raw matches,
# selected raw label, and notes), keeping only blinded ids and dose-count provenance.
nr_pub <- copy(nr)[, `:=`(requested_label = selected_blind_compound_id,
                          raw_label_matches = REDACT, selected_raw_label = REDACT, notes = REDACT)]
exp_fwrite_pub(nr_pub, "expanded_compound_name_resolution.csv")

cat("[exp_01] manifest windows:", nrow(man_public), "| consolidated compounds:", nrow(EXP_COMPOUNDS), "\n")
cat("[exp_01] dose availability:\n")
print(avail[, .(blind_compound_id, n_available_doses, missing_doses, full_range_valid, high_range_3_10_valid, n_wells_total, n_cells_total)])
cat("[exp_01] name resolution (blinded):\n")
print(nr[, .(selected_blind_compound_id, n_wells, n_doses, n_analysis_eligible_doses, decision)])
cat("[exp_01] required compounds Compound_017 and Compound_016 present with valid full range.\n")
cat("[exp_01] DONE\n")

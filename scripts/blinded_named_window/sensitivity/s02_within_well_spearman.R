#!/usr/bin/env Rscript
# s02_within_well_spearman.R
#
# §4 WITHIN-WELL ASSOCIATION — Pearson + Spearman side by side, resolved by
# region x plate. Spearman is the PRIMARY manager-facing within-well summary
# (robust to nonlinearity / outliers).
#
# Unit of analysis: the WELL. A within-well A-M association is one correlation
# per well across that well's cells (computed in 01_analyze via
# cor(A, M, method = "...", use = "complete.obs"), stored as AM_pearson /
# AM_spearman in 04_well_distribution_summaries.csv). Pooling cells ACROSS wells
# of different doses would fold the dose effect into the "within-well" number,
# so we summarise the per-well correlations by median across wells / plates
# instead. This also means no per-cell reload (the frozen cell table is untouched).
#
# Cell-level p-values are NOT used as treatment-level inference anywhere.
#
# region = dose position within the window: overall (all doses), lower_dose
# (<= window median dose), upper_dose (> window median dose).
#
# Output: sensitivity/within_well_spearman_sensitivity.csv

suppressPackageStartupMessages(library(data.table))

args0 <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)[1]
SDIR <- if (!is.na(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)) else getwd()
ROOT <- normalizePath(file.path(SDIR, "..", "..", ".."), mustWork = TRUE)
Sys.setenv(ATPMM_ROOT = ROOT)
source(file.path(SDIR, "..", "_config.R"))
SENS <- file.path(PUB, "sensitivity"); dir.create(SENS, showWarnings = FALSE, recursive = TRUE)
STOP <- function(...) stop(sprintf(...), call. = FALSE)

well <- fread(file.path(PUB, "04_well_distribution_summaries.csv"))
existing <- if (file.exists(file.path(PUB, "within_well_single_cell_coupling.csv")))
  fread(file.path(PUB, "within_well_single_cell_coupling.csv")) else NULL

med <- function(x) { x <- x[is.finite(x)]; if (!length(x)) NA_real_ else as.numeric(median(x)) }
interp <- function(rho) {
  if (!is.finite(rho)) return("not_estimable")
  mag <- if (abs(rho) < 0.10) "weak within-well monotonic association (near-zero)"
         else if (abs(rho) < 0.25) "modest within-well monotonic association"
         else "moderate-or-stronger within-well monotonic association"
  sprintf("%s; sign=%s; distinct from dose-level co-response", mag, if (rho >= 0) "positive" else "negative")
}

rows <- list()
for (aid in WINDOWS$analysis_id) {
  w  <- well[analysis_id == aid & is.finite(AM_pearson) & is.finite(AM_spearman)]
  bw <- WINDOWS[analysis_id == aid, window_label_blinded]
  if (!nrow(w)) next
  med_dose <- median(sort(unique(w$dose_uM)))
  w[, region := fifelse(dose_uM <= med_dose, "lower_dose", "upper_dose")]

  for (rg in c("overall", "lower_dose", "upper_dose")) {
    wr <- if (rg == "overall") w else w[region == rg]
    if (!nrow(wr)) next
    # per-plate within-well correlation = median across the plate's wells
    per_plate <- wr[, .(n_cells = sum(n_cells, na.rm = TRUE),
                        pearson_r = med(AM_pearson),
                        spearman_r = med(AM_spearman),
                        n_wells = .N), by = plate_id]
    p_across <- med(per_plate$pearson_r)
    s_across <- med(per_plate$spearman_r)
    per_plate[, `:=`(blind_window_id = bw, region = rg,
                     pearson_r_median_across_plates = round(p_across, 4),
                     spearman_r_median_across_plates = round(s_across, 4),
                     spearman_interpretation = interp(s_across))]
    rows[[length(rows) + 1L]] <- per_plate[, .(blind_window_id, region, plate_id, n_cells, n_wells,
                                               pearson_r = round(pearson_r, 4), spearman_r = round(spearman_r, 4),
                                               pearson_r_median_across_plates, spearman_r_median_across_plates,
                                               spearman_interpretation)]
  }
}
out <- rbindlist(rows)
setcolorder(out, c("blind_window_id", "region", "plate_id", "n_cells",
                   "pearson_r", "spearman_r",
                   "pearson_r_median_across_plates", "spearman_r_median_across_plates",
                   "spearman_interpretation"))

# firewall + write (blinded)
deny_scan_named(out, "within_well_spearman_sensitivity.csv")
fwrite(out, file.path(SENS, "within_well_spearman_sensitivity.csv"))

# sanity vs existing window-level median_spearman (overall region, across-plate)
if (!is.null(existing)) {
  chk <- merge(out[region == "overall", .(blind_window_id, s_new = spearman_r_median_across_plates)][!duplicated(blind_window_id)],
               existing[, .(blind_window_id = window_label_blinded, s_old = median_spearman)],
               by = "blind_window_id", all = FALSE)
  cat("s02: overall-region across-plate Spearman vs existing window median_spearman:\n")
  print(chk)
}
cat(sprintf("s02: %d rows -> within_well_spearman_sensitivity.csv\n", nrow(out)))
cat("s02: across-plate Spearman summary (overall region):\n")
print(unique(out[region == "overall", .(blind_window_id, spearman_r_median_across_plates, spearman_interpretation)]))

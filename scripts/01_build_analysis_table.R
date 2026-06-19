#!/usr/bin/env Rscript
# 01_build_analysis_table.R
# Build the tidy per-cell analysis table for the DMSO_10 vs top-dose mediation.
# Reads MetaData/chronic-single-cell_objects.csv (one cell per row), keeps the
# control + 4 starting drugs, attaches clean names + human-readable labels, and
# writes results/analysis_table.rds + small metadata summaries in results/.

suppressPackageStartupMessages({ library(data.table) })

ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
META <- file.path(ROOT, "MetaData")
OUT  <- file.path(ROOT, "results"); dir.create(OUT, showWarnings = FALSE)

# --- conditions of interest (position_category indices, verified from categories.csv) ---
CONTROL <- c("DMSO_10" = 3L)
DRUGS   <- c("FCCP_Oligo" = 201L, "MIC-100" = 15L, "COH-SR4" = 178L, "Doxazosin" = 34L)
KEEP    <- c(CONTROL, DRUGS)

# --- read & rename (reference by position to avoid header BOM / spaces) ---
obj <- fread(file.path(META, "chronic-single-cell_objects.csv"), showProgress = FALSE)
clean <- c("well_id","cell_id","frame","timestamp","folder","plate_idx","cond_idx",
           "morph_med_fiberlen","morph_mad_fiberlen","morph_med_ecc","morph_mad_ecc",
           "morph_var_fiberlen","morph_var_ecc","cell_ecc","cell_area",
           "atp_median","atp_mean","atp_mad","atp_var")
stopifnot(ncol(obj) == length(clean))
setnames(obj, clean)

dt <- obj[cond_idx %in% KEEP]
dt[, plate := factor(plate_idx, levels = 1:3, labels = c("DST1","DST2","DST3"))]
dt[, cond_label := names(KEEP)[match(cond_idx, KEEP)]]
dt[, is_control := cond_idx == CONTROL[["DMSO_10"]]]

saveRDS(dt, file.path(OUT, "analysis_table.rds"))

# --- condition summary (descriptive) ---
summ <- dt[, .(
  n_cells   = .N,
  n_wells   = uniqueN(well_id),
  atp_median_mean = round(mean(atp_median, na.rm = TRUE), 4),
  atp_var_mean    = round(mean(atp_var,    na.rm = TRUE), 5),
  morph_var_ecc_mean = round(mean(morph_var_ecc, na.rm = TRUE), 5),
  cell_area_mean  = round(mean(cell_area, na.rm = TRUE), 1)
), by = .(cond_idx, cond_label)][order(-is.na(cond_label), cond_idx)]
fwrite(summ, file.path(OUT, "condition_summary.csv"))

# --- requested dose-response label map --------------------------------------
cats <- fread(file.path(META, "chronic-single-cell_categories.csv"), showProgress = FALSE)
setnames(cats, c("category_index", "folder_name", "base_name", "position_name"))
pos <- cats[!is.na(position_name) & nzchar(position_name),
            .(cond_idx = as.integer(category_index), position_name)]

all_counts <- obj[, .(
  n_cells = .N,
  n_wells = uniqueN(well_id),
  plates = paste(sort(unique(plate_idx)), collapse = ";")
), by = cond_idx]

series <- merge(pos, all_counts, by = "cond_idx", all.x = TRUE)
series[, drug_family := fifelse(
  position_name == "DMSO_10", "DMSO_10",
  fifelse(grepl("^FCCP - 10_", position_name), "FCCP_Oligo",
  fifelse(position_name == "DMSO_10+Oligomycin A - 2_2", "FCCP_Oligo_vehicle",
  fifelse(grepl("^MIC-100_", position_name), "MIC-100",
  fifelse(grepl("^COH-SR4_", position_name), "COH-SR4",
  fifelse(grepl("^Doxazosin mesylate_", position_name), "Doxazosin", NA_character_))))))]
series <- series[!is.na(drug_family)]

series[, primary_dose := fcase(
  drug_family == "DMSO_10", "10",
  drug_family == "FCCP_Oligo_vehicle", "0",
  grepl("^FCCP - 10_", position_name), sub("^FCCP - 10_([^+]+).*", "\\1", position_name),
  grepl("^MIC-100_", position_name), sub("^MIC-100_([^+]+).*", "\\1", position_name),
  grepl("^COH-SR4_", position_name), sub("^COH-SR4_([^+]+).*", "\\1", position_name),
  grepl("^Doxazosin mesylate_", position_name), sub("^Doxazosin mesylate_([^+]+).*", "\\1", position_name),
  default = NA_character_
)]
series[, primary_dose_num := suppressWarnings(as.numeric(primary_dose))]
series[, dmso_conc := fifelse(
  grepl("DMSO_", position_name),
  suppressWarnings(as.numeric(sub(".*DMSO_([0-9.]+).*", "\\1", position_name))),
  NA_real_
)]
series[, fixed_or_extra_agent := fifelse(
  grepl("Oligomycin A - 2_2", position_name), "Oligomycin A - 2_2",
  fifelse(grepl("\\+R162_", position_name), "R162_0.09", NA_character_)
)]
series[, is_top_dose_requested := cond_idx %in% DRUGS | cond_idx == CONTROL]
setorder(series, drug_family, primary_dose_num, cond_idx)
fwrite(series[, .(drug_family, cond_idx, position_name, primary_dose,
                  dmso_conc, fixed_or_extra_agent, is_top_dose_requested,
                  n_cells, n_wells, plates)],
       file.path(OUT, "starting_drug_dose_labels.csv"))

cat("== analysis_table.rds written ==\n")
cat(sprintf("rows (cells): %d | wells: %d | plates: %d\n",
            nrow(dt), uniqueN(dt$well_id), uniqueN(dt$plate)))
print(summ)
cat("\n== starting_drug_dose_labels.csv written ==\n")
print(series[, .(n_conditions = .N, cells = sum(n_cells), wells = sum(n_wells)),
             by = drug_family])

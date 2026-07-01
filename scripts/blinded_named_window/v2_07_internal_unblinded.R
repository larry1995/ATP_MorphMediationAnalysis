#!/usr/bin/env Rscript
# v2_07_internal_unblinded.R
# Post-unblinded annotation: attach REAL compound / window names as LABEL-ONLY
# columns to the blinded v2 conclusions and write internal review copies under
# results/blinded_named_window_single_cell_v2_clean_cells/internal_unblinded_review_package/
# (gitignored). Real names are labels only: they NEVER change any threshold,
# window, gate, classification, slope, ratio, or evidence level. This script
# asserts that every non-label column is byte-identical to the blinded source.
suppressPackageStartupMessages({ library(data.table) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_feature_config_v2_clean_cells.R"))
STOP <- function(...) stop(sprintf(...), call. = FALSE)
dir.create(INTERNAL_UNBLINDED, showWarnings = FALSE, recursive = TRUE)

comp_key <- fread(KEY_COMPOUNDS)                                        # blind_compound_id -> real_compound
sel <- fread(file.path(ROOT, ".atpmm_private", "blinded_named_window", "named_window_selector_PRIVATE.csv"))
sel_map <- sel[, .(analysis_id, real_window_label = requested_window_label_private, real_name)]

# attach real labels WITHOUT modifying any existing column; assert invariance.
annotate <- function(dt, out_name) {
  base <- copy(dt)
  x <- copy(dt)
  if ("blind_compound_id" %in% names(x)) x <- merge(x, comp_key, by = "blind_compound_id", all.x = TRUE, sort = FALSE)
  if ("analysis_id" %in% names(x)) x <- merge(x, sel_map, by = "analysis_id", all.x = TRUE, sort = FALSE)
  # invariance check: every original column identical (same order, same values)
  common <- intersect(names(base), names(x))
  setcolorder(x, c(names(base), setdiff(names(x), names(base))))
  for (cc in names(base)) if (!identical(base[[cc]], x[[cc]]))
    STOP("internal annotation changed a non-label column '%s' in %s", cc, out_name)
  fwrite(x, file.path(INTERNAL_UNBLINDED, out_name))   # internal (gitignored); plain fwrite (real names allowed)
  invisible(x)
}

annotate(fread(file.path(PUB, "all_compound_conclusions_v2.csv")), "all_compound_conclusions_v2_UNBLINDED.csv")
annotate(fread(file.path(PUB, "v2_vs_v1_conclusion_comparison.csv")), "v2_vs_v1_conclusion_comparison_UNBLINDED.csv")
annotate(fread(file.path(PUB, "entropy_endpoint_co_response_v2.csv")), "entropy_endpoint_co_response_v2_UNBLINDED.csv")
annotate(fread(file.path(PUB, "heterogeneity_flags_by_window_v2.csv")), "heterogeneity_flags_by_window_v2_UNBLINDED.csv")
annotate(fread(file.path(PUB, "requested_window_inventory_v2.csv")), "requested_window_inventory_v2_UNBLINDED.csv")
annotate(fread(file.path(PUB, "local_slope_ratios_by_endpoint_family_v2.csv")), "local_slope_ratios_by_endpoint_family_v2_UNBLINDED.csv")

readme <- c(
  "# INTERNAL UNBLINDED REVIEW PACKAGE - v2 clean cells",
  "",
  "**Gitignored. Never commit / never ship.** These files are the blinded v2 public deliverables with",
  "REAL compound and window names attached as LABEL-ONLY columns (`real_compound`, `real_name`,",
  "`real_window_label`). Real names are labels only: they do NOT change any threshold, window, gate,",
  "classification, slope, Fieller ratio, or evidence level. `v2_07_internal_unblinded.R` asserts that",
  "every non-label column is byte-identical to the blinded source before writing.",
  "",
  "Scientific posture is unchanged: descriptive, blinded co-response; NOT causal mediation. The ATeam",
  "reporter-signal sign is a mathematical property only (never ATP production / depletion).",
  "",
  "## Compound decode (reused from the v1 key, so Compound_NN is identical to v1)",
  paste0("- ", comp_key[order(blind_compound_id), sprintf("%s = %s", blind_compound_id, real_compound)]),
  "",
  "## Named-window decode",
  paste0("- ", sel_map[order(analysis_id), sprintf("%s = %s (%s)", analysis_id, real_name, real_window_label)]),
  "",
  "## Files",
  "- all_compound_conclusions_v2_UNBLINDED.csv",
  "- local_slope_ratios_by_endpoint_family_v2_UNBLINDED.csv",
  "- v2_vs_v1_conclusion_comparison_UNBLINDED.csv",
  "- entropy_endpoint_co_response_v2_UNBLINDED.csv",
  "- heterogeneity_flags_by_window_v2_UNBLINDED.csv",
  "- requested_window_inventory_v2_UNBLINDED.csv",
  "- well_real_name_map_v2.csv (surrogate well_id <-> row_id / Well Label / Barcode / Position Name / real compound)")
writeLines(readme, file.path(INTERNAL_UNBLINDED, "README_INTERNAL.md"))

cat(sprintf("[v2_07] wrote %d unblinded internal files to %s\n",
            length(list.files(INTERNAL_UNBLINDED)), "results/blinded_named_window_single_cell_v2_clean_cells/internal_unblinded_review_package/"))
cat("[v2_07] label-invariance assertions passed (real names never altered a data column).\n")
cat("[v2_07] DONE\n")

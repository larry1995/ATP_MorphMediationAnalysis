#!/usr/bin/env Rscript
# v2_run_all.R
# Reproducible end-to-end driver for the v2 clean-cells named-window rebuild.
# Honors --root= / ATPMM_ROOT. Runs each stage in its own Rscript so a failure
# stops the pipeline with a clear message. Outputs under
# results/blinded_named_window_single_cell_v2_clean_cells/ (public, blinded) and
# .../internal_unblinded_review_package/ (gitignored, real-name labels).
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
root_arg <- grep("^--root=", commandArgs(TRUE), value = TRUE)
stages <- c("v2_01_build_cell_table", "v2_02_build_well_summary", "v2_03_named_window_analysis",
            "v2_04_heterogeneity", "v2_05_figures", "v2_06_compare_to_v1",
            "v2_07_internal_unblinded", "v2_08_verify")
for (s in stages) {
  cat(sprintf("\n===== %s =====\n", s))
  code <- system2("Rscript", c(shQuote(file.path(sd, paste0(s, ".R"))), root_arg))
  if (code != 0L) stop(sprintf("stage %s failed (exit %d)", s, code), call. = FALSE)
}
cat("\n===== v2 clean-cells pipeline complete =====\n")

#!/usr/bin/env Rscript
# exp_run_all.R — reproducible driver for the expanded compound/window extension.
# Honors --root= / ATPMM_ROOT. Requires the strict v2 well_summary_v2_clean_cells.rds
# (run scripts/blinded_named_window/v2_run_all.R first).
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
root_arg <- grep("^--root=", commandArgs(TRUE), value = TRUE)
stages <- c("exp_01_manifest_and_availability", "exp_02_effect_space", "exp_03_models",
            "exp_04_figures", "exp_05_qc_figures", "exp_08_relaxation_and_dotplots",
            "exp_09_endpoint_families", "exp_06_internal_report_verify", "exp_07_build_update_v2")
for (s in stages) {
  cat(sprintf("\n===== %s =====\n", s))
  code <- system2("Rscript", c(shQuote(file.path(sd, paste0(s, ".R"))), root_arg))
  if (code != 0L) stop(sprintf("stage %s failed (exit %d)", s, code), call. = FALSE)
}
cat("\n===== expanded compound/window pipeline complete =====\n")

#!/usr/bin/env Rscript
# Active blinded preprocessing runner. Runs only Phases 00-03 and intentionally
# has no target for legacy, post-unblinded, or Phase 04+ scientific classification.

args0 <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", args0, value = TRUE)[1])
if (is.na(script_path) || !nzchar(script_path)) stop("Cannot resolve runner path", call. = FALSE)
script_dir <- dirname(normalizePath(script_path, mustWork = TRUE))

phase_files <- file.path(script_dir, sprintf("%02d_%s.R", 0:3, c(
  "validate_inputs",
  "create_blinded_manifest",
  "build_cell_table",
  "build_well_summaries"
)))
if (!all(file.exists(phase_files))) {
  stop("Missing active Phase 00-03 script(s): ", paste(phase_files[!file.exists(phase_files)], collapse = ", "),
       call. = FALSE)
}
if (any(grepl("legacy|post_unblinded", phase_files, ignore.case = TRUE))) {
  stop("Runner may not execute quarantined scripts", call. = FALSE)
}

pass_args <- commandArgs(TRUE)
rscript <- file.path(R.home("bin"), "Rscript")
for (phase in phase_files) {
  message("[run_phase_00_03] ", basename(phase))
  status <- system2(rscript, c(shQuote(phase), pass_args))
  if (!identical(status, 0L)) stop("Phase failed: ", basename(phase), call. = FALSE)
}
message("[run_phase_00_03] complete")

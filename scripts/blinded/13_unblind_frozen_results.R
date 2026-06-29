#!/usr/bin/env Rscript
# 13_unblind_frozen_results.R — BLINDED ANALYSIS (plan PHASE 13): FREEZE the blinded analysis, then HAND OFF the
# unblind. This script has two parts separated by the data firewall:
#   FREEZE (blinded-safe, run here): checksum every blinded artifact (scripts, result tables, figures, report),
#     record the seed + R version + git HEAD, and write an integrity manifest. This pins the prespecification so the
#     blinded mathematical results are immutable BEFORE any identity is merged.
#   UNBLIND (firewall crossing, NOT run here): merging the private decode key (Compound_NN -> real identity) requires
#     the key, which the blinded analysis must never read. This script refuses to unblind without an explicitly
#     key-holder-provided key path and prints the handoff steps; the merge writes only to results/post_unblinded/ and
#     never overwrites the frozen blinded results. Post-unblinding biological interpretation stays separate.
#
# FIREWALL: sources ONLY _common_public.R; the FREEZE reads ONLY public results/blinded/* + the blinded scripts and
# computes checksums. It never reads a private key or source metadata.

source("/opt/GitHub/ATP_MorphMediationAnalysis/scripts/blinded/_common_public.R")
SCRIPT <- "13_unblind_frozen_results"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")
BLINDED_DIR <- file.path(ROOT, "scripts", "blinded")

# ---- FREEZE: enumerate every blinded artifact (deterministic order), checksum, write the integrity manifest ----
scripts_R <- list.files(BLINDED_DIR, pattern = "\\.R$", full.names = TRUE)
result_csv <- list.files(OUT, pattern = "\\.csv$", full.names = TRUE)              # OUT-level only (not logs/, not figures/)
result_rds <- list.files(OUT, pattern = "\\.rds$", full.names = TRUE)              # the blinded cell table
figure_png <- list.files(file.path(OUT, "figures"), pattern = "\\.png$", full.names = TRUE)
report_md  <- file.path(OUT, "BLINDED_SUMMARY.md")
phase0003  <- file.path(OUT, "PHASE_00_03_ARTIFACT_HASHES.sha256")
candidates <- c(scripts_R, result_csv, result_rds, figure_png, report_md, phase0003)
files <- sort(unique(candidates[file.exists(candidates)]))
assert_or_stop(length(files) >= 25L, sprintf("freeze found only %d artifacts — pipeline incomplete?", length(files)))

sha_lines <- system2("sha256sum", shQuote(files), stdout = TRUE, stderr = TRUE)
assert_or_stop(length(sha_lines) == length(files) && !any(grepl("No such file|cannot", sha_lines)),
               "sha256sum failed for a freeze artifact")
# normalize to repo-relative paths so the manifest is location-stable for `sha256sum -c`
sha_rel <- vapply(sha_lines, function(ln) sub(paste0("  ", ROOT, "/?"), "  ", ln, fixed = FALSE), character(1))
freeze_manifest <- file.path(OUT, "BLINDED_FREEZE.sha256")
writeLines(sha_rel, guard_write_path(freeze_manifest))

git_head <- tryCatch(system2("git", c("-C", ROOT, "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE), error = function(e) NA_character_)
n_by_kind <- sprintf("scripts=%d result_csv=%d result_rds=%d figures=%d report=%d phase00-03_hash=%d",
                     length(scripts_R), length(result_csv), length(result_rds), length(figure_png), as.integer(file.exists(report_md)), as.integer(file.exists(phase0003)))
meta <- c("# Blinded analysis FREEZE metadata",
          sprintf("pipeline_seed: %d", PIPE_SEED),
          sprintf("R_version: %s", R.version.string),
          sprintf("git_HEAD: %s", if (length(git_head)) git_head[1] else "uncommitted"),
          sprintf("frozen_artifacts: %d (%s)", length(files), n_by_kind),
          sprintf("expected_dims: cells=%d wells=%d plates=%d conditions=%d", EXPECT$n_cells, EXPECT$n_wells, EXPECT$n_plates, EXPECT$n_conditions),
          "integrity: verify with `sha256sum -c results/blinded/BLINDED_FREEZE.sha256` from the repo root.",
          "note: the blinded scripts may be git-untracked; the checksum manifest pins the prespecification until a commit is made.",
          "figures: PNG bytes may vary across renderers (Cairo); the manifest pins THIS render of the figures.")
writeLines(meta, guard_write_path(file.path(OUT, "BLINDED_FREEZE_META.txt")))

cat("\n== FREEZE COMPLETE ==\n")
cat(sprintf("frozen %d blinded artifacts (%s)\n", length(files), n_by_kind))
cat(sprintf("integrity manifest: results/blinded/BLINDED_FREEZE.sha256\nseed=%d | git_HEAD=%s\n",
            PIPE_SEED, if (length(git_head)) git_head[1] else "uncommitted"))

# ---- UNBLIND: firewall crossing — performed by a key-holder, NOT by the blinded analysis ----
KEY <- Sys.getenv("ATPMM_UNBLIND_KEY", unset = "")
if (!nzchar(KEY) || !file.exists(KEY)) {
  cat("\n== UNBLIND NOT PERFORMED (no private key; blinded analysis does not read the key) ==\n")
  cat("The blinded result tables, transition windows, classifications, report and figures are now frozen.\n")
  cat("To unblind (key-holder only, AFTER the freeze):\n")
  cat("  1. Verify immutability:  sha256sum -c results/blinded/BLINDED_FREEZE.sha256   (every line must pass)\n")
  cat("  2. Provide the private decode key:  export ATPMM_UNBLIND_KEY=<path to the blind_compound_id -> identity map>\n")
  cat("  3. Re-run this script as the key-holder. The merge writes ONLY to results/post_unblinded/ and never edits the\n")
  cat("     frozen blinded results. Keep post-unblinding biological interpretation separate from the blinded math.\n")
  log_line(SCRIPT, sprintf("FREEZE complete (%d artifacts); UNBLIND withheld (no key) — handoff printed", length(files)))
} else {
  # A key path was supplied -> key-holder context. The blinded build never reaches this branch (it sets no key).
  # The key-holder performs the merge here, against a verified freeze, writing to results/post_unblinded/ only:
  #   stopifnot(freeze verifies);  key <- fread(KEY);  merge(blinded result tables, key, by="blind_compound_id");
  #   safe-write to results/post_unblinded/unblinded_*.csv;  blinded results remain immutable.
  stop("UNBLIND requested: re-run under a key-holder workflow that first verifies BLINDED_FREEZE.sha256, then merges the key to results/post_unblinded/. The blinded analysis does not execute the key merge.", call. = FALSE)
}
cat("\n== PHASE 13 (freeze + unblind handoff) PASSED ==\n")

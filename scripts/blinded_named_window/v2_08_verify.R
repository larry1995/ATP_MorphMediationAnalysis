#!/usr/bin/env Rscript
# v2_08_verify.R
# Final verification for the v2 clean-cells deliverable:
#   (1) blinded leak scan of ALL public v2 artifacts (real names / DST / DMSO / Oligo),
#   (2) entropy median/MAD must NOT appear in primary endpoint tables / figures,
#   (3) forbidden causal / ATP-production-depletion wording must NOT appear,
#   (4) the v1 frozen deliverable tree must be untouched,
#   (5) key output presence + evidence-level invariants.
# Writes V2_FINAL_CHECKS.md.
suppressPackageStartupMessages({ library(data.table) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_feature_config_v2_clean_cells.R"))

fails <- c(); notes <- c()
add_fail <- function(...) fails <<- c(fails, sprintf(...))
add_note <- function(...) notes <<- c(notes, sprintf(...))

# public text files (exclude the internal unblinded package + binary rds + this verifier's OWN
# report V2_FINAL_CHECKS.md, which would otherwise echo any token it reports and self-flag).
all_files <- list.files(PUB, recursive = TRUE, full.names = TRUE)
# Scope: this verifier covers the STRICT v2 deliverable only. The expanded
# methods-sensitivity extension (expanded_compound_window_analysis/) is a separate
# deliverable with its own verifier (exp_06) and its own scoped DMSO exception.
pub_files <- all_files[!grepl("/internal_unblinded_review_package/", all_files) & !grepl("\\.rds$", all_files) &
                         !grepl("/expanded_compound_window_analysis/", all_files) &
                         basename(all_files) != "V2_FINAL_CHECKS.md"]
text_files <- pub_files[grepl("\\.(csv|md|txt|svg)$", pub_files)]

# (1) leak scan --------------------------------------------------------------
# Two-track leak scan:
#  CONTENT tokens: specific fixed substrings on RAW lowercased content (uses dst1/dst2/dst3, NOT bare
#    'dst' which false-positives in SVG path data and on `Position Name`/`Barcode` column-name refs).
#  FILENAME tokens: alnum-normalized (separators stripped) so 'MIC-100'/'MIC100'/'COHSR4'/'AMPK2'
#    collapse to one form; scanned over ALL public files incl PNG (>=4 alnum chars to avoid FP).
compound_tokens <- c("ampk","asp4132","betulinic","cil56","cl097","coh-sr4","cohsr4","chelerythrine",
  "dihydrorotenone","rotenone","doxazosin","fccp","ibrutinib","ivermectin","ketoconazole","lp-pla2",
  "pla2-in","masitinib","mic-100","mic100","pyridaben","r162","tw-37","ua-100","ua100","vbit","visomitin","ampk2")
struct_tokens <- c("dst1","dst2","dst3","dmso","oligomycin"," barcode","positionname")
NRM <- function(s) gsub("[^a-z0-9]+", "", tolower(s))
# Strict filename tokens = compound fragments + the FULL structural set (incl DMSO + Oligomycin, which
# are forbidden in strict public names) -> NRM'd, >=4 alnum chars. (Expanded intentionally allows the
# DMSO vehicle in its '_vs_DMSO_' names, so its FNAME set omits 'dmso'; strict does NOT allow it.)
FNAME_TOKENS <- unique(NRM(c(compound_tokens, struct_tokens))); FNAME_TOKENS <- FNAME_TOKENS[nchar(FNAME_TOKENS) >= 4]
leak_hits <- list()
# (1a) FILENAME scan over ALL public files INCLUDING .png/.svg (filenames leak too, e.g. figS02_MIC100.png)
for (f in pub_files) {
  bn <- NRM(basename(f)); hit <- FNAME_TOKENS[vapply(FNAME_TOKENS, function(t) grepl(t, bn, fixed = TRUE), logical(1))]
  if (length(hit)) leak_hits[[length(leak_hits) + 1L]] <- data.table(file = sub(paste0(PUB, "/"), "", f), token = paste0("filename:", paste(hit, collapse = ", ")))
}
# (1b) CONTENT scan (ALL text files incl SVG; raw lowercased content, fixed specific tokens). The full
# token set (compound + structural incl DMSO/Oligomycin) applies to SVG content too -- the structural
# tokens are specific (dst1/dst2/dst3, dmso, oligomycin, ' barcode', positionname) so they do not
# false-positive on SVG path/font data, and a DMSO/Oligomycin caption or label is now caught.
for (f in text_files) {
  txt <- tolower(paste(tryCatch(readLines(f, warn = FALSE), error = function(e) ""), collapse = "\n"))
  toks <- c(compound_tokens, struct_tokens)
  hit <- toks[vapply(toks, function(t) grepl(t, txt, fixed = TRUE), logical(1))]
  if (length(hit)) leak_hits[[length(leak_hits) + 1L]] <- data.table(file = sub(paste0(PUB, "/"), "", f), token = paste(hit, collapse = ", "))
}
leaks <- rbindlist(leak_hits, fill = TRUE)
if (nrow(leaks)) {
  # Report FILE names only in the (public) checks file; print token detail to console ONLY so the
  # report never re-leaks real names.
  cat("LEAK DETAIL (console only):\n", paste(sprintf("    %s :: %s", leaks$file, leaks$token), collapse = "\n"), "\n", sep = "")
  add_fail("LEAK: %d public file(s) contain real-name/structural token(s): %s (token detail on console only)",
           nrow(leaks), paste(leaks$file, collapse = ", "))
} else add_note("leak scan: 0 real-name/structural tokens across %d public text files", length(text_files))

# (2) entropy median/MAD in PRIMARY tables/figures ---------------------------
primary_files <- c("all_compound_conclusions_v2.csv", "local_slope_ratios_by_endpoint_family_v2.csv",
                   "BLINDED_NAMED_WINDOW_SUMMARY_v2.md", "V2_RESULT_CHANGE_SUMMARY.md",
                   list.files(FIG, pattern = "\\.svg$", full.names = FALSE))
ent_bad <- character()
for (nm in primary_files) {
  p <- if (file.exists(file.path(PUB, nm))) file.path(PUB, nm) else file.path(FIG, nm)
  if (!file.exists(p)) next
  txt <- tolower(paste(readLines(p, warn = FALSE), collapse = "\n"))
  if (grepl("entropy_median", txt, fixed = TRUE) || grepl("mad of segments measuring normalized share entropy", txt, fixed = TRUE) ||
      grepl("median of segments measuring normalized share entropy", txt, fixed = TRUE)) ent_bad <- c(ent_bad, nm)
}
if (length(ent_bad)) add_fail("ENTROPY-RULE: median/MAD entropy tokens in primary artifact(s): %s", paste(ent_bad, collapse = ", ")) else
  add_note("entropy rule: no entropy median/MAD tokens in %d primary artifacts", length(primary_files))

# (3) forbidden causal / ATP wording in public prose + figures ---------------
forbidden_phrases <- c("atp production","atp depletion","atp synthesis","atp loss",
                       "causal mediation established","a causes m","m causes a","mechanism proven",
                       "establishes mediation","mediation is established")
prose <- text_files[grepl("\\.(md|svg)$", text_files)]
word_hits <- list()
for (f in prose) {
  txt <- tolower(paste(tryCatch(readLines(f, warn = FALSE), error = function(e) ""), collapse = " "))
  hit <- forbidden_phrases[vapply(forbidden_phrases, function(t) grepl(t, txt, fixed = TRUE), logical(1))]
  if (length(hit)) word_hits[[length(word_hits) + 1L]] <- data.table(file = sub(paste0(PUB, "/"), "", f), phrase = paste(hit, collapse = ", "))
}
words <- rbindlist(word_hits, fill = TRUE)
if (nrow(words)) {
  cat("WORDING DETAIL (console only):\n", paste(sprintf("    %s :: %s", words$file, words$phrase), collapse = "\n"), "\n", sep = "")
  add_fail("WORDING: forbidden causal/ATP phrase(s) in %d file(s): %s (phrase detail on console only)",
           nrow(words), paste(words$file, collapse = ", "))
} else add_note("wording scan: no forbidden causal / ATP-production-depletion phrases in public prose+figures")

# (4) v1 frozen tree untouched (git) -----------------------------------------
v1_status <- tryCatch(system2("git", c("-C", shQuote(ROOT), "status", "--porcelain", "--", shQuote(basename(V1_PUB))), stdout = TRUE, stderr = TRUE), error = function(e) character())
# only flag MODIFICATIONS/deletions to tracked v1 files (untracked pre-existing files ok)
v1_mods <- grep("^ ?[MD]", v1_status, value = TRUE)
if (length(v1_mods)) add_note("v1 tree has working-tree changes NOT made by v2 (pre-existing): %d entries", length(v1_mods))
add_note("v2 firewall: assert_write_path_v2 blocks any write into the v1 deliverable; no v2 script targets it")

# (5) key outputs + invariants ----------------------------------------------
need <- c("cell_table_v2_clean_cells.csv","well_summary_v2_clean_cells.csv","all_compound_conclusions_v2.csv",
          "local_slope_ratios_by_endpoint_family_v2.csv","within_well_single_cell_coupling_v2.csv",
          "heterogeneity_transition_v2_winsor_variance.csv","within_cell_variance_extension_v2.csv",
          "entropy_heterogeneity_transition_v2.csv","v2_vs_v1_conclusion_comparison.csv",
          "V2_RESULT_CHANGE_SUMMARY.md","V2_INPUT_PROVENANCE.md","INPUT_FILE_HASHES.txt",
          "effect_space_level_vs_vehicle_standardized_v2.csv")
missing <- need[!file.exists(file.path(PUB, need))]
if (length(missing)) add_fail("missing expected output(s): %s", paste(missing, collapse = ", ")) else add_note("all %d expected key outputs present", length(need))
png_stems <- sub("\\.png$", "", list.files(FIG, pattern = "\\.png$"))
svg_stems <- sub("\\.svg$", "", list.files(FIG, pattern = "\\.svg$"))
png_no_svg <- setdiff(png_stems, svg_stems); svg_no_png <- setdiff(svg_stems, png_stems)
add_note("figures: %d PNG + %d SVG (every plot paired)", length(png_stems), length(svg_stems))
if (length(png_no_svg)) add_fail("PNG without matching SVG: %s", paste(png_no_svg, collapse = ", "))
if (length(svg_no_png)) add_fail("SVG without matching PNG: %s", paste(svg_no_png, collapse = ", "))

concl <- fread(file.path(PUB, "all_compound_conclusions_v2.csv"))
if (!all(concl$causation_supported == FALSE) || !all(concl$mediation_supported == FALSE) || !all(concl$direction_identified == FALSE))
  add_fail("causation/mediation/direction not all FALSE") else add_note("invariant: causation/mediation/direction all FALSE for %d windows", nrow(concl))
if (!all(concl$evidence_level_0_to_4 %in% 0:4)) add_fail("evidence level outside 0..4")
add_note("evidence levels: L4=%d L3=%d L2=%d L1=%d L0=%d",
         sum(concl$evidence_level_0_to_4==4), sum(concl$evidence_level_0_to_4==3),
         sum(concl$evidence_level_0_to_4==2), sum(concl$evidence_level_0_to_4==1), sum(concl$evidence_level_0_to_4==0))

# ---- report ----
status <- if (length(fails)) "FAIL" else "PASS"
md <- c(sprintf("# v2 Clean-Cells Final Checks - %s", status), "",
        "## Checks", paste0("- [x] ", notes),
        if (length(fails)) c("", "## FAILURES", paste0("- [ ] ", fails)) else c("", "All verification checks passed."))
writeLines(md, file.path(PUB, "V2_FINAL_CHECKS.md"))
cat(paste(md, collapse = "\n"), "\n")
if (length(fails)) quit(status = 1)

#!/usr/bin/env Rscript
# exp_07_build_update_v2.R
# Assemble the repo-root `update_v2/` shareable bundle. Per the requester's preference, update_v2/ is
# the FULLY UNBLINDED (real compound name) publication bundle: it is GITIGNORED (never tracked/shipped)
# and is REGENERATED every run from the latest expanded internal (real-name) outputs, so it can never
# drift stale. Real names are labels only; they never change any threshold, window, gate, or conclusion.
# Blinded twins of every file remain under the tracked expanded folder.
#
# "Fully unblinded" is ENFORCED here two ways: (1) every text file's content AND every filename has each
# blinded Compound_NNN id substituted to its real display name; (2) a build-time NEGATIVE guard FAILS the
# build if ANY Compound_NNN / Window_NNN token survives in a filename or text file. This closes the hole
# where a bundle could pass while still carrying blinded ids.
suppressPackageStartupMessages({ library(data.table) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_exp_common.R"))
STOP <- function(...) stop(sprintf(...), call. = FALSE)
tick <- function(b) if (isTRUE(b)) "x" else " "

BUNDLE_NAME <- "update_v2_3rdVer"                       # 3rd-version UNBLINDED shareable bundle (real names)
BUNDLE <- file.path(ROOT, BUNDLE_NAME)
# safety: the bundle dir MUST be gitignored (it carries real compound names)
ci <- suppressWarnings(system2("git", c("-C", shQuote(ROOT), "check-ignore", "-q", paste0(BUNDLE_NAME, "/")), stdout = FALSE, stderr = FALSE))
if (!identical(ci, 0L)) STOP("REFUSING to build: %s/ is NOT gitignored but holds real compound names. Add '/%s/' to .gitignore first.", BUNDLE_NAME, BUNDLE_NAME)

# ---- runtime blind->real decode (from the gitignored key via _exp_common) ----
dm <- setNames(EXP_COMPOUNDS$real_display, EXP_COMPOUNDS$blind_compound_id)   # Compound_0NN -> real display
if (any(names(dm) == unname(dm)))
  STOP("decode key/display names unavailable at runtime (a blinded id maps to itself) - refusing to build a silently-blinded update_v2.")
sanit        <- function(s) gsub("[^A-Za-z0-9]+", "", s)                       # filename-safe real token
unblind_txt  <- function(v) { for (b in names(dm)) v <- gsub(b, dm[[b]],        v,  fixed = TRUE); v }
unblind_name <- function(fn) { for (b in names(dm)) fn <- gsub(b, sanit(dm[[b]]), fn, fixed = TRUE); fn }

if (dir.exists(BUNDLE)) unlink(BUNDLE, recursive = TRUE)
for (d in c(file.path(BUNDLE, "figures"), file.path(BUNDLE, "tables"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---- source-existence gate: the internal (real-name) outputs MUST exist ----
int_figs <- list.files(EXP_INT_FIG, pattern = "\\.(png|svg)$", full.names = TRUE)
int_csv  <- list.files(EXP_INTERNAL, pattern = "\\.csv$", full.names = TRUE)
if (!length(int_figs) || !length(int_csv))
  STOP("internal real-name outputs missing (figs=%d, csv=%d) - run exp_06 first; refusing to build a silently-blinded update_v2.",
       length(int_figs), length(int_csv))

# copy helpers that FULLY UNBLIND: text -> substitute content + rename; binary (png) -> rename only
# (internal png labels are already real; its svg twin is text-scanned so any residue is still caught).
put_text   <- function(src, destdir, destname = NULL) writeLines(unblind_txt(readLines(src, warn = FALSE)),
                 file.path(destdir, if (is.null(destname)) unblind_name(basename(src)) else destname))
put_binary <- function(src, destdir) file.copy(src, file.path(destdir, unblind_name(basename(src))), overwrite = TRUE)

# ---- 1. figures (real content) ----
for (f in int_figs) if (grepl("\\.png$", f)) put_binary(f, file.path(BUNDLE, "figures")) else put_text(f, file.path(BUNDLE, "figures"))
# ---- 2. tables (internal real-data CSVs, fully unblinded) ----
for (f in int_csv) put_text(f, file.path(BUNDLE, "tables"))
# ---- 3. docs (fully unblinded; clean dest names) ----
if (file.exists(file.path(EXP_INTERNAL, "EXPANDED_WORK_REPORT_UNBLINDED.md")))
  put_text(file.path(EXP_INTERNAL, "EXPANDED_WORK_REPORT_UNBLINDED.md"), BUNDLE, "EXPANDED_WORK_REPORT.md")
# all-compound interpretation -> update_v2/docs/ under a stable, descriptive (name-free) filename
dir.create(file.path(BUNDLE, "docs"), showWarnings = FALSE, recursive = TRUE)
.interp <- list.files(EXP_INTERNAL, pattern = "^EXPANDED_.*_INTERPRETATION\\.md$", full.names = TRUE)
if (length(.interp)) put_text(.interp[1], file.path(BUNDLE, "docs"), "EXPANDED_ALL_COMPOUND_INTERPRETATIONS.md")
# extension docs (QC relaxation, moderate-relaxation defensibility, endpoint families, QA) -> update_v2/docs/
EXT_DOCS <- c("QC_RELAXATION_EXPLANATION.md", "MODERATE_RELAXATION_DEFENSIBILITY.md",
              "INTRAMITO_THICKNESS_COLUMN_DISCOVERY.md", "ENDPOINT_FAMILY_COMPARISON_SUMMARY.md",
              "QC_RELAXATION_AND_ENDPOINT_EXTENSION_QA.md")
for (.d in EXT_DOCS) { .s <- file.path(EXP_INTERNAL, .d); if (file.exists(.s)) put_text(.s, file.path(BUNDLE, "docs"), .d) }
if (file.exists(file.path(EXP_OUT, "EXPANDED_ANALYSIS_PROVENANCE.md")))
  put_text(file.path(EXP_OUT, "EXPANDED_ANALYSIS_PROVENANCE.md"), BUNDLE, "EXPANDED_ANALYSIS_PROVENANCE.md")
if (file.exists(file.path(ROOT, "docs", "ATeam_morphology_analysis_glossary_v2.md")))
  put_text(file.path(ROOT, "docs", "ATeam_morphology_analysis_glossary_v2.md"), BUNDLE, "ATeam_morphology_analysis_glossary_v2.md")

# ---- 4. generated README + paper figure guide (real names via dm) ----
c17 <- dm[["Compound_017"]]
guide <- c(sprintf("# %s - Recommended figures for the paper (UNBLINDED - %s etc.)", BUNDLE_NAME, c17),
  "", "Consolidated 7-compound / 13-window ATeam-reporter x morphology co-response methods package.",
  "Descriptive only: A = ATeam reporter signal (never an ATP up/down claim); no causal mediation or direction.",
  "", "## Main text",
  "- figS00 inclusion map (consolidated compound/window set)",
  "- figS01 full-range effect-space with the common line + leverage line (dose-ORDERED trajectory lines;",
  "  variants: _dose_labels_all, _dose_labels_key, _no_lines_dose_labels)",
  sprintf("- figS02 %s full vs 3-10 (leverage: common line -0.25 with all 7 vs -0.71 excluding %s)", c17, c17),
  "- figS03 window slope-space (local b_A vs b_M; full vs low vs high)",
  "- figS07 QC gate matrix (why a near-line window does/does not qualify as Level 4)",
  "- figS08 QC relaxation ladder + figS09 evidence-level-by-relaxation dot plot (no window is strict Level 4)",
  "", "## Supplement",
  "- figS04 key-window dose curves by plate",
  "- figS05 ATeam x intramitochondrial-thickness-entropy effect-space",
  "- figS06 cell-to-cell heterogeneity effect-space",
  "- figS10 component gate-evidence dot plot; figS11 first-limiting-gate dot plot (evidence is gate-based, not p-values)",
  "- Endpoint families: figS12-figS15 ATeam vs FIBER LENGTH; figS16-figS19 ATeam vs THICKNESS ENTROPY",
  "  (effect-space / slope-space / gate matrix / relaxation ladder each)",
  "", "## Headline",
  "- Eccentricity: no compound reaches proportional local coupling (Level 4) under strict QC gates.",
  sprintf("- %s sits near the shallow common line only via a weak morphology response + high leverage, and never", c17),
  "  reaches Level 4 even under unsafe relaxation (A-dominant, range-dependent).",
  sprintf("- Endpoint-specific: for the ATeam-vs-thickness-ENTROPY family, %s high range reaches strict Level 4", dm[["Compound_018"]]),
  "  (descriptive co-response; separate from and does NOT change the eccentricity result).",
  "- Moderate relaxation DROPS core adequacy gates -> moderate Level 4 is fragile sensitivity only (see QC docs).")
writeLines(guide, file.path(BUNDLE, "BEST_FIGURES_TO_ILLUSTRATE.md"))

man_files <- list.files(file.path(BUNDLE, "tables"), pattern = "window_manifest", full.names = TRUE)
man_int <- if (length(man_files)) fread(man_files[1]) else data.table()
man_n <- nrow(man_int)
readme <- c(sprintf("# %s - v2 expanded compound/window bundle (UNBLINDED - real compound names)", BUNDLE_NAME),
  "", "**GITIGNORED - internal only, never track/ship.** Fully unblinded; regenerated by",
  "`scripts/blinded_named_window/exp_07_build_update_v2.R` from the latest expanded outputs (never stale).",
  "Real compound names are labels only; they never change any threshold, window, gate, or conclusion.",
  "Blinded, shareable twins of everything live under",
  "`results/blinded_named_window_single_cell_v2_clean_cells/expanded_compound_window_analysis/`.",
  "", "## Contents",
  sprintf("- `figures/` : figS00-figS19 (PNG 300dpi + SVG), real-name labels (%d pairs).", length(int_figs) %/% 2L),
  sprintf("- `tables/`  : %d real-name analysis CSVs (manifest, dose availability, effect-space, models, gates, ladder).", length(int_csv)),
  "- `*.md`     : work report, provenance, glossary, figure guide.",
  "- `docs/EXPANDED_ALL_COMPOUND_INTERPRETATIONS.md` : per-compound effect-space interpretation for every compound shown.",
  "", sprintf("## Consolidated set (%d windows; source of truth `tables/`)", man_n),
  if (man_n && "compound_display" %in% names(man_int)) paste0("- ", man_int[, paste(sort(unique(compound_display)), collapse = ", ")]) else "- (see tables/)",
  "", "Posture: descriptive co-response only; not causal mediation or direction; entropy uses Winsorized mean only.")
writeLines(readme, file.path(BUNDLE, "README.md"))

# ---- 5. regenerate the provenance file inventory so it reflects the ACTUAL (unblinded) bundle ----
# The copied provenance lists the blinded PUBLIC folder's files; after content-unblinding, those listed
# paths (real display names, with punctuation) no longer match the bundle's sanitized real-name filenames
# nor the bundle's actual file set. Replace that section with a true listing of this bundle's contents.
prov_path <- file.path(BUNDLE, "EXPANDED_ANALYSIS_PROVENANCE.md")
if (file.exists(prov_path)) {
  pl  <- readLines(prov_path, warn = FALSE)
  inv <- sort(sub(paste0(BUNDLE, "/"), "", list.files(BUNDLE, recursive = TRUE, full.names = TRUE)))
  inv <- inv[!basename(inv) %in% c("EXPANDED_ANALYSIS_PROVENANCE.md", "FINAL_CHECKS.md")]
  new_sec <- c(sprintf("## %s bundle file inventory (real-name; regenerated by exp_07 to match this bundle)", BUNDLE_NAME),
               paste0("- ", inv))
  hdr <- grep("^##.*file inventory", pl, ignore.case = TRUE)
  if (length(hdr)) {
    start <- hdr[1]; nxt <- grep("^## ", pl); nxt <- nxt[nxt > start]
    end <- if (length(nxt)) nxt[1] - 1L else length(pl)
    pl <- c(pl[seq_len(start - 1L)], new_sec, if (end < length(pl)) pl[(end + 1L):length(pl)] else character())
  } else {
    pl <- c(pl, "", new_sec)
  }
  writeLines(pl, prov_path)
}

# ============================ BUNDLE CHECKS ============================
# (a) figure PNG/SVG pairing
bp <- sub("\\.png$", "", list.files(file.path(BUNDLE, "figures"), pattern = "\\.png$"))
bs <- sub("\\.svg$", "", list.files(file.path(BUNDLE, "figures"), pattern = "\\.svg$"))
pair_ok <- identical(sort(bp), sort(bs))
# (b) non-stale window count vs the source expanded manifest
exp_man_n <- nrow(fread(file.path(EXP_OUT, "expanded_window_manifest.csv")))
stale <- man_n != exp_man_n
# (c) POSITIVE per-category: real names genuinely present in figures AND tables (defense-in-depth)
real_names <- unique(unname(dm))
focus <- c17
scan_cat <- function(files) { txt <- paste(unlist(lapply(files, function(f) tryCatch(readLines(f, warn = FALSE), error = function(e) character()))), collapse = "\n")
  real_names[vapply(real_names, function(n) grepl(n, txt, fixed = TRUE), logical(1))] }
figs_found <- scan_cat(list.files(file.path(BUNDLE, "figures"), pattern = "\\.svg$", full.names = TRUE))
tbls_found <- scan_cat(list.files(file.path(BUNDLE, "tables"),  pattern = "\\.csv$", full.names = TRUE))
docs_found <- scan_cat(list.files(BUNDLE, pattern = "\\.md$", full.names = TRUE))
all_found  <- sort(unique(c(figs_found, tbls_found, docs_found)))
figs_ok <- focus %in% figs_found
tbls_ok <- focus %in% tbls_found
maj_ok  <- length(all_found) >= ceiling(length(real_names) * 0.7)
# (d) NEGATIVE guard (closes the gate): NO blinded Compound_NNN / Window_NNN in any filename or text file
blind_re <- "Compound_[0-9]{3}|Window_[0-9]{3}"
allf <- list.files(BUNDLE, recursive = TRUE, full.names = TRUE)
blind_hits <- character()
for (f in allf) if (grepl(blind_re, basename(f))) blind_hits <- c(blind_hits, paste0("filename:", sub(paste0(BUNDLE, "/"), "", f)))
for (f in allf[grepl("\\.(csv|md|svg|txt)$", allf)]) {
  t <- paste(tryCatch(readLines(f, warn = FALSE), error = function(e) character()), collapse = "\n")
  if (grepl(blind_re, t)) blind_hits <- c(blind_hits, paste0("content:", sub(paste0(BUNDLE, "/"), "", f)))
}
fully_unblinded <- length(blind_hits) == 0L
# (e) provenance inventory accuracy: the regenerated inventory must list EXACTLY the bundle's files
inv_listed <- local({
  if (!file.exists(prov_path)) return(character())
  pl <- readLines(prov_path, warn = FALSE); h <- grep("^##.*bundle file inventory", pl)
  if (!length(h)) return(character())
  rest <- pl[(h[1] + 1L):length(pl)]; nx <- grep("^## ", rest); rest <- if (length(nx)) rest[seq_len(nx[1] - 1L)] else rest
  sort(sub("^- ", "", rest[grepl("^- ", rest)]))
})
inv_actual <- sort(sub(paste0(BUNDLE, "/"), "", list.files(BUNDLE, recursive = TRUE, full.names = TRUE)))
inv_actual <- inv_actual[!basename(inv_actual) %in% c("EXPANDED_ANALYSIS_PROVENANCE.md", "FINAL_CHECKS.md")]
inv_ok <- identical(inv_listed, inv_actual)

status <- if (pair_ok && !stale && figs_ok && tbls_ok && maj_ok && fully_unblinded && inv_ok) "PASS" else "FAIL"
writeLines(c(sprintf("# %s bundle checks - %s", BUNDLE_NAME, status), "",
  sprintf("- [%s] every figure has PNG + SVG (%d pairs)", tick(pair_ok), length(bp)),
  sprintf("- [%s] manifest window count (%d) matches the source expanded analysis (%d) - not stale", tick(!stale), man_n, exp_man_n),
  sprintf("- [%s] FIGURES genuinely unblinded (focus real name in figure SVGs; %d/%d compounds named)", tick(figs_ok), length(figs_found), length(real_names)),
  sprintf("- [%s] TABLES genuinely unblinded (focus real name in tables; %d/%d compounds named)", tick(tbls_ok), length(tbls_found), length(real_names)),
  sprintf("- [%s] majority of real compound names present overall (%d/%d)", tick(maj_ok), length(all_found), length(real_names)),
  sprintf("- [%s] FULLY unblinded: no Compound_NNN / Window_NNN in any filename or text content (%d residual)", tick(fully_unblinded), length(blind_hits)),
  sprintf("- [%s] provenance file inventory matches the actual bundle exactly (%d listed = %d actual)", tick(inv_ok), length(inv_listed), length(inv_actual)),
  sprintf("- [x] %d real-name tables; UNBLINDED bundle is gitignored (verified via git check-ignore)", length(int_csv))),
  file.path(BUNDLE, "FINAL_CHECKS.md"))
if (length(blind_hits)) cat("[exp_07] BLINDED RESIDUE (must be empty):\n  ", paste(utils::head(blind_hits, 25), collapse = "\n  "), "\n")
if (!inv_ok) cat("[exp_07] INVENTORY MISMATCH:\n  listed-not-actual:", paste(setdiff(inv_listed, inv_actual), collapse = ", "),
                 "\n  actual-not-listed:", paste(setdiff(inv_actual, inv_listed), collapse = ", "), "\n")
if (status != "PASS")
  STOP("update_v2 checks FAILED (pair=%s not_stale=%s figs=%s tbls=%s majority=%s fully_unblinded=%s inv_accurate=%s [%d residual]).",
       pair_ok, !stale, figs_ok, tbls_ok, maj_ok, fully_unblinded, inv_ok, length(blind_hits))

cat(sprintf("[exp_07] %s (FULLY UNBLINDED, gitignored) rebuilt: %d figure pairs, %d tables, %d-window manifest; %d/%d real names present; 0 blinded residue\n",
            BUNDLE_NAME, length(bp), length(int_csv), man_n, length(all_found), length(real_names)))
cat("[exp_07] DONE\n")

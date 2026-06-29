#!/usr/bin/env Rscript
# 00_reconcile_inventory.R — BLINDED NAMED-WINDOW SINGLE-CELL analysis, Phases 0-3.
#
# This deliverable is DOWNSTREAM of the frozen blinded pipeline. Per the project owner's instruction, the spec's
# literal raw Phase 1/3 (re-load chronic-single-cell*.csv and rebuild blinding) is satisfied here by STRICT
# VERIFICATION and REUSE of the already-frozen canonical blinded cell table (results/blinded/02_cell_table.rds).
# A from-raw rebuild is a SEPARATE provenance audit, not a dependency of this named-window analysis.
#
#   Phase 0  protect the frozen bundle  -> verify BLINDED_FREEZE.sha256 (must be 52/52), record git + hashes.
#   Phase 1  verify canonical inputs    -> hash + schema + invariants + leak scan on the frozen cell table.
#   Phase 2  blinding QC + selector     -> verify manifest/landscape are blinded; TRUSTED private name->Compound_NN
#                                          selector builds the requested-window inventory (public blinded + private).
#   Phase 3  cell-table QC              -> per-feature QC, cross-checked against the frozen 02_cell_table_qc.csv.
#
# STOP CONDITIONS (no silent fallback to raw): hash mismatch, schema/row-count failure, or a public leak -> stop().
# WRITES ONLY to results/blinded_named_window_single_cell/ and private/blinded_named_window_single_cell/.
# results/blinded/ is treated strictly READ-ONLY.

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]),
                                   mustWork = TRUE))
source(file.path(script_dir, "_config.R"))
setwd(ROOT)                                    # so `sha256sum -c` resolves the manifest's repo-relative paths
set.seed(SEED)
STOP <- function(...) stop(sprintf(...), call. = FALSE)
sha256_of <- function(path) strsplit(trimws(system2("sha256sum", shQuote(path), stdout = TRUE)), "\\s+")[[1]][1]

RLOG <- file.path(PUB, "00_reconciliation_log.txt")
if (file.exists(RLOG)) unlink(RLOG)
rl <- function(...) log_append(RLOG, sprintf(...))
checks <- list()                               # accumulates Phase 1 validation rows
addchk <- function(check, expected, observed, pass)
  checks[[length(checks) + 1]] <<- data.table(check = check, expected = as.character(expected),
                                              observed = as.character(observed), pass = isTRUE(pass))

# =====================================================================================================================
# PHASE 0 — protect the frozen blinded discovery bundle (read-only)
# =====================================================================================================================
rl("# BLINDED NAMED-WINDOW SINGLE-CELL ANALYSIS — Phase 0-3 reconciliation log")
rl("generated_by: scripts/blinded_named_window/00_reconcile_inventory.R | seed=%d", SEED)
rl("R_version: %s", R.version.string)

git_head <- tryCatch(system2("git", c("-C", ROOT, "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE)[1],
                     error = function(e) NA_character_)
git_dirty <- tryCatch(system2("git", c("-C", ROOT, "status", "--porcelain", "results/blinded/"), stdout = TRUE),
                      error = function(e) character(0))
rl("git_HEAD: %s", git_head)
rl("git_status_results_blinded (A=staged-add by prior commit; absence of M/D = not modified): %d entries",
   length(git_dirty))

freeze_manifest <- file.path(ROOT, "results/blinded/BLINDED_FREEZE.sha256")
if (!file.exists(freeze_manifest)) STOP("PHASE 0 STOP: frozen bundle manifest missing: %s", freeze_manifest)
fcheck <- system2("sha256sum", c("-c", "results/blinded/BLINDED_FREEZE.sha256"), stdout = TRUE, stderr = TRUE)
n_ok   <- sum(grepl(": OK$", fcheck)); n_fail <- sum(grepl(": FAILED", fcheck))
n_lines <- length(readLines(freeze_manifest))
rl("frozen_bundle_verify: %d/%d OK, %d FAILED (manifest lists %d artifacts)", n_ok, n_lines, n_fail, n_lines)
if (n_ok != 52L || n_fail != 0L || n_lines != 52L)
  STOP("PHASE 0 STOP: frozen blinded bundle is NOT intact (%d/%d OK, %d FAILED). Refusing to proceed; the named-window analysis requires an intact freeze.", n_ok, n_lines, n_fail)
rl("frozen_bundle_status: INTACT 52/52 — results/blinded/ treated READ-ONLY; no frozen artifact is modified here.")

rl("")
rl("## Spec<->repo reconciliation (recorded per project-owner instruction):")
rl("Spec Phase 1/3 (literal) = raw load of chronic-single-cell*.csv + full rebuild of the blinding pipeline.")
rl("This deliverable Phase 1/3 = STRICT verification and reuse of the frozen canonical blinded cell table")
rl("  (results/blinded/02_cell_table.rds), because this named-window analysis is downstream of the already-")
rl("  validated frozen blinded pipeline. A from-raw rebuild is a SEPARATE provenance audit in its own output")
rl("  directory with a new freeze version, NOT a dependency of this analysis. No new anonymous mapping is created;")
rl("  the existing frozen blinded IDs (Compound_NN/Condition_NN/Plate_NN/W####/BG_NN) are preserved verbatim so")
rl("  these results stay comparable to the frozen discovery output.")
rl("")
rl("## Private-path firewall (decode map kept out of ship paths):")
rl("The spec's private/ output path is NOT gitignored in this repo, so name-bearing files there would be git-trackable.")
rl("Remapped: real-name selector spec + private outputs live under .atpmm_private/ (the repo's gitignored quarantine")
rl("  root); a defensive /private/ rule was also added to .gitignore. The tracked _config.R holds BLINDED window")
rl("  definitions only (no real names); the real<->blind map lives solely in .atpmm_private/blinded_named_window/.")
rl("  PRIV outputs: configured private companion outside the public output tree")
rl("")

# input hashes (recorded; cell-table hash is asserted in Phase 1)
input_files <- c(CELLS_RDS, MANIFEST, LAND_CSV, FLAGS_CSV)
rl("## Input hashes (reused frozen artifacts, read-only):")
for (f in input_files) rl("  %s  %s", sha256_of(f), sub(paste0(ROOT, "/"), "", f, fixed = TRUE))
cat(sprintf("[Phase 0] frozen bundle INTACT 52/52; git_HEAD=%s\n", git_head))

# =====================================================================================================================
# PHASE 1 — verify the canonical blinded cell table (hash, schema, invariants, leak scan)
# =====================================================================================================================
VLOG <- file.path(PUB, "01_input_validation_log.txt"); if (file.exists(VLOG)) unlink(VLOG)
vl <- function(...) log_append(VLOG, sprintf(...))
vl("# Phase 1 — verification of frozen canonical blinded cell table (results/blinded/02_cell_table.rds)")

# (1) hash must match the frozen freeze manifest line  -> STOP on mismatch
expect_hash <- {
  ln <- grep("results/blinded/02_cell_table.rds", readLines(freeze_manifest), value = TRUE, fixed = TRUE)
  if (!length(ln)) STOP("PHASE 1 STOP: 02_cell_table.rds not listed in the freeze manifest"); strsplit(trimws(ln), "\\s+")[[1]][1]
}
obs_hash <- sha256_of(CELLS_RDS)
addchk("cell_table_sha256_matches_freeze", expect_hash, obs_hash, identical(expect_hash, obs_hash))
vl("cell_table sha256 expected=%s observed=%s match=%s", expect_hash, obs_hash, identical(expect_hash, obs_hash))
if (!identical(expect_hash, obs_hash))
  STOP("PHASE 1 STOP: 02_cell_table.rds hash does NOT match the frozen freeze manifest. Refusing to proceed (no silent raw reload).")

# (1b) EVERY reused frozen input must be listed in the freeze manifest, so Phase 0's 52/52 verification integrity-gates
#      all of them (not just the cell table) — satisfies "verify the frozen manifest/well-level tables against the freeze".
fm_lines   <- readLines(freeze_manifest)
reused_rel <- c("results/blinded/02_cell_table.rds", "results/blinded/01_blinded_condition_manifest.csv",
                "results/blinded/04_categorical_dose_landscape.csv", "results/blinded/03_well_survival_flags.csv",
                "results/blinded/02_cell_table_qc.csv")
reused_cov <- vapply(reused_rel, function(p) any(grepl(p, fm_lines, fixed = TRUE)), logical(1))
addchk("all_reused_inputs_freeze_covered", "5 inputs listed in freeze (gated by 52/52)",
       sprintf("%d/5 covered", sum(reused_cov)), all(reused_cov))
if (!all(reused_cov)) STOP("PHASE 1 STOP: reused input(s) not covered by the freeze manifest: %s", paste(reused_rel[!reused_cov], collapse=", "))

ct <- readRDS(CELLS_RDS); setDT(ct)

# (2) structural invariants
addchk("n_cell_rows",  EXPECT_CELLS,      nrow(ct),                       nrow(ct) == EXPECT_CELLS)
addchk("n_wells",      EXPECT_WELLS,      uniqueN(ct$well_id),            uniqueN(ct$well_id) == EXPECT_WELLS)
addchk("n_plates",     EXPECT_PLATES,     uniqueN(ct$plate_id),          uniqueN(ct$plate_id) == EXPECT_PLATES)
addchk("n_conditions", EXPECT_CONDITIONS, uniqueN(ct$blind_condition_id), uniqueN(ct$blind_condition_id) == EXPECT_CONDITIONS)

# (3) all 7 features present + numeric
feat_present <- all(FEATURES %in% names(ct))
addchk("all_7_features_present", paste(FEATURES, collapse=","), paste(intersect(FEATURES, names(ct)), collapse=","), feat_present)
feat_numeric <- feat_present && all(vapply(FEATURES, function(f) is.numeric(ct[[f]]), logical(1)))
addchk("all_7_features_numeric", "all numeric", if (feat_present) paste(vapply(FEATURES, function(f) class(ct[[f]])[1], character(1)), collapse=",") else "missing", feat_numeric)

# (4) composite key uniqueness  (well_id, cell_id), NOT cell_id alone
n_key <- uniqueN(ct[, .(well_id, cell_id)])
addchk("composite_key_(well_id,cell_id)_unique", EXPECT_CELLS, n_key, n_key == nrow(ct))
n_cellid_alone <- uniqueN(ct$cell_id)
addchk("cell_id_alone_is_NOT_unique_key", "< n_rows (per-well numbering)", n_cellid_alone, n_cellid_alone < nrow(ct))

# (5) blinded-ID pattern conformance (no raw IDs/labels). NOTE: vehicle/background-only control conditions carry an
#     empty blind_compound_id ("") by design (no titrated compound); those are validated separately just below.
pat_ok <- function(x, pat) all(grepl(pat, x))
addchk("well_id_blinded_pattern",      "^W[0-9]+$",         "checked", pat_ok(unique(ct$well_id), "^W[0-9]+$"))
addchk("plate_id_blinded_pattern",     "^Plate_[0-9]+$",    "checked", pat_ok(unique(ct$plate_id), "^Plate_[0-9]+$"))
addchk("condition_id_blinded_pattern", "^Condition_[0-9]+$","checked", pat_ok(unique(ct$blind_condition_id), "^Condition_[0-9]+$"))
nonempty_cmp <- setdiff(unique(ct$blind_compound_id), "")
addchk("compound_id_blinded_pattern",  "^Compound_[0-9]+$ (non-empty ids)", sprintf("%d ids", length(nonempty_cmp)),
       pat_ok(nonempty_cmp, "^Compound_[0-9]+$"))
addchk("background_id_blinded_pattern","^BG_[0-9]+$",       "checked", pat_ok(unique(ct$background_id), "^BG_[0-9]+$"))
# empty compound_id must occur ONLY in vehicle/background-only control conditions (expected, not a defect)
ctrl_roles <- c("main_vehicle_control","solvent_matched_vehicle_control","fixed_point_combination","matched_background_vehicle")
empty_roles <- unique(ct[blind_compound_id == "", analysis_role])
addchk("empty_compound_id_only_in_control_roles", paste(ctrl_roles, collapse="|"),
       paste(empty_roles, collapse=","), all(empty_roles %in% ctrl_roles))

# (6) leak scan across all character columns + column names  -> STOP on any hit
char_cols <- names(ct)[vapply(ct, is.character, logical(1))]
leak_vals <- unique(unlist(lapply(char_cols, function(cc) unique(ct[[cc]]))))
leak_hay  <- tolower(paste(c(names(ct), leak_vals), collapse = " "))
leak_hits <- PUBLIC_DENY[vapply(PUBLIC_DENY, function(t) grepl(t, leak_hay, fixed = TRUE), logical(1))]
addchk("no_forbidden_tokens_in_cell_table", "none", if (length(leak_hits)) paste(leak_hits, collapse=",") else "none", length(leak_hits) == 0)
if (length(leak_hits)) STOP("PHASE 1 STOP: forbidden token(s) found in the cell table: %s", paste(leak_hits, collapse=", "))

# (7) feature missingness cross-checked against the frozen 02_cell_table_qc.csv (already documented)
fz_qc <- fread(file.path(ROOT, "results/blinded/02_cell_table_qc.csv"))
na_obs <- vapply(FEATURES, function(f) sum(is.na(ct[[f]])), integer(1))
na_fz  <- setNames(fz_qc$n_na[match(FEATURES, fz_qc$feature)], FEATURES)
addchk("frozen_qc_lists_all_7_features", "no missing feature row in frozen QC",
       sprintf("%d missing", sum(is.na(na_fz))), !anyNA(na_fz))
# completeness asserted FIRST so a missing frozen feature row cannot be masked by na.rm (it becomes a fail, not a skip)
addchk("feature_missingness_matches_frozen_qc", paste(sprintf("%s=%d", names(na_fz), na_fz), collapse=";"),
       paste(sprintf("%s=%d", names(na_obs), na_obs), collapse=";"), !anyNA(na_fz) && all(na_obs == na_fz))
vl("feature NA counts (recomputed): %s", paste(sprintf("%s=%d", names(na_obs), na_obs), collapse=" "))

qc_dt <- rbindlist(checks)
deny_scan_named(qc_dt, "01_input_validation_qc.csv")
fwrite(qc_dt, file.path(PUB, "01_input_validation_qc.csv"))
vl("checks total=%d pass=%d fail=%d", nrow(qc_dt), sum(qc_dt$pass), sum(!qc_dt$pass))
if (any(!qc_dt$pass)) STOP("PHASE 1 STOP: %d validation check(s) failed: %s", sum(!qc_dt$pass),
                           paste(qc_dt[pass == FALSE, check], collapse=", "))
rl("phase1_validation: %d/%d checks PASS (cell table hash + schema + invariants + leak scan).", sum(qc_dt$pass), nrow(qc_dt))
cat(sprintf("[Phase 1] %d/%d checks PASS\n", sum(qc_dt$pass), nrow(qc_dt)))

# =====================================================================================================================
# PHASE 2 — blinding QC + TRUSTED private selector -> requested-window inventory
# =====================================================================================================================
man  <- fread(MANIFEST); land <- fread(LAND_CSV); flags <- fread(FLAGS_CSV)
bchecks <- list()
addb <- function(artifact, check, observed, pass)
  bchecks[[length(bchecks) + 1]] <<- data.table(artifact = artifact, check = check,
                                                observed = as.character(observed), pass = isTRUE(pass))

# 2a. public frozen artifacts must be blinded (no forbidden tokens, IDs conform)
scan_blinded <- function(dt, name) {
  cc <- names(dt)[vapply(dt, is.character, logical(1))]
  hay <- tolower(paste(c(names(dt), unlist(lapply(cc, function(k) unique(dt[[k]])))), collapse = " "))
  hits <- PUBLIC_DENY[vapply(PUBLIC_DENY, function(t) grepl(t, hay, fixed = TRUE), logical(1))]
  addb(name, "no_forbidden_tokens", if (length(hits)) paste(hits, collapse=",") else "none", length(hits) == 0)
  if (length(hits)) STOP("PHASE 2 STOP: forbidden token(s) in %s: %s", name, paste(hits, collapse=", "))
}
scan_blinded(man, "01_blinded_condition_manifest.csv")
scan_blinded(land, "04_categorical_dose_landscape.csv")
scan_blinded(flags, "03_well_survival_flags.csv")

# 2b. manifest <-> cell-table consistency (condition/dose/well mapping)
man_cd  <- unique(man[,  .(blind_condition_id, dose_uM, plate_id, well_id)])
ct_cd   <- unique(ct[,   .(blind_condition_id, dose_uM, plate_id, well_id)])
addb("manifest", "manifest_rows_eq_720_wells", nrow(man_cd), nrow(man_cd) == EXPECT_WELLS)
addb("manifest", "manifest_wells_match_cell_table", uniqueN(fsetdiff(man_cd, ct_cd)) + uniqueN(fsetdiff(ct_cd, man_cd)),
     nrow(fsetdiff(man_cd, ct_cd)) == 0 && nrow(fsetdiff(ct_cd, man_cd)) == 0)

# 2c. TRUSTED private selector — read the gitignored real-name spec, join it to the blinded WINDOWS by analysis_id, and
#     confirm each blinded Compound_NN maps to the requested real compound per the decode key.
#     CRITICAL: real names live ONLY in PRIV_SELECTOR (gitignored) + the private audit; public 02_blinding_qc.csv stays blinded.
if (!file.exists(PRIV_SELECTOR)) STOP("PHASE 2 STOP: private named-window selector not found: %s", PRIV_SELECTOR)
sel <- fread(PRIV_SELECTOR, colClasses = "character")
need_aid <- setdiff(WINDOWS$analysis_id, sel$analysis_id)
if (length(need_aid)) STOP("PHASE 2 STOP: PRIV_SELECTOR missing analysis_id(s): %s", paste(need_aid, collapse=","))
W <- merge(WINDOWS, sel[, .(analysis_id, sel_cid = blind_compound_id, real_name, requested_window_label_private)],
           by = "analysis_id", all.x = TRUE, sort = FALSE)
if (anyNA(W$real_name)) STOP("PHASE 2 STOP: PRIV_SELECTOR has no real_name for: %s", paste(W[is.na(real_name), analysis_id], collapse=","))
if (!all(W$blind_compound_id == W$sel_cid))
  STOP("PHASE 2 STOP: tracked-config<->private-selector blind_compound_id disagree for: %s", paste(W[blind_compound_id != sel_cid, analysis_id], collapse=","))
W[, sel_cid := NULL]
addb("private_selector", "config_windows_consistent_with_private_selector", "all analysis_ids + Compound_NN match", TRUE)

key <- fread(KEY_CSV)                                                     # private; used ONLY here for selection
key_real_of <- function(cid) key[blind_compound_id == cid, real_compound]
# MAP-FREE strict disambiguation: the chosen Compound_NN must be the UNIQUELY BEST key match for the requested real
# name (exact=3 > startsWith=2 > contains=1). This catches selecting a salt variant (e.g. a "... chloride" entry) when
# the canonical compound was requested, WITHOUT hardcoding any real-name<->blind-ID pair in this tracked file.
mq <- function(real, rn) data.table::fifelse(real == rn, 3L,
        data.table::fifelse(startsWith(real, rn), 2L,
          data.table::fifelse(grepl(rn, real, fixed = TRUE), 1L, 0L)))
sel_audit <- list()                                                      # PRIVATE name-bearing audit rows
for (i in seq_len(nrow(W))) {
  aid <- W$analysis_id[i]; cid <- W$blind_compound_id[i]; rn <- W$real_name[i]
  kr   <- key_real_of(cid)
  qall <- key[, .(q = mq(real_compound, rn)), by = blind_compound_id]
  qmax <- max(qall$q); best <- qall[q == qmax & q > 0L, blind_compound_id]
  ok   <- length(kr) == 1L && mq(kr, rn) == qmax && qmax >= 1L && length(best) == 1L && best == cid
  addb("private_selector", sprintf("%s->%s uniquely-best key match (real name verified privately)", aid, cid),
       if (ok) "match" else "MISMATCH/AMBIGUOUS", ok)
  sel_audit[[length(sel_audit) + 1]] <- data.table(analysis_id = aid, blind_compound_id = cid,
       requested_real_name = rn, key_real_compound = kr, match_quality = mq(kr, rn), uniquely_best = ok, pass = ok)
  if (!ok) STOP("PHASE 2 STOP: %s selector for '%s' is not the unique best key match (chosen %s; best=%s)",
                aid, rn, cid, paste(best, collapse="|"))
}
fwrite(rbindlist(sel_audit), file.path(PRIV, "02_selector_audit_PRIVATE.csv"))   # name-bearing, private only

# 2d. morph-anchor subset membership (computed in the trusted private step from real names; only the boolean is public)
anchor <- fread(file.path(ROOT, "config/morphology_anchor_panel.csv"))
anchor_primary <- anchor[include_in_primary_anchor_panel == TRUE, anchor_compound_name_or_raw_id]
anchor_sens    <- anchor[include_in_sensitivity_panel == TRUE,    anchor_compound_name_or_raw_id]
in_anchor <- function(rn) {                       # substring match (panel names carry salt/free-base suffixes)
  if (any(vapply(anchor_primary, function(p) grepl(rn, p, fixed = TRUE), logical(1)))) return(list(TRUE,  "primary_anchor"))
  if (any(vapply(anchor_sens,    function(p) grepl(rn, p, fixed = TRUE), logical(1)))) return(list(TRUE,  "sensitivity_contrast_anchor"))
  list(FALSE, "")
}

bqc <- rbindlist(bchecks)
deny_scan_named(bqc, "02_blinding_qc.csv")
fwrite(bqc, file.path(PUB, "02_blinding_qc.csv"))
if (any(!bqc$pass)) STOP("PHASE 2 STOP: %d blinding check(s) failed: %s", sum(!bqc$pass), paste(bqc[pass==FALSE, check], collapse=", "))

# 2e. resolve each requested window against the frozen manifest and build the inventory
land_compounds <- unique(land$blind_compound_id)
select_doses <- function(avail, selector, dmin, dmax) {
  avail <- sort(unique(avail))
  if (selector == "full")       return(avail)
  if (selector == "last_three") return(tail(avail, 3))
  avail[avail >= dmin & avail <= dmax]                       # "range"
}
inv_rows <- vector("list", nrow(W))
for (i in seq_len(nrow(W))) {
  w <- W[i]; cid <- w$blind_compound_id
  cm <- man[blind_compound_id == cid]
  avail <- sort(unique(cm$dose_uM))
  used  <- select_doses(avail, w$selector, w$dose_min, w$dose_max)
  sub   <- cm[dose_uM %in% used]
  conds        <- sort(unique(sub$blind_condition_id))
  plates       <- sort(unique(sub$plate_id))
  bg           <- sort(unique(sub$background_id))
  baselines    <- sort(unique(sub$matched_baseline_condition_id))
  localrefs    <- sort(unique(sub$local_reference_condition_id))
  solvents     <- sort(unique(sub$solvent_regime))
  included     <- length(used) > 0
  not_reason   <- if (!included) "no_actual_doses_in_requested_range" else ""
  in_disc      <- cid %in% land_compounds
  anc          <- in_anchor(w$real_name); anc_flag <- anc[[1]]; anc_detail <- anc[[2]]

  notes <- c(sprintf("selector=%s", w$selector),
             sprintf("n_doses=%d", length(used)),
             if (length(used) > 3) "multi_dose_window_one_slope_adequacy_pending_phase6" else "three_dose_local_window",
             if (length(solvents) > 1 || length(baselines) > 1) "crosses_solvent_regime_reference_boundary" else "single_reference_regime")
  # well-count present in the frozen data (3 plate wells per dose unless a well was dropped upstream)
  n_wells_used <- nrow(unique(sub[, .(plate_id, well_id)]))

  dr_lo <- if (length(used)) min(used) else NA_real_; dr_hi <- if (length(used)) max(used) else NA_real_
  pub_label <- sprintf("%s | %s | %s | %s uM", w$window_label_blinded, cid, w$regime_tag,
                       if (length(used)) sprintf("%g-%g", dr_lo, dr_hi) else "none")

  inv_rows[[i]] <- data.table(
    analysis_id                       = w$analysis_id,
    blind_compound_id                 = cid,
    window_label_blinded              = w$window_label_blinded,
    requested_window_label_public     = pub_label,
    requested_dose_min_uM             = w$dose_min,
    requested_dose_max_uM             = w$dose_max,
    actual_doses_available            = paste(avail, collapse=";"),
    actual_doses_used                 = paste(used,  collapse=";"),
    n_dose_levels_used                = length(used),
    n_wells_used                      = n_wells_used,
    n_plates_used                     = length(plates),
    background_id                     = paste(bg, collapse=";"),
    matched_baseline_condition_id     = paste(baselines, collapse=";"),
    local_reference_condition_id      = paste(localrefs, collapse=";"),
    included_in_named_window_screen   = included,
    included_in_previous_blinded_discovery = in_disc,
    included_in_morph_anchor_subset   = anc_flag,
    not_included_reason               = not_reason,
    notes_blinded                     = paste(notes, collapse="; "),
    # private-only columns (stripped before public write):
    .real_name                        = w$real_name,
    .requested_window_label_private   = w$requested_window_label_private,
    .anchor_detail                    = anc_detail,
    .conditions                       = paste(conds, collapse=";"),
    .solvent_regimes                  = paste(solvents, collapse=";"))
}
inv <- rbindlist(inv_rows)

priv_cols <- grep("^\\.", names(inv), value = TRUE)
pub_cols  <- setdiff(names(inv), priv_cols)
inv_pub   <- inv[, ..pub_cols]
inv_priv  <- copy(inv); setnames(inv_priv, priv_cols, sub("^\\.", "private_", priv_cols))

# deny-scan the PUBLIC inventory cell-by-cell BEFORE writing (no real name may leak)
deny_scan_named(inv_pub, "requested_window_inventory.csv (public)")
fwrite(inv_pub,  file.path(PUB,  "requested_window_inventory.csv"))
fwrite(inv_priv, file.path(PRIV, "requested_window_inventory_PRIVATE.csv"))
rl("phase2: requested-window inventory built — %d windows, all included_in_named_window_screen=%s; public file deny-scanned clean.",
   nrow(inv_pub), all(inv_pub$included_in_named_window_screen))
cat(sprintf("[Phase 2] inventory: %d windows resolved (%d primary, %d sensitivity); all have data=%s\n",
            nrow(inv_pub), sum(WINDOWS$role=="primary"), sum(WINDOWS$role=="sensitivity"),
            all(inv_pub$included_in_named_window_screen)))

# =====================================================================================================================
# PHASE 3 — cell-table QC (recomputed) cross-checked against the frozen 02_cell_table_qc.csv
# =====================================================================================================================
NZ_TOL <- 1e-6                                   # treat tiny negative variances within tolerance as clamp-able
feat_qc <- rbindlist(lapply(FEATURES, function(f) {
  x <- ct[[f]]; is_var <- f %in% c(A_VAR, M_VAR)
  data.table(
    feature                = f,
    n_na                   = sum(is.na(x)),
    n_inf                  = sum(is.infinite(x)),
    min                    = min(x, na.rm = TRUE),
    max                    = max(x, na.rm = TRUE),
    n_negative_beyond_tol  = if (is_var) sum(x < -NZ_TOL, na.rm = TRUE) else NA_integer_,
    n_near_zero_neg        = if (is_var) sum(x < 0 & x >= -NZ_TOL, na.rm = TRUE) else NA_integer_,
    n_ecc_out_of_unit      = if (f == M_LEVEL) sum(x < 0 | x > 1, na.rm = TRUE) else NA_integer_,
    ceiling_frac           = if (f == A_LEVEL) mean(x >= ATEAM_CEIL, na.rm = TRUE) else NA_real_,
    floor_frac             = if (f == A_LEVEL) mean(x <= ATEAM_FLOOR, na.rm = TRUE) else NA_real_)
}))
# cross-check recomputed NA against frozen QC
feat_qc[, frozen_n_na := fz_qc$n_na[match(feature, fz_qc$feature)]]
feat_qc[, matches_frozen_n_na := n_na == frozen_n_na]
deny_scan_named(feat_qc, "03_cell_table_qc.csv")
fwrite(feat_qc, file.path(PUB, "03_cell_table_qc.csv"))
if (anyNA(feat_qc$frozen_n_na) || !all(feat_qc$matches_frozen_n_na))
  STOP("PHASE 3 STOP: recomputed feature missingness disagrees with (or is absent from) frozen 02_cell_table_qc.csv")
rl("phase3: per-feature QC written; recomputed missingness matches frozen 02_cell_table_qc.csv for all 7 features.")
rl("")
rl("FREEZE PROTECTION AND INPUT RECONCILIATION COMPLETE (Phases 0-3 passed; frozen bundle preserved 52/52).")
rl("STATUS: Phases 4-13 of the new named-window/single-cell deliverable are PENDING (named-window screen, single-cell")
rl("  endpoints, figures, SUMMARY, firewall pass, hash outputs). This log does NOT imply the full analysis is complete.")
rl("Outputs under results/blinded_named_window_single_cell/ and its gitignored private companion only.")
cat(sprintf("[Phase 3] feature QC written; missingness matches frozen QC for all %d features\n", nrow(feat_qc)))
cat("== Phases 0-3 COMPLETE ==\n")

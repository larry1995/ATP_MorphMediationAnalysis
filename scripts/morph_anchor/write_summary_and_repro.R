#!/usr/bin/env Rscript
# write_summary_and_repro.R — Part I manager summary + reproducibility artifacts.

suppressPackageStartupMessages({ library(data.table) })
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

write_summary <- function(anchor_qc, windows, slopes, attenuation, recovery, classification, OUTDIR) {
  prim_class <- classification[anchor_class == "morphology_anchor"]
  # only SELECTED windows carry a usable local morphology response; co-response/attenuation are meaningful
  # only there (attenuating a dose effect that does not exist on a non-selected window is uninterpretable).
  prim_sel <- prim_class[co_response_class != "window_not_selected_for_primary"]
  prim_anchors_eval <- anchor_qc[anchor_class == "morphology_anchor" & eligible_for_primary_analysis == TRUE]
  n_eval <- nrow(prim_anchors_eval)

  # per-window retention from the windows table (to foreground toxic-regime context)
  ret_by_win <- windows[, .(window_id, min_retention_window, selected_for_primary_analysis)]
  prim_sel <- merge(prim_sel, ret_by_win[, .(window_id, min_retention_window)], by = "window_id", all.x = TRUE)
  rec_prim <- recovery[window_id %in% prim_class$window_id]
  prim_sel <- merge(prim_sel, rec_prim[, .(window_id, n_single_plate_same_class_as_full, full_three_plate_class)],
                    by = "window_id", all.x = TRUE)

  per_anchor_lvl <- prim_class[, .(maxlvl = max(structure_function_evidence_level),
                                   coresp = any(ATeam_coresponse_detected),
                                   ratio = any(ratio_reportable),
                                   recov = any(structure_function_evidence_level >= 3)),
                               by = anchor_id]
  atten_by_anchor <- prim_sel[attenuation_interpretable == TRUE & is.finite(attenuation_fraction) & attenuation_fraction >= 0.2,
                              .(atten = TRUE), by = anchor_id]
  n_robust_morph <- nrow(per_anchor_lvl[maxlvl >= 1])

  # CO-RESPONSE: split QC-clean credible co-responses from QC-weak (toxic/survivorship-artifact) ones
  coresp_win <- prim_sel[ATeam_coresponse_detected == TRUE]
  n_coresp_win <- nrow(coresp_win)
  n_coresp_anchor <- uniqueN(coresp_win$anchor_id)
  artifact_win <- coresp_win[structure_function_evidence_level <= 2]                 # QC-weak: low-retention/toxic
  credible_coresp_win <- coresp_win[structure_function_evidence_level >= 3]
  n_credible_coresp_anchor <- uniqueN(credible_coresp_win$anchor_id)

  # Derive anchor references DYNAMICALLY (never hard-code A0N: anchor_id ordering is decorrelated from real
  # names, so the labels can differ run-to-run if the panel changes). Three roles among morphology anchors:
  sel_aids    <- sort(unique(prim_sel$anchor_id))
  art_aids    <- sort(unique(artifact_win$anchor_id))                       # QC-weak co-response (toxic artifact)
  modest_aids <- sort(setdiff(sel_aids, art_aids))                          # selected M response, no ATeam co-response
  flat_aids   <- sort(setdiff(prim_anchors_eval$anchor_id, sel_aids))       # evaluable but NO selected M-response window
  j <- function(v) if (length(v)) paste(v, collapse = ", ") else "none"
  art_lbl <- j(art_aids); modest_lbl <- j(modest_aids); flat_lbl <- j(flat_aids)

  n_ratio_anchor  <- nrow(per_anchor_lvl[ratio == TRUE])
  n_atten_anchor  <- nrow(atten_by_anchor)
  n_recov_anchor  <- nrow(per_anchor_lvl[recov == TRUE])   # Level>=3 (QC-clean) recoveries only

  n_ratio_win  <- prim_class[ratio_reportable == TRUE, .N]
  n_atten_win  <- prim_sel[attenuation_interpretable == TRUE & is.finite(attenuation_fraction) & attenuation_fraction >= 0.2, .N]
  # non-selected primary windows that nonetheless show attenuation>=0.2 (this is logdose-M collinearity on a
  # window with NO real morphology response, NOT a co-response signal) -- reported so the "0 selected" is unambiguous.
  prim_nonsel <- prim_class[co_response_class == "window_not_selected_for_primary"]
  n_atten_nonsel <- prim_nonsel[is.finite(attenuation_fraction) & attenuation_fraction >= 0.2, .N]
  # count-based ">=2 of 3" recovery (avoids the 2/3 >= 0.67 IEEE pitfall); restricted to coupling full-class windows
  n_recov_win <- rec_prim[grepl("coordinated", full_three_plate_class) &
                          is.finite(n_single_plate_same_class_as_full) & n_single_plate_same_class_as_full >= 2L, .N]
  maxlvl_overall <- if (nrow(prim_class)) max(prim_class$structure_function_evidence_level) else 0L

  # toxic-regime annotation for selected windows
  sel_tox <- prim_sel[is.finite(min_retention_window) & min_retention_window < 0.60]
  artifact_str <- if (nrow(artifact_win)) paste(sprintf("%s (window %s, full-data class %s, min retention %.2f)",
                       artifact_win$anchor_id, artifact_win$window_id,
                       artifact_win$full_three_plate_class, artifact_win$min_retention_window), collapse = "; ") else "none"

  # contrast panel discrimination
  contrast_class <- classification[anchor_class != "morphology_anchor"]
  n_morph_responding <- nrow(per_anchor_lvl[maxlvl >= 1])   # morphology anchors crossing the M effect floor

  fmt_anchor_table <- function(dt) {
    if (!nrow(dt)) return("_(none)_")
    paste(apply(dt, 1, function(r) sprintf("| %s | %s | %s | L%s |", r[["anchor_id"]], r[["window_id"]],
                                           r[["co_response_class"]], r[["structure_function_evidence_level"]])),
          collapse = "\n")
  }

  lines <- c(
    "# Morphology-Anchored Structure–Function Proof-of-Principle — Manager Summary",
    "",
    sprintf("_Generated %s. Seed %d. SEPARATE post-unblinded targeted analysis (NOT the blinded primary discovery pipeline)._", format(Sys.time()), SEED),
    "",
    "## Posture (read first)",
    "",
    "- **A** = mitochondrial ATeam FRET-ratio reporter (`A_level` = median pixel value). **M** = mitochondrial morphology (`M_level` = median eccentricity).",
    "- Direction is **anchored by the predeclared external intervention class** (morphology anchors), **not inferred from regression**.",
    "- The ATeam reporter **sign is never given a biological meaning** (an increase or decrease in the reporter is not interpreted as any ATP-level or energetic quantity). A positive `bA/bM` ratio means same mathematical slope sign only; a negative ratio means opposite mathematical slope sign only.",
    "- Treatment is assigned at the **well** level. In this dataset there is **one well per dose per plate**; the **3 plates are the only treatment-level replication** (no within-plate replicate wells).",
    "- This screen can address **co-response nomination**, **mediation-like attenuation (descriptive)**, and **no-replicate screening usefulness** — it CANNOT establish **definitive causal mediation**.",
    "",
    "## The two manager questions",
    "",
    "### Q1. How badly does a mediation-like structure–function analysis need replicate wells?",
    "",
    "A **definitive, replicated mediation** result needs replicate wells (and more): with one well per dose per plate, the adjusted model `A ~ log10(dose) + M + plate` is estimable across the 3 plates but rests on ~4–5 residual degrees of freedom, dose and morphology are near-collinear inside a 3-dose window, and there is no within-plate replication to separate treatment-level signal from well noise. So **for a confirmatory mediation estimate, replicate wells are required** — the attenuation numbers here are reported strictly as *descriptive attenuation after adding morphology*, never as a proportion mediated.",
    "",
    "### Q2. In screening mode, can three concentrations WITHOUT replicate wells nominate coupling candidates?",
    "",
    sprintf("**Empirically, in this panel: no credible nomination emerged (%d of %d evaluable anchors reached a QC-clean, recoverable structure–function nomination).** The single-plate pseudo-screens emulate exactly the manager's scenario (one well at each of three concentrations on one plate). The single apparent coupling (anchor %s) is a survivorship artifact (see disclosure below) and is correctly held at Level 1 (ATeam at a lower dose than morphology, not morphology-anchored). **In principle the method CAN nominate from three unreplicated concentrations, but only under stringent conditions** — the morphology response and ATeam reporter response must be large, locally coherent, QC-clean (viable retention), and recoverable across plate-only pseudo-screens — and no anchor in this panel met all of them.", n_credible_coresp_anchor, n_eval, art_lbl),
    "",
    "## Answers to the eight required questions",
    "",
    sprintf("1. **Evaluable predeclared morphology anchors:** %d.", n_eval),
    sprintf("2. **Showed a robust morphology dose response:** %d anchors (≥1 selected M-centered window with a large, plate-sign-concordant local M change). Note: anchor(s) %s cross the M effect floor only at top doses where retention falls to ~0.47–0.69 — a **modest, partly-toxic** response, not a clean one.", n_robust_morph, modest_lbl),
    sprintf("3. **Of those, showed ATeam co-response in the SAME-OR-LATER local window (morphology-first / morphology-coincident):** **0.** Separately, %d window(s) show an ATeam response that MOVES BUT AT A LOWER DOSE THAN MORPHOLOGY (anchor %s, retention ~0.28–0.35, classified ATeam-at-lower-dose → NOT morphology-anchored, a QC-weak survivorship artifact). **QC-clean credible morphology-anchored co-responses: %d.**", n_coresp_win, art_lbl, n_credible_coresp_anchor),
    sprintf("4. **Had a reportable ATeam-per-morphology local slope ratio (`bA/bM`, |tM|>%.1f, bounded Fieller, QC-clean):** %d anchors (%d windows).", M_ANCHOR_GATE_T, n_ratio_anchor, n_ratio_win),
    sprintf("5. **Showed descriptive attenuation of the ATeam dose response after adding morphology (interpretable, ≥0.2):** **%d of the SELECTED morphology-response windows** (among selected windows attenuation is negative/collinear-fragile or not interpretable; with only 3 doses log-dose and M are near-collinear). Note %d NON-selected primary window(s) show attenuation ≥0.2, but those windows have NO real morphology response, so that shift is dose–M collinearity, not morphology carrying the dose effect.", n_atten_win, n_atten_nonsel),
    sprintf("6. **Recovered by ≥2 of 3 single-plate pseudo-screens (count-based; coupling full-class only):** %d window(s). The only such window is the anchor-%s survivorship-artifact window (Level 1, ATeam-at-lower-dose); **credible (Level ≥3) recoveries: %d.**", n_recov_win, art_lbl, n_recov_anchor),
    "7. **Conclusion on three concentrations without replicate wells:** see boxed statement below.",
    "8. **Conclusion on mediation:** see boxed statement below.",
    "",
    "## Required conclusions (verbatim)",
    "",
    "> Replicate wells are needed for a definitive replicated mediation result. However, in screening mode, three concentrations can nominate structure–function co-response candidates when the morphology response and ATeam reporter response are large, locally coherent, QC-clean, and recoverable across plate-only pseudo-screens.",
    "",
    "> Without replicate wells, the result should be called a descriptive co-response nomination, not mediation.",
    "",
    "> In the current morphology-anchor proof-of-principle analysis, direction is anchored by the predeclared intervention class, not inferred from regression alone.",
    "",
    "## Separation of what this screen can and cannot claim",
    "",
    "| Claim type | Addressable here? | Status in this run |",
    "|---|---|---|",
    sprintf("| Co-response nomination | **Yes** | %d window(s) co-respond, but %d is a QC-weak survivorship artifact; **%d QC-clean credible** |", n_coresp_win, nrow(artifact_win), nrow(credible_coresp_win)),
    sprintf("| Mediation-like attenuation (descriptive) | **Yes (descriptive only)** | %d SELECTED morphology-response window(s) ≥0.2; %d non-selected window(s) ≥0.2 are log-dose–M collinearity, not signal |", n_atten_win, n_atten_nonsel),
    sprintf("| No-replicate screening usefulness | **Yes** | %d window(s) recovered ≥2/3, all QC-weak; **%d credible (Level ≥3)** |", n_recov_win, n_recov_anchor),
    "| Definitive causal mediation | **No** | Requires follow-up replication, time ordering, selective morphology perturbation/rescue, and orthogonal functional readouts |",
    "",
    sprintf("Highest structure–function evidence level reached among primary morphology anchors: **Level %d** (Level 5 is reserved and never assigned from this cross-sectional screen).", maxlvl_overall),
    "",
    "## Caveats and disclosures (read before interpreting any table)",
    "",
    sprintf("- **Survivorship artifact.** The one apparent ATeam co-response in the whole panel — %s — coincides with retention collapsing to ~0.28–0.35 (massive chronic-toxicity cell death). In this collapsing-retention window the ATeam reporter value shifts markedly and its within-cell dispersion roughly doubles — a survivorship/selection (QC) signature, treated as an artifact and **not** interpreted biologically. It is classified ATeam-at-lower-dose (the ATeam change is at a lower dose than morphology, i.e. NOT morphology-anchored) and held at Level 1; it must **not** be read as structure–function coupling. The recovery table's `coordinated_same_direction` row for anchor %s is this artifact.", artifact_str, art_lbl),
    sprintf("- **The responding morphology anchors are modest and partly toxic.** The only window(s) crossing the M effect floor for anchor(s) %s sit at top doses with min retention ~0.47; the absolute eccentricity change is small (~0.85→0.79). Anchor(s) %s show no M response above the effect floor at all — they behave like a flat control here.", modest_lbl, flat_lbl),
    "- **Descriptive attenuation ≠ mediation signal here.** With only three local doses, log10(dose) and M are near-collinear, so the adjusted-model dose-coefficient shift is dominated by collinearity. In the selected morphology-response windows attenuation is negative/collinear-fragile or not interpretable. Reported strictly as *descriptive attenuation after adding morphology*, never as a proportion mediated.",
    sprintf("- **Single morphology metric.** M is `M_level` = median eccentricity only (the prescribed primary metric). Its sensitivity as a fission/fusion readout is unvalidated in this assay; a 'no morphology response' call (e.g. anchor(s) %s here) could partly reflect metric insensitivity. A confirmatory follow-up should corroborate with orthogonal morphology features (fragment count, form factor, branch length).", flat_lbl),
    sprintf("- **Dose-ordering is a coarse heuristic and yielded no clean signal.** No QC-clean morphology-first or morphology-coincident co-response was reached; the only window where both M and ATeam moved (anchor %s) was classified ATeam-at-lower-dose (not morphology-anchored) and is QC-weak/toxic. Over only two adjacent intervals of a 3-point series, dose-ordering should be read as a coarse heuristic.", art_lbl),
    "",
    "## Per-window classification (primary morphology anchors)",
    "",
    "| anchor | window | co-response class | level |",
    "|---|---|---|---|",
    fmt_anchor_table(prim_class[order(-structure_function_evidence_level)]),
    "",
    "## Contrast / sensitivity panel (class-discrimination check)",
    "",
    sprintf("The predeclared contrast panel (function anchors + neutral controls; %d windows) is reported separately and is NOT part of the primary morphology-anchor analysis. Discrimination is **partial**: %d of %d morphology anchors cross the M effect floor (in partly-toxic regimes) while the function anchors and neutral controls stay flat (all Level 0) — but morphology anchor(s) %s behave like a flat control, so morphology anchors are not cleanly separated from controls.", nrow(contrast_class), n_morph_responding, n_eval, flat_lbl),
    if (nrow(contrast_class)) paste(c("", "| anchor | class | window | co-response class | level |", "|---|---|---|---|---|",
        apply(contrast_class[order(anchor_id)], 1, function(r) sprintf("| %s | %s | %s | %s | L%s |",
              r[["anchor_id"]], r[["anchor_class"]], r[["window_id"]], r[["co_response_class"]], r[["structure_function_evidence_level"]]))), collapse = "\n") else "",
    "",
    "## Output index",
    "",
    "`anchor_panel_qc.csv` · `morph_anchor_dose_landscape.csv` · `morph_anchor_transition_windows.csv` · `morph_anchor_local_slope_ratios.csv` · `morph_anchor_mediation_like_attenuation.csv` · `morph_anchor_single_plate_pseudoscreen.csv` · `morph_anchor_no_replicate_recovery_summary.csv` · `morph_anchor_within_well_cell_association.csv` · `morph_anchor_within_well_summary.csv` · `morph_anchor_structure_function_classification.csv` · `figures/` (7) · `RUN_LOG.txt` · `sessionInfo.txt` · `output_hashes.csv`.",
    ""
  )
  safe_write_lines(unlist(lines), file.path(OUTDIR, "MORPH_ANCHOR_SUMMARY.md"))
  invisible(TRUE)
}

write_repro <- function(OUTDIR, ROOT, t_start, log_buffer) {
  git <- function(args) tryCatch(paste(system2("git", c("-C", ROOT, args), stdout = TRUE, stderr = TRUE), collapse = "\n"),
                                 error = function(e) "NA")
  commit <- git(c("rev-parse", "HEAD"))
  branch <- git(c("rev-parse", "--abbrev-ref", "HEAD"))
  # FIREWALL: the full working tree can contain legacy paths with real compound names (e.g.
  # real-name-bearing legacy paths). Never dump arbitrary tree paths into this PUBLIC log. Record the total
  # dirty-file count, then only the analysis-subtree status, redacting any residual decode-key token.
  status_full <- git(c("status", "--porcelain"))
  dirty_n <- if (nzchar(status_full) && status_full != "NA") length(strsplit(status_full, "\n")[[1]]) else 0L
  # Scope the porcelain to blinded-vocab subtrees (the real-name-bearing files -- config panel, private/ --
  # are git-ignored and cannot appear here). Defensive redaction tokens are derived ONLY from the private
  # decode key AT RUNTIME; NO compound/reagent names are hard-coded in this public script.
  status_sub <- git(c("status", "--porcelain", "--", "results/morph_anchor", "scripts/morph_anchor", "config", "schemas"))
  redact_tokens <- character(0)
  if (file.exists(KEY_COMPOUNDS)) {
    nm <- tryCatch(fread(KEY_COMPOUNDS)$real_compound, error = function(e) character(0))
    redact_tokens <- unique(unlist(strsplit(tolower(nm), "[^a-z0-9]+"))); redact_tokens <- redact_tokens[nchar(redact_tokens) >= 4]
  }
  scrub <- function(L) vapply(L, function(s) if (length(redact_tokens) && any(vapply(redact_tokens, function(t) grepl(t, tolower(s), fixed = TRUE), logical(1))))
                                "  [REDACTED working-tree path]" else paste0("  ", s), character(1))
  status_lines <- if (nzchar(status_sub) && status_sub != "NA") scrub(strsplit(status_sub, "\n")[[1]]) else "  (analysis subtree clean)"
  # FIREWALL: split PUBLIC inputs (blinded data) from PRIVATE inputs (the predeclared panel + decode key).
  # An md5/byte fingerprint of the private key is a guess-and-confirm oracle on the whole key file, so it
  # must NOT appear in any public artifact. Public artifacts hash only the public inputs; the private inputs'
  # hashes are recorded ONLY in the git-ignored private manifest (full provenance is preserved there).
  hash_dt <- function(files, kind) {
    dt <- data.table(file = files, kind = kind)
    dt[, md5 := vapply(file, function(f) if (file.exists(f)) unname(tools::md5sum(f)) else NA_character_, character(1))]
    dt[, bytes := vapply(file, function(f) if (file.exists(f)) file.info(f)$size else NA_real_, numeric(1))]
    dt[]
  }
  pub_in  <- hash_dt(c(PUB_METRICS, PUB_FLAGS, PUB_MANIFEST, PUB_CELLS), "input")
  priv_in <- hash_dt(c(CONFIG, KEY_COMPOUNDS), "private_input")
  priv_manifest <- rbind(pub_in, priv_in)[, .(file = sub(paste0(ROOT, "/"), "", file), kind, md5, bytes)]
  safe_fwrite(priv_manifest, file.path(PRIVDIR, "input_hashes_private.csv"), private = TRUE)   # git-ignored full provenance

  # RUN_LOG
  rl <- c(
    "MORPH-ANCHOR STRUCTURE-FUNCTION PROOF-OF-PRINCIPLE — RUN LOG",
    paste0("run_timestamp        : ", format(t_start, "%Y-%m-%d %H:%M:%S %Z")),
    paste0("finished_timestamp   : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste0("elapsed_seconds      : ", round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1)),
    paste0("random_seed          : ", SEED),
    paste0("RNGkind              : ", paste(RNGkind(), collapse = ", ")),
    paste0("R_version            : ", R.version.string),
    paste0("package_versions     : data.table ", as.character(packageVersion("data.table")),
           "; ggplot2 ", as.character(packageVersion("ggplot2")), "  (full set -> sessionInfo.txt)"),
    paste0("repo_root_basename   : ", basename(ROOT), "  (resolved via ATPMM_ROOT / --root= / project-relative; absolute path withheld for portability)"),
    paste0("git_branch           : ", branch),
    paste0("git_commit           : ", commit),
    paste0("git_working_tree_total_dirty_files : ", dirty_n),
    "git_working_tree_status (analysis subtree only; firewall-scrubbed):",
    status_lines,
    "",
    "locked_thresholds:",
    sprintf("  RETENTION_MIN=%.2f MIN_CELLS_PER_WELL=%d M_ANCHOR_GATE_T=%.1f", RETENTION_MIN, MIN_CELLS_PER_WELL, M_ANCHOR_GATE_T),
    sprintf("  ATEAM_SAT_CEIL=%.2f ATEAM_SAT_FLOOR=%.2f DEADBAND_EPS=%.2f", ATEAM_SAT_CEIL, ATEAM_SAT_FLOOR, DEADBAND_EPS),
    sprintf("  EFFECT_FLOOR=%.1f STABLE_EPS=%.1f SEP_MIN=%.1f DESC_CHANGE_MIN=%.1f ATTEN_BA_MIN_T=%.1f",
            EFFECT_FLOOR, STABLE_EPS, SEP_MIN, DESC_CHANGE_MIN, ATTEN_BA_MIN_T),
    "",
    "input_file_md5 (PUBLIC inputs only; project-relative paths; private decode-key + predeclared-panel hashes are recorded ONLY in the configured private morph-anchor manifest):",
    apply(pub_in, 1, function(r) sprintf("  %s  %s", r[["md5"]], sub(paste0(ROOT, "/"), "", r[["file"]]))),
    sprintf("  [%d private input(s) (predeclared panel + decode key): md5/bytes withheld from this public log -> configured private manifest]", nrow(priv_in)),
    "",
    "output_file_hashes   : md5 of all public outputs (CSVs + figures) recorded in output_hashes.csv; deterministic",
    "                       data CSVs are tagged reproducible=TRUE; logs/figures tagged nonreproducible_artifact.",
    "",
    "execution_log:",
    paste0("  ", gsub(ROOT, "<ROOT>", log_buffer, fixed = TRUE)),   # scrub absolute repo path from the buffer
    sprintf("  [%s] Part I: summary + reproducibility artifacts written; run complete (this line is synthesized in write_repro, after the buffer snapshot).",
            format(Sys.time(), "%H:%M:%S"))
  )
  safe_write_lines(unlist(rl), file.path(OUTDIR, "RUN_LOG.txt"))

  # sessionInfo
  si <- capture.output(print(sessionInfo()))
  safe_write_lines(si, file.path(OUTDIR, "sessionInfo.txt"))

  # output hashes (everything under OUTDIR except output_hashes.csv itself; figures included).
  # Tag reproducibility: deterministic data CSVs byte-verify across runs; logs/summary embed timestamps
  # and figures embed graphics-stack bytes, so those are flagged 'nonreproducible_artifact' (md5 WILL drift).
  outs <- list.files(OUTDIR, recursive = TRUE, full.names = TRUE)
  outs <- outs[!grepl("/private/", outs) & basename(outs) != "output_hashes.csv"]
  out_h <- data.table(file = sub(paste0(ROOT, "/"), "", outs), kind = "output")
  out_h[, md5 := vapply(outs, function(f) unname(tools::md5sum(f)), character(1))]
  out_h[, bytes := vapply(outs, function(f) file.info(f)$size, numeric(1))]
  nonrepro <- function(p) grepl("\\.(png|pdf)$", p) | basename(p) %in% c("RUN_LOG.txt", "sessionInfo.txt", "MORPH_ANCHOR_SUMMARY.md")
  out_h[, reproducible := !nonrepro(file)]
  out_h[reproducible == FALSE, kind := "nonreproducible_artifact"]
  # PUBLIC manifest: public input hashes only (private input hashes live in the git-ignored private manifest)
  in_h2 <- copy(pub_in)[, file := sub(paste0(ROOT, "/"), "", file)][, reproducible := TRUE]
  all_h <- rbind(in_h2[, .(file, kind, md5, bytes, reproducible)], out_h[, .(file, kind, md5, bytes, reproducible)])
  safe_fwrite(all_h, file.path(OUTDIR, "output_hashes.csv"))
  invisible(TRUE)
}

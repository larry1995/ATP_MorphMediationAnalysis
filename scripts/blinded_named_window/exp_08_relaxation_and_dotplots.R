#!/usr/bin/env Rscript
# exp_08_relaxation_and_dotplots.R
# Clarify what QC relaxation does + generate evidence/gate dot plots. NOT an analysis redesign:
# the manifest, strict gates, relaxation thresholds and the accepted v2 result are untouched. Reads
# the already-computed gates + relaxation ladder + relaxation definitions and produces:
#   Part 1: qc_relaxation_thresholds table + QC_RELAXATION_EXPLANATION.md (per-gate rules per level)
#   Part 2/3: moderate_relaxation_defensibility table + MODERATE_RELAXATION_DEFENSIBILITY.md
#   Part 4: figS09 evidence-level dot plot (by relaxation)
#   Part 5: figS10 gate-evidence dot plot (p-value gates sized by -log10 p / |t|; QC/structural flagged)
#   Part 6: figS11 limiting-gate dot plot + limiting_gate_summary table
# Language: ATeam reporter signal (never ATP production/depletion); direction-neutral; descriptive.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_exp_common.R"))
has_repel <- requireNamespace("ggrepel", quietly = TRUE)

gates  <- fread(file.path(EXP_OUT, "expanded_window_local_slopes_and_gates.csv"))
ladder <- fread(file.path(EXP_OUT, "expanded_QC_relaxation_ladder.csv"))
rdef   <- fread(file.path(EXP_OUT, "expanded_QC_relaxation_definitions.csv"))
RLV <- c("strict", "mild", "moderate", "large", "unsafe")
setkey(rdef, relaxation_level)

BASE <- theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold", size = 13),
  plot.caption = element_text(hjust = 0, size = 8.5, colour = "grey30"), panel.grid.minor = element_blank(),
  legend.text = element_text(size = 8))
wrapL <- function(s, w = 118) paste(strwrap(s, width = w), collapse = "\n")
CAPND <- wrapL(paste("Evidence levels are gate-based decisions, NOT single p-value thresholds. Moderate/large/unsafe results are",
  "sensitivity-only and do not replace the strict primary result. ATeam = reporter signal; direction-neutral, descriptive."))

# ===========================================================================
# PART 1 - per-gate relaxation threshold table (rules encoded from rdef = RELAX single source of truth)
# ===========================================================================
has_chk <- function(lvl, chk) grepl(paste0("\\b", chk, "\\b"), rdef[lvl, required_adequacy_checks])
rule_ret   <- function(lvl) sprintf("min retention >= %.2f", rdef[lvl, retention_min])
rule_denom <- function(lvl) sprintf("|t_A| >= %.1f", rdef[lvl, ateam_denom_abs_t_min])
rule_req   <- function(lvl, chk, yes = "required", no = "not required") if (has_chk(lvl, chk)) yes else no
rule_regime<- function(lvl) if (isTRUE(rdef[lvl, allow_multi_regime])) "multi-regime allowed" else "single-regime required"
GATES1 <- list(
  list(g = "A_response",          cat = "statistical",      f = function(l) "|t_A| >= 2",           src = "exp_05_qc_figures.R:eval_level (both)", relm = FALSE, pl = "ATeam reporter signal changes with dose (|t|>=2)."),
  list(g = "morphology_response", cat = "statistical",      f = function(l) "|t_M| >= 2",           src = "exp_05_qc_figures.R:eval_level (both)", relm = FALSE, pl = "The morphology endpoint changes with dose (|t|>=2)."),
  list(g = "retention",           cat = "QC",               f = rule_ret,                           src = "_exp_common.R:RELAX$ret",         relm = TRUE,  pl = "Minimum fraction of cells surviving per well."),
  list(g = "denominator_strength",cat = "statistical",      f = rule_denom,                         src = "_exp_common.R:RELAX$denomT",      relm = TRUE,  pl = "ATeam slope (the ratio denominator) is strong enough that the slope-ratio is stable."),
  list(g = "one_slope_adequacy",  cat = "structural",       f = function(l) rule_req(l, "one_slope"), src = "_exp_common.R:RELAX$need",       relm = TRUE,  pl = "A single straight-line slope adequately summarizes the dose response (not curved/kinked)."),
  list(g = "plate_consistency",   cat = "QC",               f = function(l) rule_req(l, "plate"),   src = "_exp_common.R:RELAX$need",        relm = TRUE,  pl = "The effect is consistent across plates (not driven by one plate)."),
  list(g = "leave_one_plate_ok",  cat = "QC",               f = function(l) rule_req(l, "lopo"),    src = "_exp_common.R:RELAX$need",        relm = TRUE,  pl = "The conclusion survives dropping any single plate (leave-one-plate-out stability)."),
  list(g = "fieller_bounded",     cat = "ratio-uncertainty",f = function(l) rule_req(l, "fieller"), src = "_exp_common.R:RELAX$need",        relm = FALSE, pl = "The slope-ratio confidence interval (Fieller) is bounded (finite)."),
  list(g = "saturation_floor",    cat = "structural",       f = function(l) rule_req(l, "sat"),     src = "_exp_common.R:RELAX$need",        relm = FALSE, pl = "No saturation/floor artifact distorting the endpoint at the extremes."),
  list(g = "single_regime",       cat = "structural",       f = rule_regime,                        src = "_exp_common.R:RELAX$allow_multi", relm = TRUE,  pl = "Window stays within one solvent/baseline regime (single analysis regime; not the full-range selector)."),
  list(g = "ratio_reportable",    cat = "composite",        f = function(l) "all gates above pass", src = "exp_03_models.R / exp_05 eval_level",   relm = TRUE,  pl = "The proportional-coupling slope-ratio is reportable (all component gates pass)."))
thr <- rbindlist(lapply(GATES1, function(G) data.table(
  gate_name = G$g, gate_category = G$cat,
  strict_rule = G$f("strict"), mild_rule = G$f("mild"), moderate_rule = G$f("moderate"),
  large_rule = G$f("large"), unsafe_rule = G$f("unsafe"),
  source_script = "scripts/blinded_named_window/exp_05_qc_figures.R", source_function_or_rule = G$src,
  relaxed_at_moderate_yes_no = if (isTRUE(G$relm) && G$f("moderate") != G$f("strict")) "yes" else "no",
  plain_language_meaning = G$pl)))
exp_fwrite_pub(thr, "expanded_qc_relaxation_thresholds.csv")
exp_fwrite_int(thr, "qc_relaxation_thresholds_UNBLINDED.csv")

L4_strict <- gates[ratio_reportable == TRUE, window_label]
# per-gate classification of what MODERATE relaxation does (from the SHARED RELAX single source of truth).
.s <- RELAX$strict; .m <- RELAX$moderate
MGC <- list(
  c("A response (|t_A|>=2)",           "unchanged",                                                    "no"),
  c("morphology response (|t_M|>=2)",  "unchanged",                                                    "no"),
  c("retention",                       sprintf("threshold-relaxed (min retention %.2f -> %.2f)", .s$ret, .m$ret),        "no"),
  c("denominator strength (|t_A|)",    sprintf("threshold-relaxed (|t_A| %.1f -> %.1f)", .s$denomT, .m$denomT),          "no"),
  c("one-slope adequacy",              if ("one_slope" %in% .m$need) "retained" else "DROPPED entirely",                 if ("one_slope" %in% .m$need) "no" else "YES"),
  c("plate consistency",               if ("plate" %in% .m$need) "retained" else "DROPPED entirely",                     if ("plate" %in% .m$need) "no" else "YES"),
  c("leave-one-plate stability",       if ("lopo" %in% .m$need) "retained" else "DROPPED entirely",                      if ("lopo" %in% .m$need) "no" else "YES"),
  c("Fieller bounded (ratio uncertainty)", if ("fieller" %in% .m$need) "structural - always retained" else "dropped",    if ("fieller" %in% .m$need) "no" else "YES"),
  c("saturation/floor",                if ("sat" %in% .m$need) "structural - always retained" else "dropped",            if ("sat" %in% .m$need) "no" else "YES"),
  c("single-regime (single solvent/baseline regime)",        if (isTRUE(.m$allow_multi)) "DROPPED entirely (multi-regime allowed)" else "retained", if (isTRUE(.m$allow_multi)) "YES" else "no"),
  c("ratio reportable",                "composite (depends on the gates above)",                       "-"))
CORE_DROPPED <- Filter(function(r) r[3] == "YES" && grepl("one-slope|plate|leave-one-plate|single-regime|saturation", r[1]), MGC)
MOD_VERDICT <- if (length(CORE_DROPPED)) sprintf("**Verdict: Moderate relaxation DROPS one or more core gates (%s) and should therefore be treated as FRAGILE sensitivity only.**", paste(vapply(CORE_DROPPED, `[`, character(1), 1), collapse = ", ")) else "**Verdict: Moderate relaxation is mostly threshold/tolerance relaxation.**"
MOD_CONCL <- if (length(CORE_DROPPED)) "Because moderate relaxation DROPS core structural adequacy gates (above), moderate Level 4 is FRAGILE sensitivity - it is defensible ONLY as a candidate-prioritization layer, NOT as a defensible primary result. It is most credible when it follows a strict Level 3 (near-threshold, failing only a technical gate) and least credible from a strict Level 1 base." else "Moderate relaxation is mostly threshold/tolerance relaxation, so moderate Level 4 is a reasonable sensitivity signal for near-threshold candidates."
qc_expl <- function() c(
  "# QC relaxation - what it does and how to read it",
  "",
  "## Moderate relaxation - per-gate classification (unchanged / threshold-relaxed / tolerance-relaxed / dropped / structural-always-retained)",
  "",
  "| gate | at MODERATE relaxation | dropped entirely? |",
  "|---|---|---|",
  vapply(MGC, function(r) sprintf("| %s | %s | %s |", r[1], r[2], r[3]), character(1)),
  "",
  MOD_VERDICT,
  "",
  "The QC relaxation ladder is a SENSITIVITY layer, not an analysis redesign. The STRICT gates are the primary,",
  "conservative, authoritative result; mild/moderate/large/unsafe are sensitivity only. Relaxation re-scores each",
  "window's highest supported conclusion (L0-L4) under progressively weaker gates, to show how much QC one would",
  "have to give up before a window reaches Level 4 (proportional local coupling). Direction-neutral, descriptive.",
  "ATeam is a reporter signal (never given an ATP up/down interpretation).",
  "",
  "## Plain language",
  "- **strict = the primary conservative result.** This is what we report and defend.",
  "- **mild / moderate / large / unsafe = sensitivity.** They are NOT new primary analyses.",
  "- **moderate can identify near-threshold candidates** (windows that just miss strict Level 4 on technical gates).",
  "- **large- or unsafe-only Level 4 should not be treated as robust** - it appears only after gutting QC.",
  "- **A moderate Level 4 that follows a strict Level 3 is more defensible** (near-threshold) **than a moderate**",
  "  **Level 4 that follows a strict Level 1** (fragile - the endpoints barely respond at strict QC).",
  "",
  "## What each level relaxes (per gate)",
  "See `expanded_qc_relaxation_thresholds.csv` (blinded) / `qc_relaxation_thresholds_UNBLINDED.csv` for the full",
  "per-gate rules. Summary of what MODERATE changes vs strict:",
  paste0("- ", thr[relaxed_at_moderate_yes_no == "yes", sprintf("%s: strict [%s] -> moderate [%s]", gate_name, strict_rule, moderate_rule)]),
  "- Unchanged at moderate: Fieller-bounded and saturation/floor stay required; both endpoint responses still need |t|>=2.",
  "",
  "## Result under each level",
  sprintf("- Under STRICT gates, **%d** window(s) reach Level 4 (the authoritative result).", length(L4_strict)),
  "- The per-window level at strict/mild/moderate/large/unsafe is in `expanded_QC_relaxation_ladder.csv` and figS08/figS09.",
  "",
  "## Evidence levels are gate-based, not a probability cutoff",
  "Evidence Level 4 is NOT determined by a single probability cutoff; it is a gate-based classification requiring",
  "endpoint response, denominator strength, one-slope adequacy, plate consistency, leave-one-plate stability,",
  "single-regime (single solvent/baseline regime) dose response, bounded ratio uncertainty, retention, and absence of saturation/floor problems.")
exp_write_pub(qc_expl(), "QC_RELAXATION_EXPLANATION.md")
writeLines(qc_expl(), file.path(EXP_INTERNAL, "QC_RELAXATION_EXPLANATION.md"))

# ===========================================================================
# PART 2/3 - moderate-relaxation defensibility (one row per window)
# ===========================================================================
lev <- merge(ladder[, .(window_label, blind_compound_id, window_type, strict, mild, moderate, large, unsafe, first_level_reaching_L4)],
             gates, by = c("window_label", "blind_compound_id", "window_type"), all.x = TRUE)
# ordered to MATCH the exp_05 eval_level evaluation sequence (responses -> retention -> denominator ->
# adequacy gates -> single-regime), so "first gate blocking strict L4" reflects the real evaluation order.
POSGATES <- c("A_response", "M_response", "retention_qc", "denominator_gate", "one_slope_adequacy",
              "plate_consistency", "leave_one_plate_ok", "fieller_bounded", "saturation_qc", "single_regime")
RELAXED_BY_MOD <- c("denominator_gate", "one_slope_adequacy", "plate_consistency", "leave_one_plate_ok", "retention_qc", "single_regime")
gate_fail_list <- function(r) { f <- POSGATES[vapply(POSGATES, function(g) isFALSE(as.logical(r[[g]])), logical(1))]; if (length(f)) paste(f, collapse = "; ") else "" }
defclass <- function(s, mod, first) {
  if (isTRUE(s >= 4)) "strict_Level4"
  else if (isTRUE(s == 3 && mod >= 4)) "near_threshold_candidate"
  else if (isTRUE(s %in% c(1, 2) && mod >= 4)) "fragile_candidate"
  else if (first %in% c("large", "unsafe")) "large_or_unsafe_only"
  else "no_Level4_even_relaxed"
}
def <- rbindlist(lapply(seq_len(nrow(lev)), function(i) {
  r <- lev[i]; cls <- defclass(r$strict, r$moderate, r$first_level_reaching_L4)
  failed <- gate_fail_list(r); relaxed <- intersect(strsplit(failed, "; ")[[1]], RELAXED_BY_MOD)
  interp <- switch(cls,
    strict_Level4            = "Reaches proportional local coupling under STRICT gates (authoritative).",
    near_threshold_candidate = "Strict Level 3 (co-response) that reaches Level 4 only under moderate relaxation - a NEAR-THRESHOLD candidate for proportional local coupling.",
    fragile_candidate        = "Only reaches Level 4 under moderate relaxation from a strict Level 1 base - a FRAGILE candidate; endpoints barely respond at strict QC.",
    large_or_unsafe_only     = "Reaches Level 4 only under large/unsafe relaxation - QC-limited, not robust.",
    no_Level4_even_relaxed   = "Never reaches Level 4 at any relaxation level.")
  caveat <- if (cls %in% c("near_threshold_candidate", "fragile_candidate", "large_or_unsafe_only"))
    "Sensitivity-only candidate; NOT confirmed proportional local coupling. Strict gates remain authoritative." else
    if (cls == "strict_Level4") "" else "Consistent with the strict result; no Level 4."
  data.table(compound_display = disp_public(r$blind_compound_id), blind_compound_id = r$blind_compound_id,
    window_label = r$window_label, window_type = r$window_type,
    strict_evidence_level = r$strict, mild_evidence_level = r$mild, moderate_evidence_level = r$moderate,
    large_evidence_level = r$large, unsafe_evidence_level = r$unsafe, first_level4_relaxation = r$first_level_reaching_L4,
    strict_to_moderate_change = r$moderate - r$strict,
    strict_level3_before_moderate_level4 = isTRUE(r$strict == 3 && r$moderate >= 4),
    strict_level1_before_moderate_level4 = isTRUE(r$strict == 1 && r$moderate >= 4),
    gates_failed_under_strict = failed, gates_relaxed_by_moderate = if (length(relaxed)) paste(relaxed, collapse = "; ") else "",
    ratio_reportable_strict = as.logical(r$ratio_reportable),
    ratio_reportable_moderate = isTRUE(r$moderate >= 4),
    defensibility_class = cls, interpretation_sentence = interp, caveat_sentence = caveat)
}))
setorder(def, -moderate_evidence_level, -strict_evidence_level, window_label)
exp_fwrite_pub(def, "expanded_moderate_relaxation_defensibility.csv")
def_int <- copy(def)[, compound_display := disp_internal(blind_compound_id)]
exp_fwrite_int(def_int, "moderate_relaxation_defensibility_UNBLINDED.csv")

mod_doc <- function() {
  cnt <- def[, .N, by = defensibility_class]
  cc <- function(k) { v <- cnt[defensibility_class == k, N]; if (length(v)) v else 0L }
  c("# Moderate relaxation - is it defensible?", "",
    "One row per compound/window; see `expanded_moderate_relaxation_defensibility.csv` /",
    "`moderate_relaxation_defensibility_UNBLINDED.csv`. Direction-neutral, descriptive; ATeam = reporter signal.", "",
    "## What moderate relaxation does to each gate (prerequisite for the defensibility claim)",
    MOD_VERDICT,
    sprintf("- Gates DROPPED entirely at moderate: %s. Gates threshold-relaxed: retention and denominator strength.",
            if (length(CORE_DROPPED)) paste(vapply(CORE_DROPPED, `[`, character(1), 1), collapse = ", ") else "none"),
    "- Full per-gate classification: `QC_RELAXATION_EXPLANATION.md`.", "",
    "## Conclusion",
    MOD_CONCL,
    "In all cases it must NOT replace the strict primary result, and moderate-only Level 4 calls are sensitivity-only",
    "candidates, not confirmed proportional local coupling.", "",
    "Evidence Level 4 is not determined by a single probability cutoff; it is a gate-based classification requiring",
    "endpoint response, denominator strength, one-slope adequacy, plate consistency, bounded ratio uncertainty,",
    "retention, and absence of saturation/floor problems.", "",
    "## Defensibility classes (counts)",
    sprintf("- strict_Level4: **%d** (expected 0 under the accepted result)", cc("strict_Level4")),
    sprintf("- near_threshold_candidate (strict L3 -> moderate L4): **%d** - the MOST defensible sensitivity candidates.", cc("near_threshold_candidate")),
    sprintf("- fragile_candidate (strict L1/L2 -> moderate L4): **%d** - weak; treat with caution.", cc("fragile_candidate")),
    sprintf("- large_or_unsafe_only: **%d** - QC-limited, not robust.", cc("large_or_unsafe_only")),
    sprintf("- no_Level4_even_relaxed: **%d**.", cc("no_Level4_even_relaxed")), "",
    "## Per-window verdicts (moderate Level 4 candidates first)",
    unlist(lapply(which(def$moderate_evidence_level >= 4 | def$strict_evidence_level >= 4), function(i)
      sprintf("- **%s** [%s]: %s %s", def$compound_display[i], def$defensibility_class[i], def$interpretation_sentence[i], def$caveat_sentence[i]))),
    "", "Strict gates remain the authoritative primary result; relaxation is sensitivity / candidate prioritization only.")
}
exp_write_pub(mod_doc(), "MODERATE_RELAXATION_DEFENSIBILITY.md")
{ md <- mod_doc(); for (i in seq_along(def_int$blind_compound_id)) md <- gsub(def_int$blind_compound_id[i], def_int$compound_display[i], md, fixed = TRUE)
  writeLines(md, file.path(EXP_INTERNAL, "MODERATE_RELAXATION_DEFENSIBILITY.md")) }

# ===========================================================================
# Figures: mode-aware (blinded public + real-name internal). sf writes PNG+SVG.
# ===========================================================================
make_dotplots <- function(mode, figdir, disp) {
  ok <- c(); bad <- c()
  unlink(list.files(figdir, pattern = "figS(09|10|11).*\\.(png|svg)$", full.names = TRUE))
  sf <- function(p, name, w, h) tryCatch({
    ggsave(file.path(figdir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
    ggsave(file.path(figdir, paste0(name, ".svg")), p, width = w, height = h, device = svglite::svglite, bg = "white")
    ok <<- c(ok, name) }, error = function(e) bad <<- c(bad, sprintf("%s: %s", name, conditionMessage(e))))
  lab <- function(bid) disp(bid)

  # ---- Part 4: figS09 evidence-level dot plot by relaxation ----
  tryCatch({
    m <- melt(ladder, id.vars = c("window_label", "blind_compound_id", "window_type"), measure.vars = RLV,
              variable.name = "relaxation", value.name = "level")
    m[, relaxation := factor(relaxation, levels = RLV)]
    m[, wl := paste0(vapply(blind_compound_id, lab, character(1)), " [", window_type, "]")]
    shp <- c(strict = 16, mild = 16, moderate = 17, large = 15, unsafe = 8)
    p <- ggplot(m, aes(level, reorder(wl, level, max), colour = relaxation, shape = relaxation)) +
      geom_jitter(width = 0.08, height = 0.12, size = 2.6, alpha = 0.9) +
      scale_shape_manual(values = shp) + scale_x_continuous(breaks = 0:4, labels = c("L0", "L1", "L2", "L3", "L4"), limits = c(-0.3, 4.3)) +
      scale_colour_brewer(palette = "Set1") +
      labs(title = "figS09 - evidence level by QC relaxation", x = "evidence level (gate-based, NOT a p-value)", y = "compound [window]",
           colour = "relaxation", shape = "relaxation", subtitle = wrapL("circle=strict/mild, triangle=moderate, square=large, star=unsafe. Strict is the reported result."),
           caption = CAPND) + BASE
    sf(p, "figS09_evidence_level_dotplot_by_relaxation", 11, 7)
  }, error = function(e) bad <<- c(bad, paste("figS09:", conditionMessage(e))))

  # ---- Part 5: figS10 gate-evidence dot plot ----
  tryCatch({
    gl <- gates[, .(window_label, blind_compound_id, window_type,
      `A response` = abs(tA), `morphology response` = abs(tM), `denominator strength` = abs(tA),
      `one-slope adequacy` = as.numeric(one_slope_adequacy), `plate consistency` = as.numeric(plate_consistency),
      `leave-one-plate` = as.numeric(leave_one_plate_ok), `Fieller bounded` = as.numeric(fieller_bounded),
      retention = min_retention, `saturation/floor` = as.numeric(saturation_qc),
      `single-regime` = as.numeric(single_regime), `ratio reportable` = as.numeric(ratio_reportable))]
    gm <- melt(gl, id.vars = c("window_label", "blind_compound_id", "window_type"), variable.name = "gate", value.name = "val")
    isstat <- c("A response", "morphology response", "denominator strength")   # sized by |t|
    gm[, kind := fifelse(gate %in% isstat, "statistical (|t|)", fifelse(gate == "retention", "QC (retention frac)", "non-probability gate"))]
    # pass thresholds match the STRICT gates exactly: responses |t|>=2; denominator |t|>=3.2; retention>=0.60.
    gm[, pass := fifelse(gate == "denominator strength", abs(as.numeric(val)) >= RELAX$strict$denomT,
                  fifelse(gate %in% c("A response", "morphology response"), abs(as.numeric(val)) >= 2,
                  fifelse(gate == "retention", as.numeric(val) >= RELAX$strict$ret, as.logical(val))))]
    gm[, dotsize := fifelse(gate %in% isstat, pmin(abs(as.numeric(val)), 12),
                     fifelse(gate == "retention", as.numeric(val) * 6, 3))]   # t capped at 12; retention scaled; fixed for gates
    gm[, wl := paste0(vapply(blind_compound_id, lab, character(1)), " [", window_type, "]")]
    p <- ggplot(gm, aes(gate, reorder(wl, -as.integer(factor(blind_compound_id))))) +
      geom_point(aes(colour = pass, size = dotsize), alpha = 0.85) +
      scale_colour_manual(values = c(`TRUE` = "#1a9850", `FALSE` = "#d73027"), name = "pass under strict") +
      scale_size_continuous(range = c(1.5, 6), name = "|t| (stat) / retention*6 / fixed (non-prob)") +
      labs(title = "figS10 - component gate evidence under strict gates", x = "gate / test family", y = "compound [window]",
           subtitle = wrapL("Size: statistical gates = |t| (capped 12); retention = fraction*6; non-probability gates = fixed. NO invented p-values."),
           caption = wrapL("Only some gates have p-values. Evidence levels combine statistical tests and structural/QC gates, so this shows component evidence, not a probability of each level. ATeam = reporter signal; direction-neutral.")) +
      BASE + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 8))
    sf(p, "figS10_gate_evidence_dotplot", 11.5, 7)
  }, error = function(e) bad <<- c(bad, paste("figS10:", conditionMessage(e))))

  # ---- Part 6: figS11 limiting-gate dot plot ----
  tryCatch({
    lg <- fread(file.path(EXP_OUT, "expanded_limiting_gate_summary.csv"))
    lg[, wl := paste0(vapply(blind_compound_id, lab, character(1)), " [", window_type, "]")]
    lg2 <- lg[first_gate_blocking_strict_L4 != "none (strict L4)"]
    p <- ggplot(lg2, aes(first_gate_blocking_strict_L4, reorder(wl, -as.integer(factor(blind_compound_id))))) +
      geom_point(aes(colour = limiting_gate_category, shape = moderate_changes_outcome), size = 4, alpha = 0.9) +
      scale_shape_manual(values = c(`TRUE` = 17, `FALSE` = 16), name = "moderate changes outcome") +
      labs(title = "figS11 - first gate blocking strict Level 4", x = "limiting gate", y = "compound [window]", colour = "gate category",
           subtitle = wrapL("First = earliest FAILING gate in the evaluation order (response -> retention -> denominator -> adequacy -> single-regime). Triangle = moderate relaxation flips the outcome."),
           caption = CAPND) + BASE + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 8))
    sf(p, "figS11_limiting_gate_dotplot", 11, 7)
  }, error = function(e) bad <<- c(bad, paste("figS11:", conditionMessage(e))))
  list(ok = ok, bad = bad)
}

# ---- Part 6 table: limiting-gate summary (needed by figS11; write before figures) ----
GATE_CAT <- c(A_response = "statistical", M_response = "statistical", denominator_gate = "statistical",
  one_slope_adequacy = "structural", plate_consistency = "QC", leave_one_plate_ok = "QC",
  fieller_bounded = "ratio-uncertainty", saturation_qc = "structural", retention_qc = "QC", single_regime = "structural")
lim <- rbindlist(lapply(seq_len(nrow(lev)), function(i) {
  r <- lev[i]; failed <- POSGATES[vapply(POSGATES, function(g) isFALSE(as.logical(r[[g]])), logical(1))]
  first_block <- if (isTRUE(r$strict >= 4)) "none (strict L4)" else if (length(failed)) failed[1] else "none"
  cats <- if (length(failed)) unique(GATE_CAT[failed]) else character()
  data.table(compound_display = disp_public(r$blind_compound_id), blind_compound_id = r$blind_compound_id,
    window_label = r$window_label, window_type = r$window_type,
    strict_evidence_level = r$strict, moderate_highest_evidence_level = r$moderate,
    first_gate_blocking_strict_L4 = first_block, all_gates_blocking_strict_L4 = if (length(failed)) paste(failed, collapse = "; ") else "",
    limiting_gate_category = if (first_block %in% names(GATE_CAT)) GATE_CAT[[first_block]] else "none",
    blocking_gate_categories = if (length(cats)) paste(cats, collapse = "; ") else "",
    gates_relaxed_by_moderate = if (length(intersect(failed, RELAXED_BY_MOD))) paste(intersect(failed, RELAXED_BY_MOD), collapse = "; ") else "",
    moderate_changes_outcome = isTRUE(r$moderate > r$strict),
    near_threshold_flag = isTRUE(r$strict == 3 && r$moderate >= 4))
}))
setorder(lim, -moderate_changes_outcome, window_label)
exp_fwrite_pub(lim, "expanded_limiting_gate_summary.csv")
lim_int <- copy(lim)[, compound_display := disp_internal(blind_compound_id)]
exp_fwrite_int(lim_int, "limiting_gate_summary_UNBLINDED.csv")

r1 <- make_dotplots("public", EXP_FIG, disp_public)
r2 <- make_dotplots("internal", EXP_INT_FIG, disp_internal)
if (length(r1$bad) || length(r2$bad)) stop(paste("exp_08 figure errors:", paste(c(r1$bad, r2$bad), collapse = " | ")), call. = FALSE)
cat(sprintf("[exp_08] thresholds(%d gates) + defensibility(%d windows) + limiting-gate(%d) + figS09/10/11 (public+internal). classes: %s\n",
            nrow(thr), nrow(def), nrow(lim), paste(sprintf("%s=%d", def[, .N, by = defensibility_class]$defensibility_class, def[, .N, by = defensibility_class]$N), collapse = " ")))
cat("[exp_08] DONE\n")

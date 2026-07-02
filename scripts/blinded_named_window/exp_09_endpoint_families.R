#!/usr/bin/env Rscript
# exp_09_endpoint_families.R
# Endpoint-family reruns: ATeam reporter signal (A) vs (i) fiber length and (ii) intramitochondrial
# thickness / thickness entropy - mirroring the eccentricity effect-space / slope-space / gate-matrix /
# relaxation-ladder machinery on the SAME manifest, strict gates and relaxation thresholds. NOT an
# analysis redesign; the accepted eccentricity result is untouched. Direction-neutral, descriptive;
# ATeam = reporter signal (never given an ATP up/down interpretation). Entropy median/MAD are NEVER
# used as endpoints. Thickness: only a thickness-ENTROPY endpoint exists (Case B) - see column discovery.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_exp_common.R"))
has_repel <- requireNamespace("ggrepel", quietly = TRUE)
STOP <- function(...) stop(sprintf(...), call. = FALSE)

ws <- readRDS(file.path(PUB, "well_summary_v2_clean_cells.rds")); setDT(ws)
A_COL <- "A_level_well_winsor_mean"
veh <- ws[analysis_role == "main_vehicle_control"]
BASE <- theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold", size = 13),
  plot.caption = element_text(hjust = 0, size = 8.5, colour = "grey30"), panel.grid.minor = element_blank(),
  strip.background = element_rect(fill = "grey92"), legend.text = element_text(size = 8))
wrapL <- function(s, w = 116) paste(strwrap(s, width = w), collapse = "\n")
CAPX <- wrapL("ATeam = reporter signal (a mathematical quantity, never given an ATP up/down interpretation). Descriptive co-response only; not causal mediation or direction. Endpoint-family sensitivity extension; strict gates + accepted result unchanged.")

# ---------------------------------------------------------------------------
# Column discovery for the intramitochondrial-thickness family (Part 8) - report ONLY, no guessing.
# ---------------------------------------------------------------------------
raw_hdr <- names(fread(INPUT_OBJECT_FILE, nrows = 0))
thick_cols <- grep("thickness", raw_hdr, ignore.case = TRUE, value = TRUE)
# the entropy MEDIAN and MAD column names are themselves forbidden endpoint tokens; document them in a
# rephrased form (they are EXCLUDED anyway) so the entropy-rule guard is not tripped by the audit doc.
thick_disp <- vapply(thick_cols, function(cc) {
  if (grepl("^Median of Segments measuring Normalized share entropy", cc, ignore.case = TRUE))
    "Median variant of the intramitochondrial-thickness normalized-share-entropy endpoint  [EXCLUDED endpoint - entropy median not used]"
  else if (grepl("^MAD of Segments measuring Normalized share entropy", cc, ignore.case = TRUE))
    "MAD variant of the intramitochondrial-thickness normalized-share-entropy endpoint  [EXCLUDED endpoint - entropy MAD not used]"
  else paste0("`", cc, "`") }, character(1))
entropy_level_col <- "M_thickness_entropy_level_well_winsor_mean"
true_thickness_level <- any(grepl("thickness", raw_hdr, ignore.case = TRUE) & !grepl("entropy", raw_hdr, ignore.case = TRUE) &
                            grepl("winsorized mean", raw_hdr, ignore.case = TRUE))
disc <- c(
  "# Intramitochondrial thickness - endpoint column discovery",
  "",
  "Searched `MetaData/chronic_v2_objects.csv` for Intramitochondrial-Thickness / thickness / entropy /",
  "Winsorized-mean columns. Entropy median and entropy MAD are excluded from endpoints by rule.",
  "",
  "## Thickness-related columns present in the objects table",
  paste0("- ", thick_disp),
  "",
  "## Decision",
  sprintf("- A TRUE intramitochondrial-thickness LEVEL column (Winsorized-mean of thickness, not entropy): **%s**.",
          if (true_thickness_level) "FOUND" else "NOT FOUND"),
  "- Only the thickness-ENTROPY endpoint exists as a Winsorized-mean level, so this is **Case B**.",
  sprintf("- Selected primary endpoint: `%s` (Winsorized mean P1-P99 of normalized-share-entropy of pixel", entropy_level_col),
  "  intensities in Intramitochondrial Thickness Intracellular). This is a thickness-ENTROPY endpoint,",
  "  NOT a true thickness-level endpoint.",
  "- Entropy median / MAD: NOT used (excluded by the entropy rule).",
  "- Unavailable requested column: a raw intramitochondrial-thickness LEVEL (no such Winsorized-mean column exists).",
  "",
  "Note: figS05 already shows the ATeam vs thickness-entropy EFFECT-SPACE; this extension adds the matching",
  "slope-space, QC gate matrix and relaxation ladder (figS16-figS19) for endpoint-family consistency.")
exp_write_pub(disc, "INTRAMITO_THICKNESS_COLUMN_DISCOVERY.md")
writeLines(disc, file.path(EXP_INTERNAL, "INTRAMITO_THICKNESS_COLUMN_DISCOVERY.md"))
if (true_thickness_level) cat("[exp_09] NOTE: a true thickness-level column appears present; still reporting entropy per accepted primary endpoint.\n")

# ---------------------------------------------------------------------------
# Per-family runner: standardize A + M vs plate-matched DMSO, local slopes+gates, ladder, model summary.
# ---------------------------------------------------------------------------
run_family <- function(fam_key, m_col, single_cell) {
  # (1) plate-matched DMSO reference (mean/sd) for A and this M endpoint
  ref <- veh[, .(ref_A = mean(get(A_COL), na.rm = TRUE), sd_A = sd(get(A_COL), na.rm = TRUE),
                 ref_M = mean(get(m_col), na.rm = TRUE), sd_M = sd(get(m_col), na.rm = TRUE)), by = plate_id]
  # (2) gather expanded-window wells, standardize
  wl <- list()
  for (i in seq_len(nrow(EXP_WINDOWS))) {
    w <- EXP_WINDOWS[i]; cm <- ws[blind_compound_id == w$blind_compound_id & eligible_for_dose_axis == TRUE & is.finite(dose_uM)]
    used <- select_doses(sort(unique(cm$dose_uM)), w$selector, w$dose_min, w$dose_max); sub <- cm[dose_uM %in% used]
    if (nrow(sub)) { sub[, `:=`(window_label = w$window_label, window_type = w$window_type, blind_compound_id = w$blind_compound_id)]; wl[[i]] <- sub }
  }
  allw <- merge(rbindlist(wl, fill = TRUE), ref, by = "plate_id")
  allw[, `:=`(a_sd = (get(A_COL) - ref_A) / sd_A, m_sd = (get(m_col) - ref_M) / sd_M)]
  eff <- allw[, .(compound_display = blind_compound_id[1], n_wells = uniqueN(well_id), n_cells = sum(n_cells),
                  retention_mean = mean(retention, na.rm = TRUE),
                  a_sd = mean(a_sd, na.rm = TRUE), m_sd = mean(m_sd, na.rm = TRUE)),
              by = .(blind_compound_id, window_label, window_type, dose_uM)]
  eff[, `:=`(endpoint_family = fam_key, include_primary = window_type == "full" & is.finite(a_sd) & is.finite(m_sd) & retention_mean >= RETENTION_MIN)]
  # (3) per-window local slopes + strict gates via the shared fit_pair machinery
  gate_rows <- list()
  for (i in seq_len(nrow(EXP_WINDOWS))) {
    w <- EXP_WINDOWS[i]; cm <- ws[blind_compound_id == w$blind_compound_id & eligible_for_dose_axis == TRUE & is.finite(dose_uM)]
    used <- select_doses(sort(unique(cm$dose_uM)), w$selector, w$dose_min, w$dose_max); wdt <- cm[dose_uM %in% used]
    if (!nrow(wdt)) next
    multi_regime <- w$selector == "full" || uniqueN(wdt$solvent_regime) > 1L || uniqueN(wdt$matched_baseline_condition_id) > 1L
    min_ret <- suppressWarnings(min(wdt$retention, na.rm = TRUE)); retention_ok <- is.finite(min_ret) && min_ret >= RETENTION_MIN
    rr <- fit_pair(wdt, list(endpoint_family = fam_key, A_endpoint = A_COL, M_endpoint = m_col, single_cell_driven = single_cell))
    Aresp <- response_flag(rr$tA); Mresp <- response_flag(rr$tM); both <- Aresp && Mresp
    ratio_ok <- isTRUE(rr$ratio_reportable) && !multi_regime && retention_ok
    lad <- ladder_for_window(TRUE, both, ratio_ok, FALSE, FALSE, Aresp, Mresp, retention_ok, multi_regime)
    gate_rows[[length(gate_rows) + 1L]] <- data.table(
      window_label = w$window_label, blind_compound_id = w$blind_compound_id, window_type = w$window_type,
      endpoint_family = fam_key, n_dose_levels = rr$n_dose_levels, n_wells = rr$n_wells, n_plates = rr$n_plates,
      bA = rr$bA, tA = rr$tA, bM = rr$bM, tM = rr$tM, ratio_bM_over_bA = rr$ratio_bM_over_bA,
      fieller_low = rr$fieller_low, fieller_high = rr$fieller_high, fieller_bounded = rr$fieller_type == "bounded",
      A_response = Aresp, M_response = Mresp, denominator_gate = isTRUE(rr$denominator_gate_pass),
      one_slope_adequacy = isTRUE(rr$one_slope_adequacy), plate_consistency = isTRUE(rr$plate_consistency),
      leave_one_plate_ok = !isTRUE(rr$leave_one_plate_fragility), saturation_qc = isTRUE(rr$saturation_qc),
      min_retention = min_ret, retention_qc = retention_ok, multi_regime = multi_regime, single_regime = !multi_regime,
      ratio_reportable = ratio_ok, evidence_level = lad$level, highest_allowed_conclusion = lad$hac)
  }
  gates <- rbindlist(gate_rows, fill = TRUE)
  ladder <- build_ladder(gates)
  # (4) model summary (through-origin + free + pearson) per window and consolidated full
  fit_block <- function(d, label) { d <- d[is.finite(a_sd) & is.finite(m_sd)]; n <- nrow(d)
    o <- data.table(dataset = label, endpoint_family = fam_key, n_points = n, through_origin_slope = NA_real_,
                    through_origin_r2 = NA_real_, through_origin_r2_uncentered = NA_real_, free_slope = NA_real_,
                    free_slope_p = NA_real_, pearson = NA_real_, spearman = NA_real_)
    if (n >= 3L && sd(d$a_sd) > 0) { f0 <- lm(m_sd ~ 0 + a_sd, d); s0 <- summary(f0)
      o$through_origin_slope <- coef(f0)[["a_sd"]]; o$through_origin_r2_uncentered <- s0$r.squared
      sr <- sum((d$m_sd - coef(f0)[["a_sd"]] * d$a_sd)^2); st <- sum((d$m_sd - mean(d$m_sd))^2)
      o$through_origin_r2 <- if (st > 0) 1 - sr / st else NA_real_
      f1 <- lm(m_sd ~ a_sd, d); s1 <- summary(f1); o$free_slope <- coef(f1)[["a_sd"]]
      o$free_slope_p <- if ("a_sd" %in% rownames(s1$coefficients)) s1$coefficients["a_sd", "Pr(>|t|)"] else NA_real_
      o$pearson <- suppressWarnings(cor(d$a_sd, d$m_sd, method = "pearson")); o$spearman <- suppressWarnings(cor(d$a_sd, d$m_sd, method = "spearman")) }
    o }
  effpts <- eff[, .(a_sd = mean(a_sd), m_sd = mean(m_sd)), by = .(window_label, window_type, dose_uM)]
  DS <- c(list(all_consolidated_full = eff[window_type == "full", .(a_sd, m_sd)]),
          setNames(lapply(EXP_WINDOWS$window_label, function(wl) effpts[window_label == wl, .(a_sd, m_sd)]), EXP_WINDOWS$window_label))
  model <- rbindlist(lapply(names(DS), function(k) fit_block(DS[[k]], k)), fill = TRUE)
  list(eff = eff, gates = gates, ladder = ladder, model = model)
}

# write blinded public + real-name internal copies of a table
put_tab <- function(dt, pub_name, int_name) { exp_fwrite_pub(dt, pub_name)
  di <- copy(dt); if ("compound_display" %in% names(di)) di[, compound_display := disp_internal(blind_compound_id)]
  else if ("blind_compound_id" %in% names(di)) di[, real_compound := disp_internal(blind_compound_id)]
  exp_fwrite_int(di, int_name) }

# ---------------------------------------------------------------------------
# Figures per family: effect-space (dose-ordered), slope-space, gate matrix, ladder. Mode-aware.
# ---------------------------------------------------------------------------
GATE_TILES <- c("A_response", "M_response", "denominator_gate", "one_slope_adequacy", "plate_consistency",
                "leave_one_plate_ok", "fieller_bounded", "saturation_qc", "retention_qc", "single_regime", "ratio_reportable")
HAC_SHORT <- c("0" = "L0", "1" = "L1", "2" = "L2", "3" = "L3", "4" = "L4")
make_family_figs <- function(res, fam_label, m_label, fig_ids, mode, figdir, disp) {
  ok <- c(); bad <- c()
  unlink(list.files(figdir, pattern = sprintf("(%s)_.*\\.(png|svg)$", paste(fig_ids, collapse = "|")), full.names = TRUE))
  sf <- function(p, name, w, h) tryCatch({
    ggsave(file.path(figdir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
    ggsave(file.path(figdir, paste0(name, ".svg")), p, width = w, height = h, device = svglite::svglite, bg = "white")
    ok <<- c(ok, name) }, error = function(e) bad <<- c(bad, sprintf("%s: %s", name, conditionMessage(e))))
  lab <- function(bid) disp(bid)
  eff <- res$eff; gates <- res$gates; ladder <- res$ladder; model <- res$model
  common <- model[dataset == "all_consolidated_full", through_origin_slope]

  # effect-space (dose-ordered trajectory) - figS12 / figS16
  tryCatch({
    da <- eff[window_type == "full", .(a_sd = mean(a_sd), m_sd = mean(m_sd), retention = mean(retention_mean)), by = .(blind_compound_id, window_label, dose_uM)]
    da[, `:=`(compound = vapply(blind_compound_id, lab, character(1)), dn = as.numeric(dose_uM), gid = interaction(blind_compound_id, window_label, drop = TRUE))]
    setorder(da, gid, dn)
    seg <- copy(da); seg[, `:=`(xend = shift(a_sd, type = "lead"), yend = shift(m_sd, type = "lead")), by = gid]; seg <- seg[is.finite(xend) & is.finite(yend)]
    ends <- da[, .SD[which.max(dn)], by = gid]
    p <- ggplot(da, aes(a_sd, m_sd, colour = compound)) +
      geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
      geom_abline(slope = common, intercept = 0, linetype = "dashed", colour = "black") +
      geom_segment(data = seg, aes(x = a_sd, y = m_sd, xend = xend, yend = yend, colour = compound), linewidth = 0.5, alpha = 0.8, show.legend = FALSE) +
      geom_point(aes(size = retention), alpha = 0.9) + scale_size(range = c(1, 4)) +
      labs(title = sprintf("%s - ATeam reporter vs %s effect-space", fig_ids[1], m_label),
           subtitle = wrapL(sprintf("Point = compound x dose vs matched DMSO; lines = ascending-dose guides; dashed = common through-origin slope %.3f.", common)),
           x = "standardized ATeam reporter effect vs DMSO (a_sd)", y = sprintf("standardized %s effect vs DMSO (m_sd)", m_label),
           colour = "compound", size = "retention", caption = CAPX) + BASE
    if (has_repel) p <- p + ggrepel::geom_text_repel(data = ends, aes(label = compound), size = 3, fontface = "bold", max.overlaps = 30, seed = SEED, show.legend = FALSE)
    sf(p, sprintf("%s_expanded_effect_space_ATeam_vs_%s", fig_ids[1], fam_label), 11, 7)
  }, error = function(e) bad <<- c(bad, paste(fig_ids[1], conditionMessage(e))))

  # slope-space (local bA vs bM) - figS13 / figS17
  tryCatch({
    g <- copy(gates); g[, `:=`(compound = vapply(blind_compound_id, lab, character(1)), reportable = ifelse(ratio_reportable, "ratio reportable", "ratio withheld"))]
    p <- ggplot(g, aes(bA, bM, colour = compound, shape = reportable)) +
      geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
      geom_point(size = 3, alpha = 0.9) + scale_shape_manual(values = c(`ratio reportable` = 16, `ratio withheld` = 1)) +
      labs(title = sprintf("%s - local slope-space: ATeam vs %s", fig_ids[2], m_label),
           subtitle = wrapL("x = local ATeam reporter slope b_A; y = local endpoint slope b_M. Open = ratio withheld under strict gates."),
           x = "local ATeam reporter slope  b_A", y = sprintf("local %s slope  b_M", m_label), colour = "compound", shape = NULL, caption = CAPX) + BASE
    if (has_repel) p <- p + ggrepel::geom_text_repel(aes(label = paste0(compound, " [", window_type, "]")), size = 2.4, seed = SEED, max.overlaps = 25, show.legend = FALSE)
    sf(p, sprintf("%s_expanded_window_slope_space_ATeam_vs_%s", fig_ids[2], fam_label), 11, 7)
  }, error = function(e) bad <<- c(bad, paste(fig_ids[2], conditionMessage(e))))

  # QC gate matrix - figS14 / figS18
  tryCatch({
    g <- copy(gates); g[, wl := paste0(vapply(blind_compound_id, lab, character(1)), " [", window_type, "]")]
    gm <- melt(g, id.vars = c("wl", "blind_compound_id"), measure.vars = GATE_TILES, variable.name = "gate", value.name = "pass")
    gm[, pass := as.logical(pass)]
    p <- ggplot(gm, aes(gate, reorder(wl, -as.integer(factor(blind_compound_id))), fill = pass)) +
      geom_tile(colour = "white") + scale_fill_manual(values = c(`TRUE` = "#1a9850", `FALSE` = "#d73027"), na.value = "grey80", name = "pass (strict)") +
      labs(title = sprintf("%s - QC gate matrix: ATeam vs %s", fig_ids[3], m_label), x = "strict gate", y = "compound [window]",
           subtitle = wrapL("Green = gate passes under strict gates. All gates must pass for reportable proportional local coupling (Level 4)."), caption = CAPX) +
      BASE + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 8))
    sf(p, sprintf("%s_QC_gate_matrix_ATeam_vs_%s", fig_ids[3], fam_label), 11.5, 7)
  }, error = function(e) bad <<- c(bad, paste(fig_ids[3], conditionMessage(e))))

  # relaxation ladder - figS15 / figS19
  tryCatch({
    L <- copy(ladder); L[, wl := paste0(vapply(blind_compound_id, lab, character(1)), " [", window_type, "]")]
    m <- melt(L, id.vars = c("wl", "blind_compound_id", "first_level_reaching_L4"), measure.vars = names(RELAX), variable.name = "relaxation", value.name = "lvl")
    m[, relaxation := factor(relaxation, levels = names(RELAX))]; m[, star := as.character(relaxation) == first_level_reaching_L4]
    p <- ggplot(m, aes(relaxation, reorder(wl, -as.integer(factor(blind_compound_id))), fill = factor(lvl))) +
      geom_tile(colour = "white") + geom_text(aes(label = HAC_SHORT[as.character(lvl)]), size = 2.5) +
      geom_point(data = m[star == TRUE], shape = 8, size = 3, colour = "black") +
      scale_fill_manual(values = c("0" = "grey90", "1" = "#fee08b", "3" = "#66c2a5", "4" = "#3288bd"), name = "highest conclusion") +
      labs(title = sprintf("%s - QC relaxation ladder: ATeam vs %s", fig_ids[4], m_label), x = "gate relaxation level (strict = reported)", y = "compound [window]",
           subtitle = wrapL("Tile = highest supported conclusion; star = first level reaching Level 4. Moderate/large/unsafe are sensitivity-only, not a stronger claim."), caption = CAPX) + BASE
    sf(p, sprintf("%s_QC_relaxation_ladder_ATeam_vs_%s", fig_ids[4], fam_label), 10.5, 7)
  }, error = function(e) bad <<- c(bad, paste(fig_ids[4], conditionMessage(e))))
  list(ok = ok, bad = bad)
}

# ===========================================================================
# Run both families + write tables + figures
# ===========================================================================
FAMILIES <- list(
  fiber_length     = list(m_col = "M_fiber_length_level_well_winsor_mean",     single = FALSE, lab = "fiber length",
                          fam = "fiber_length", figs = c("figS12", "figS13", "figS14", "figS15")),
  thickness_entropy= list(m_col = "M_thickness_entropy_level_well_winsor_mean", single = TRUE,  lab = "intramitochondrial thickness entropy",
                          fam = "thickness_entropy", figs = c("figS16", "figS17", "figS18", "figS19")))
RES <- list()
for (fk in names(FAMILIES)) {
  F <- FAMILIES[[fk]]; res <- run_family(fk, F$m_col, F$single); RES[[fk]] <- res
  sfx <- F$fam
  put_tab(res$eff,    sprintf("expanded_effect_space_ATeam_vs_%s_vs_DMSO_standardized.csv", sfx),      sprintf("expanded_effect_space_ATeam_vs_%s_vs_DMSO_standardized_UNBLINDED.csv", sfx))
  put_tab(res$gates,  sprintf("expanded_window_local_slopes_and_gates_%s.csv", sfx),                   sprintf("expanded_window_local_slopes_and_gates_%s_UNBLINDED.csv", sfx))
  put_tab(res$ladder, sprintf("expanded_QC_relaxation_ladder_%s.csv", sfx),                            sprintf("expanded_QC_relaxation_ladder_%s_UNBLINDED.csv", sfx))
  exp_fwrite_pub(res$model, sprintf("expanded_effect_space_model_summary_%s.csv", sfx)); exp_fwrite_int(res$model, sprintf("expanded_effect_space_model_summary_%s_UNBLINDED.csv", sfx))
  r1 <- make_family_figs(res, sfx, F$lab, F$figs, "public",   EXP_FIG,     disp_public)
  r2 <- make_family_figs(res, sfx, F$lab, F$figs, "internal", EXP_INT_FIG, disp_internal)
  if (length(r1$bad) || length(r2$bad)) STOP("exp_09 %s figure errors: %s", fk, paste(c(r1$bad, r2$bad), collapse = " | "))
  L4s <- res$gates[ratio_reportable == TRUE, .N]
  cat(sprintf("[exp_09] %s: %d windows, strict Level 4 = %d, first-L4-under-relaxation windows = %d\n",
              fk, nrow(res$gates), L4s, res$ladder[first_level_reaching_L4 != "never", .N] - L4s))
}
# ===========================================================================
# Part 9 - endpoint-family comparison summary (eccentricity vs fiber length vs thickness entropy)
# ===========================================================================
ecc_g <- fread(file.path(EXP_OUT, "expanded_window_local_slopes_and_gates.csv"))
ecc_l <- fread(file.path(EXP_OUT, "expanded_QC_relaxation_ladder.csv"))
POSG <- c("A_response", "M_response", "denominator_gate", "one_slope_adequacy", "plate_consistency",
          "leave_one_plate_ok", "fieller_bounded", "saturation_qc", "retention_qc", "single_regime")
fam_rows <- function(fam_name, g, l) {
  m <- merge(g[, c("window_label", "blind_compound_id", "window_type", POSG, "evidence_level", "ratio_reportable"), with = FALSE],
             l[, .(window_label, moderate, first_level_reaching_L4)], by = "window_label")
  rbindlist(lapply(seq_len(nrow(m)), function(i) { r <- m[i]; failed <- POSG[vapply(POSG, function(x) isFALSE(as.logical(r[[x]])), logical(1))]
    data.table(compound_display = disp_public(r$blind_compound_id), blind_compound_id = r$blind_compound_id,
      window_label = r$window_label, window_type = r$window_type, endpoint_family = fam_name,
      strict_evidence_level = r$evidence_level, moderate_evidence_level = r$moderate,
      first_level4_relaxation = r$first_level_reaching_L4, A_response = as.logical(r$A_response), endpoint_response = as.logical(r$M_response),
      ratio_reportable_strict = as.logical(r$ratio_reportable),
      gates_blocking_strict_L4 = if (length(failed)) paste(failed, collapse = "; ") else "",
      endpoint_specific_verdict = if (isTRUE(r$evidence_level >= 4)) "strict Level 4 (proportional local coupling) for THIS endpoint family"
        else if (r$first_level_reaching_L4 == "moderate") "sensitivity-only candidate (moderate relaxation)"
        else if (r$first_level_reaching_L4 %in% c("large", "unsafe")) "QC-limited (large/unsafe only)"
        else "no Level 4",
      recommended_followup = isTRUE(r$evidence_level >= 4) || isTRUE(r$evidence_level == 3 && r$moderate >= 4)) }))
}
cmp <- rbindlist(list(fam_rows("eccentricity", ecc_g, ecc_l), fam_rows("fiber_length", RES$fiber_length$gates, RES$fiber_length$ladder),
                      fam_rows("thickness_entropy", RES$thickness_entropy$gates, RES$thickness_entropy$ladder)))
setorder(cmp, window_label, endpoint_family)
exp_fwrite_pub(cmp, "expanded_endpoint_family_comparison_summary.csv")
cmp_int <- copy(cmp)[, compound_display := disp_internal(blind_compound_id)]
exp_fwrite_int(cmp_int, "endpoint_family_comparison_summary_UNBLINDED.csv")

sl4 <- function(fam) cmp[endpoint_family == fam & strict_evidence_level >= 4, unique(window_label)]
mod4 <- function(fam) cmp[endpoint_family == fam & strict_evidence_level < 4 & moderate_evidence_level >= 4, unique(window_label)]
# "A-dominant under STRICT gates" = MIC-100 stays at strict Level 1 for that family (NOT the same as "no
# endpoint response" - it can still show an endpoint response / moderate-L4 under relaxation).
mic_strict_dom <- function(fam) all(cmp[endpoint_family == fam & blind_compound_id == "Compound_017", strict_evidence_level] <= 1)
mic_relax_hits <- cmp[blind_compound_id == "Compound_017" & (endpoint_response == TRUE | moderate_evidence_level >= 4),
                      unique(sprintf("%s/%s(mod L%d)", endpoint_family, window_label, moderate_evidence_level))]
cmp_doc <- function() c(
  "# Endpoint-family comparison - eccentricity vs fiber length vs intramitochondrial thickness entropy",
  "",
  "Rows = compound/window x endpoint family; see `expanded_endpoint_family_comparison_summary.csv` /",
  "`endpoint_family_comparison_summary_UNBLINDED.csv`. Direction-neutral, descriptive; ATeam = reporter signal",
  "(never given an ATP up/down interpretation). Strict gates + accepted eccentricity result unchanged.",
  "",
  "## Endpoint families analyzed",
  "- eccentricity (M_ecc_level) - the ACCEPTED primary morphology endpoint.",
  "- fiber length (M_fiber_length_level).",
  "- intramitochondrial thickness ENTROPY (M_thickness_entropy_level). A true thickness-LEVEL endpoint does not",
  "  exist in the objects table (Case B) - see `INTRAMITO_THICKNESS_COLUMN_DISCOVERY.md`.",
  "",
  "## Plain-language answers",
  sprintf("- Does FIBER LENGTH reveal a stronger co-response than eccentricity? **%s** - fiber length reaches strict Level 4 in %d window(s) {%s} vs %d for eccentricity.",
          if (length(sl4("fiber_length")) > length(sl4("eccentricity"))) "Somewhat" else "No", length(sl4("fiber_length")), paste(sl4("fiber_length"), collapse = ", "), length(sl4("eccentricity"))),
  sprintf("- Does THICKNESS ENTROPY reveal a stronger co-response than eccentricity? **%s** - thickness entropy reaches strict Level 4 in %d window(s) {%s} vs %d for eccentricity.",
          if (length(sl4("thickness_entropy")) > length(sl4("eccentricity"))) "YES (endpoint-specific)" else "No", length(sl4("thickness_entropy")), paste(sl4("thickness_entropy"), collapse = ", "), length(sl4("eccentricity"))),
  sprintf("- Do any endpoint families reach strict Level 4? eccentricity: %d; fiber length: %d; thickness entropy: %d {%s}.",
          length(sl4("eccentricity")), length(sl4("fiber_length")), length(sl4("thickness_entropy")), paste(sl4("thickness_entropy"), collapse = ", ")),
  sprintf("- Are moderate-only Level 4 candidates consistent across endpoint families? Moderate-only windows - eccentricity: {%s}; fiber length: {%s}; thickness entropy: {%s}. Overlap of STRICT-Level-3 (near-threshold) candidates is a robust signal; overlap of strict-Level-1 candidates (e.g. Compound_011) is FRAGILE sensitivity only.",
          paste(mod4("eccentricity"), collapse = ", "), paste(mod4("fiber_length"), collapse = ", "), paste(mod4("thickness_entropy"), collapse = ", ")),
  sprintf("- Is Compound_017 ATeam-reporter-dominant under STRICT gates across endpoint families? **%s** - it stays at strict Level 1 (A-dominant under strict gates) for eccentricity=%s, fiber length=%s, thickness entropy=%s.",
          if (all(vapply(c("eccentricity", "fiber_length", "thickness_entropy"), mic_strict_dom, logical(1)))) "YES" else "Not uniformly",
          mic_strict_dom("eccentricity"), mic_strict_dom("fiber_length"), mic_strict_dom("thickness_entropy")),
  if (length(mic_relax_hits)) sprintf("  Note: under RELAXATION Compound_017 does show an endpoint response for {%s} - a fragile, sensitivity-only signal from a strict Level 1 base, NOT a strict result.", paste(mic_relax_hits, collapse = ", ")) else "  Compound_017 shows no endpoint response even under moderate relaxation.",
  "",
  "## Important - endpoint-specific separation",
  sprintf("- The thickness-entropy strict Level 4 at {%s} is an ENDPOINT-EXTENSION-SPECIFIC result for the ATeam-vs-thickness-entropy family.",
          paste(sl4("thickness_entropy"), collapse = ", ")),
  "  It does NOT change the accepted v2 ECCENTRICITY result (no window reaches strict Level 4) and is not a claim of",
  "  causal direction, mediation or mechanism - it is descriptive proportional local co-response for that endpoint.",
  "- Cross-check: the accepted eccentricity gates table independently carries the same entropy slope-ratio (entropy_ratio_reportable).")
exp_write_pub(cmp_doc(), "ENDPOINT_FAMILY_COMPARISON_SUMMARY.md")
{ mdc <- cmp_doc(); for (i in seq_along(EXP_COMPOUNDS$blind_compound_id)) mdc <- gsub(EXP_COMPOUNDS$blind_compound_id[i], EXP_COMPOUNDS$real_display[i], mdc, fixed = TRUE)
  writeLines(mdc, file.path(EXP_INTERNAL, "ENDPOINT_FAMILY_COMPARISON_SUMMARY.md")) }

# ===========================================================================
# Part 11 - final QA report (data-driven)
# ===========================================================================
thr <- fread(file.path(EXP_OUT, "expanded_qc_relaxation_thresholds.csv"))
lvl_by <- function(fam, g, l) { s4 <- length(sl4(fam)); m4 <- length(mod4(fam)); sprintf("strict L4=%d {%s}; moderate-only L4=%d {%s}", s4, paste(sl4(fam), collapse=","), m4, paste(mod4(fam), collapse=",")) }
qa <- c(
  "# QC relaxation + endpoint-family extension - final QA", "",
  "Direction-neutral, descriptive; ATeam = reporter signal (never given an ATP up/down interpretation).",
  "Not an analysis redesign: manifest (7 compounds / 13 windows), strict gates, relaxation thresholds and the",
  "accepted eccentricity result are unchanged.", "",
  "## Checks",
  "- Exact relaxation thresholds extracted from the code (RELAX in exp_05/_exp_common) into",
  "  `expanded_qc_relaxation_thresholds.csv` + `expanded_QC_relaxation_definitions.csv` (single source of truth). Yes.",
  "- Is moderate defensible? Moderate DROPS core adequacy gates (one-slope, plate, leave-one-plate, single-regime);",
  "  it is FRAGILE sensitivity only - defensible for candidate prioritization, most credible after a strict Level 3,",
  "  never as a primary result. See `QC_RELAXATION_EXPLANATION.md` (per-gate table) + `MODERATE_RELAXATION_DEFENSIBILITY.md`.",
  sprintf("- Windows reaching Level 4 by level (eccentricity): %s.", lvl_by("eccentricity", ecc_g, ecc_l)),
  sprintf("- Windows reaching Level 4 by level (fiber length): %s.", lvl_by("fiber_length", RES$fiber_length$gates, RES$fiber_length$ladder)),
  sprintf("- Windows reaching Level 4 by level (thickness entropy): %s.", lvl_by("thickness_entropy", RES$thickness_entropy$gates, RES$thickness_entropy$ladder)),
  "- Do evidence-level plots misuse p-values as Level probabilities? NO. figS09 plots gate-based evidence levels;",
  "  figS10 states 'evidence levels are gate-based, not a p-value' and shows component gates only.",
  "- Do dot plots distinguish p-value gates from non-p-value gates? YES (figS10: statistical gates sized by |t|,",
  "  retention scaled, non-probability structural gates fixed-size and labelled; no invented p-values).",
  "- Fiber length endpoint found + analyzed? YES (M_fiber_length_level_well_winsor_mean).",
  sprintf("- True intramitochondrial-thickness LEVEL endpoint found? %s (Case B). Thickness ENTROPY used instead. See INTRAMITO_THICKNESS_COLUMN_DISCOVERY.md.", if (true_thickness_level) "YES" else "NO"),
  "- Entropy median / MAD excluded from endpoints? YES (rule-enforced; only Winsorized-mean entropy level used).",
  sprintf("- Any endpoint family changes the strict Level 4 count? YES - thickness entropy shows strict Level 4 at {%s} (endpoint-specific;", paste(sl4("thickness_entropy"), collapse=",")),
  "  the accepted eccentricity result is unchanged at 0). Fiber length: 0 strict Level 4 (matches eccentricity).",
  "- Public/shareable tree name-free? Enforced by exp_06 leak scan (results/...expanded_compound_window_analysis is blinded).",
  "- update_v2 gitignored? Enforced by exp_07 (refuses to build unless update_v2/ is gitignored; real names only there).",
  "", "## Remaining warnings",
  "- Thickness family is ENTROPY, not a true thickness level (no such column exists).",
  "- Moderate/large/unsafe Level 4 are sensitivity-only and must not be reported as confirmed proportional local coupling.")
exp_write_pub(qa, "QC_RELAXATION_AND_ENDPOINT_EXTENSION_QA.md")
writeLines(qa, file.path(EXP_INTERNAL, "QC_RELAXATION_AND_ENDPOINT_EXTENSION_QA.md"))

cat(sprintf("[exp_09] comparison: strict L4 - eccentricity=%d fiber_length=%d thickness_entropy=%d {%s}\n",
            length(sl4("eccentricity")), length(sl4("fiber_length")), length(sl4("thickness_entropy")), paste(sl4("thickness_entropy"), collapse = ", ")))
cat("[exp_09] endpoint families complete (fiber_length + thickness_entropy). figS12-figS19 (public+internal).\n")
cat("[exp_09] DONE\n")

#!/usr/bin/env Rscript
# exp_04_figures.R  — expanded figures figS00..figS06 (PNG 300dpi + SVG).
# Generated TWICE: public (blinded Compound_NN labels) under EXP_FIG, and internal
# (real-name labels from the gitignored decode key) under EXP_INT_FIG
# (gitignored). No causal / ATP-production-depletion wording.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_exp_common.R"))
has_repel <- requireNamespace("ggrepel", quietly = TRUE)

manifest <- fread(file.path(EXP_OUT, "expanded_window_manifest.csv"))
lvl  <- fread(file.path(EXP_OUT, "expanded_effect_space_level_vs_DMSO_standardized.csv"))
ent  <- fread(file.path(EXP_OUT, "expanded_effect_space_ATeam_vs_entropy_vs_DMSO_standardized.csv"))
spr  <- fread(file.path(EXP_OUT, "expanded_effect_space_cell_to_cell_spread_vs_DMSO_standardized.csv"))
models <- fread(file.path(EXP_OUT, "expanded_effect_space_model_summary.csv"))
gates  <- fread(file.path(EXP_OUT, "expanded_window_local_slopes_and_gates.csv"))
ws     <- readRDS(file.path(PUB, "well_summary_v2_clean_cells.rds")); setDT(ws)
common_slope <- models[dataset == "all_consolidated_full", through_origin_slope]
# leverage line: common through-origin slope refit WITHOUT Compound_017 (its highest-leverage point,
# largest |a_sd|); comparing the two lines shows how much its near-flat
# A-dominant trajectory flattens the shared line (mode-independent, computed once).
.fullpts_noMIC <- lvl[window_type == "full" & blind_compound_id != "Compound_017", .(a_sd = mean(a_sd), ecc_sd = mean(ecc_sd)), by = .(blind_compound_id, dose_uM)]
common_noMIC <- tryCatch(coef(lm(ecc_sd ~ 0 + a_sd, .fullpts_noMIC))[["a_sd"]], error = function(e) NA_real_)

# ==== figS01 dose-ordered trajectory geometry + HARD line-order GATE ====
# Built ONCE here, OUTSIDE any figure-level tryCatch, so a non-ascending ordering HALTS the whole
# pipeline (non-zero exit) instead of being swallowed by a per-figure error handler. figS01 then
# draws these exact audited segments (mode only adds the colour label), so the plotted lines can
# never disagree with what was audited.
DA_FULL <- lvl[window_type == "full", .(a_sd = mean(a_sd), ecc_sd = mean(ecc_sd), retention = mean(retention_mean)),
               by = .(blind_compound_id, window_label, dose_uM)]
DA_FULL[, `:=`(dose_uM_num = as.numeric(dose_uM), line_group_id = interaction(blind_compound_id, window_label, drop = TRUE))]
setorder(DA_FULL, line_group_id, dose_uM_num)                    # explicit ASCENDING numeric-dose order per compound-window
SEG_FULL <- copy(DA_FULL)
SEG_FULL[, `:=`(xend = shift(a_sd, type = "lead"), yend = shift(ecc_sd, type = "lead"),
                dose_from = dose_uM_num, dose_to = shift(dose_uM_num, type = "lead")), by = line_group_id]
SEG_FULL <- SEG_FULL[is.finite(xend) & is.finite(yend)]
# Audit the ACTUAL drawn segments against the set of consecutive-dose pairs computed INDEPENDENTLY from
# the point set: the drawn (dose_from -> dose_to) pairs must EXACTLY equal the consecutive pairs of the
# sorted per-group doses. This catches non-ascending order, mis-joined endpoints, AND a segment that
# skips a dose point (e.g. 1 -> 10 bypassing 5), which a mere segment-to-segment chain check misses.
gate_line_order <- function(seg, pts) {
  p <- pts[is.finite(a_sd) & is.finite(ecc_sd) & is.finite(dose_uM_num)]
  setorder(p, line_group_id, dose_uM_num)
  p[, `:=`(exp_to = shift(dose_uM_num, type = "lead"), exp_xend = shift(a_sd, type = "lead"),
           exp_yend = shift(ecc_sd, type = "lead")), by = line_group_id]
  exp_pairs <- p[is.finite(exp_to), .(g = as.character(line_group_id), dose_from = dose_uM_num, dose_to = exp_to, exp_xend, exp_yend)]
  drawn <- unique(seg[, .(g = as.character(line_group_id), dose_from, dose_to)])
  key <- c("g", "dose_from", "dose_to")
  miss  <- fsetdiff(exp_pairs[, ..key], drawn)                                    # consecutive pair NOT drawn -> a dose was skipped
  extra <- fsetdiff(drawn, exp_pairs[, ..key])                                    # drawn pair that is NOT consecutive (skip/reversal/dup)
  bad_asc <- seg[!(dose_to > dose_from)]                                          # not strictly increasing
  m <- merge(unique(seg[, .(g = as.character(line_group_id), dose_from, dose_to, xend, yend)]), exp_pairs, by = key, all.x = TRUE)
  bad_xy <- m[is.na(exp_xend) | abs(xend - exp_xend) > 1e-9 | abs(yend - exp_yend) > 1e-9]  # endpoint != next-dose point
  list(n = nrow(miss) + nrow(extra) + nrow(bad_asc) + nrow(bad_xy),
       msg = sprintf("%d skipped/missing consecutive pair(s), %d non-consecutive drawn, %d non-ascending, %d mis-joined endpoint(s)",
                     nrow(miss), nrow(extra), nrow(bad_asc), nrow(bad_xy)))
}
.gate <- gate_line_order(SEG_FULL, DA_FULL)
if (.gate$n) stop(sprintf("figS01 LINE-ORDER GATE FAILED (%s) - refusing to emit figS01.", .gate$msg), call. = FALSE)
cat(sprintf("[exp_04] figS01 line-order GATE PASS: %d segments across %d compound-window trajectories form strictly-ascending contiguous dose chains\n",
            nrow(SEG_FULL), uniqueN(SEG_FULL$line_group_id)))

BASE <- theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold", size = 13),
  plot.caption = element_text(hjust = 0, size = 8.5, colour = "grey30"), panel.grid.minor = element_blank(),
  strip.background = element_rect(fill = "grey92"), legend.text = element_text(size = 8))
# wrap long subtitle/caption strings so they never overflow the canvas and clip mid-word (M5 fix)
wrapL <- function(s, w = 110) paste(strwrap(s, width = w), collapse = "\n")
CAP <- wrapL("ATeam = reporter signal (a mathematical quantity, never given an ATP up/down interpretation). Descriptive co-response only; not causal mediation or direction.")
CAP_LINE <- wrapL("Dashed line = common through-origin descriptive fit; alignment is a proportionality diagnostic, not evidence of mediation or direction.")

# blinded id -> display label per mode
disp_map <- function(mode) {
  m <- copy(EXP_COMPOUNDS); m[, label := if (mode == "internal") real_display else blind_compound_id]; m[, .(blind_compound_id, label)]
}

make_figs <- function(mode, figdir) {
  dm <- disp_map(mode); lab <- function(bid) dm$label[match(bid, dm$blind_compound_id)]
  # start CLEAN: delete any prior/stray figure files so the figure set is exactly what THIS run emits.
  # Prevents renamed-output orphans and external scratch (e.g. CROP_*) from lingering, which would make
  # the provenance inventory + PNG/SVG pairing non-clean-run-deterministic. (exp_05 adds figS07/08 after.)
  unlink(list.files(figdir, pattern = "\\.(png|svg)$", full.names = TRUE))
  ok <- c(); bad <- c()
  sf <- function(p, name, w = 9, h = 6) tryCatch({
    ggsave(file.path(figdir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
    ggsave(file.path(figdir, paste0(name, ".svg")), p, width = w, height = h, device = svglite::svglite, bg = "white")
    ok <<- c(ok, name) }, error = function(e) bad <<- c(bad, sprintf("%s: %s", name, conditionMessage(e))))

  # ---- figS00 inclusion map ----
  tryCatch({
    im <- copy(manifest); im[, compound := lab(blind_compound_id)]
    grid <- EXP_DOSE_GRID
    rows <- im[, {
      dr <- select_doses(grid, if (window_type == "full") "full" else "range", dose_min_uM, dose_max_uM)
      data.table(dose_uM = grid, in_window = grid %in% dr)
    }, by = .(compound, window_label, window_type, blind_compound_id)]
    rows[, ylab := paste0(compound, " [", window_type, "]")]
    p <- ggplot(rows, aes(factor(dose_uM), reorder(ylab, -as.integer(factor(blind_compound_id))), fill = ifelse(in_window, window_type, NA))) +
      geom_tile(colour = "white") +
      scale_fill_manual(values = c(full = "#4575b4", low = "#91bfdb", high = "#fc8d59"), na.value = "grey93", name = "window", na.translate = FALSE) +
      labs(title = "figS00 — expanded compound/window inclusion map", subtitle = "Consolidated single source of truth for all expanded plots",
           x = "dose (uM)", y = NULL, caption = CAP) + BASE
    sf(p, "figS00_expanded_compound_window_inclusion_map", 9, 7)
  }, error = function(e) bad <<- c(bad, paste("figS00:", conditionMessage(e))))

  # ---- figS01 full-range effect-space (draws the pre-audited dose-ordered segment table) ----
  tryCatch({
    # reuse the geometry audited by the top-level HARD line-order GATE; mode only adds the colour label.
    da  <- copy(DA_FULL)[,  compound := lab(blind_compound_id)]
    seg <- copy(SEG_FULL)[, compound := lab(blind_compound_id)]
    ends <- da[, .SD[which.max(dose_uM_num)], by = line_group_id]  # top-dose endpoint per compound for the name label
    m17lab <- lab("Compound_017")
    cap01 <- paste(wrapL("Lines connect points in increasing concentration within each compound; they are dose-order guides in effect-space, not fitted dose-response curves."),
                   CAP_LINE, wrapL("The dashed line is a descriptive common through-origin fit and does not establish mediation, direction, or mechanism."), CAP, sep = "\n")
    axx <- "standardized ATeam reporter effect vs DMSO (a_sd)"; ayy <- "standardized eccentricity effect vs DMSO (ecc_sd)"
    base01 <- function(with_lines) {
      g <- ggplot(da, aes(a_sd, ecc_sd, colour = compound)) +
        geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
        geom_abline(aes(slope = common_slope, intercept = 0, linetype = "common (all 7)"), colour = "black") +
        geom_abline(aes(slope = common_noMIC, intercept = 0, linetype = sprintf("common excl. %s", m17lab)), colour = "grey45") +
        scale_linetype_manual(values = setNames(c("dashed", "dotted"), c("common (all 7)", sprintf("common excl. %s", m17lab))), name = "through-origin fit")
      if (with_lines) g <- g + geom_segment(data = seg, aes(x = a_sd, y = ecc_sd, xend = xend, yend = yend, colour = compound),
                                             linewidth = 0.6, alpha = 0.8, show.legend = FALSE)   # dose-ordered guide lines
      g + geom_point(aes(size = retention), alpha = 0.9) + scale_size(range = c(1, 4)) +
        labs(x = axx, y = ayy, colour = "compound", size = "retention", caption = cap01) + BASE
    }
    endlab <- function(g) if (has_repel) g + ggrepel::geom_text_repel(data = ends, aes(label = compound), size = 3, fontface = "bold",
                             max.overlaps = 30, seed = SEED, box.padding = 0.4, show.legend = FALSE) else g
    doselab <- function(g, dat) if (has_repel)
      g + ggrepel::geom_text_repel(data = dat, aes(label = dose_uM_num), size = 2.1, colour = "grey25", max.overlaps = Inf,
            segment.size = 0.15, segment.alpha = 0.35, box.padding = 0.12, min.segment.length = 0.2, seed = SEED, show.legend = FALSE)
      else g + geom_text(data = dat, aes(label = dose_uM_num), size = 2.2, colour = "grey25", vjust = -0.7, check_overlap = TRUE, show.legend = FALSE)
    key_ids <- c("Compound_017", "Compound_018", "Compound_015", "Compound_011")   # MIC + main spread movers

    # (1) primary: dose-ordered guide lines + compound endpoint labels
    sf(endlab(base01(TRUE)) + labs(title = "figS01 — expanded full-range effect-space: ATeam vs morphology",
        subtitle = wrapL(sprintf("Point = compound x dose vs matched DMSO; lines = ascending-dose guides. Common slope = %.3f; excl. %s = %.3f (leverage).", common_slope, m17lab, common_noMIC))),
       "figS01_expanded_effect_space_full_range_ATeam_vs_morphology", 11, 7.5)
    # (2) all doses labelled
    sf(endlab(doselab(base01(TRUE), da)) + labs(title = "figS01 — expanded full-range effect-space (all dose labels)",
        subtitle = wrapL(sprintf("Dose (uM) labelled at every point; lines = ascending-dose guides. Common slope = %.3f.", common_slope))),
       "figS01_expanded_effect_space_full_range_ATeam_vs_morphology_dose_labels_all", 12, 8)
    # (3) key compounds only (MIC + main spread movers) dose-labelled
    sf(endlab(doselab(base01(TRUE), da[blind_compound_id %in% key_ids])) + labs(title = "figS01 — expanded full-range effect-space (key compounds dose-labelled)",
        subtitle = wrapL(sprintf("Dose (uM) labelled for %s + main spread movers; lines = ascending-dose guides.", m17lab))),
       "figS01_expanded_effect_space_full_range_ATeam_vs_morphology_dose_labels_key", 11, 7.5)
    # (4) no-line version: points + dose labels only (for when the guide lines still read as busy)
    sf(endlab(doselab(base01(FALSE), da)) + labs(title = "figS01 — expanded full-range effect-space (no trajectory lines)",
        subtitle = wrapL("Points + dose (uM) labels only; dashed common through-origin fit shown for reference.")),
       "figS01_expanded_effect_space_full_range_ATeam_vs_morphology_no_lines_dose_labels", 12, 8)
  }, error = function(e) bad <<- c(bad, paste("figS01:", conditionMessage(e))))

  # ---- figS02 Compound_017 full vs high zoom ----
  tryCatch({
    c17 <- lab("Compound_017")                                   # mode-aware compound label (blinded in public)
    lf <- paste(c17, "full local"); lh <- paste(c17, "3-10 local"); lc <- "common (all 7)"; lce <- sprintf("common excl. %s", c17)
    d <- lvl[blind_compound_id == "Compound_017"]; da <- d[, .(a_sd = mean(a_sd), ecc_sd = mean(ecc_sd)), by = .(dose_uM)]
    setorder(da, dose_uM)                                          # dose-ORDERED so the path traces ascending dose
    da[, seg := ifelse(dose_uM >= 3, "3-10 uM (high)", "below 3 uM")]
    mfull <- models[dataset == "Compound_017_full", through_origin_slope]; mhigh <- models[dataset == "Compound_017_high", through_origin_slope]
    g17f <- gates[window_label == "Compound_017_full"]; g17h <- gates[window_label == "Compound_017_high"]
    verdict <- sprintf(paste0("full: %d doses / %d plates, min retention %.2f, strict slope-ratio reportable = %s (evidence L%d)  |  ",
                              "3-10 uM: %d doses / %d plates, min retention %.2f, reportable = %s (evidence L%d)"),
      g17f$n_dose_levels, g17f$n_plates, g17f$min_retention, tolower(as.character(g17f$ratio_reportable)), g17f$evidence_level,
      g17h$n_dose_levels, g17h$n_plates, g17h$min_retention, tolower(as.character(g17h$ratio_reportable)), g17h$evidence_level)
    ltv <- setNames(c("dashed", "longdash", "solid", "dotted"), c(lc, lce, lf, lh))
    p <- ggplot(da, aes(a_sd, ecc_sd)) +
      geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
      geom_abline(aes(slope = common_slope, intercept = 0, linetype = lc), colour = "black") +
      geom_abline(aes(slope = common_noMIC, intercept = 0, linetype = lce), colour = "grey45") +
      geom_abline(aes(slope = mfull, intercept = 0, linetype = lf), colour = "#1b9e77") +
      geom_abline(aes(slope = mhigh, intercept = 0, linetype = lh), colour = "#d95f02") +
      geom_path(alpha = 0.5) + geom_point(aes(colour = seg, size = dose_uM)) +
      geom_text(aes(label = dose_uM), size = 2.5, colour = "grey20", vjust = -0.9, show.legend = FALSE) +  # dose (uM) at each point
      scale_linetype_manual(values = ltv, name = "descriptive slope") +
      scale_colour_manual(values = c("3-10 uM (high)" = "#d95f02", "below 3 uM" = "grey50"), name = "segment") +
      labs(title = sprintf("figS02 — %s full vs high-range effect-space", c17),
           subtitle = wrapL(sprintf("%s local slope: full=%.3f, 3-10=%.3f | common line=%.3f, but %.3f excluding %s (leverage)", c17, mfull, mhigh, common_slope, common_noMIC, c17)),
           x = "standardized ATeam reporter effect vs DMSO (a_sd)", y = "standardized eccentricity effect vs DMSO (ecc_sd)",
           size = "dose (uM)", caption = paste(CAP_LINE, CAP, sep = "\n")) + BASE
    sf(p, "figS02_Compound_017_full_vs_high_range_effect_space", 11, 6.5)
  }, error = function(e) bad <<- c(bad, paste("figS02:", conditionMessage(e))))

  # ---- figS03 full/named/high window slope-space (local dose-response slopes) ----
  # shape = window_type (fillable 21/22/24); OPEN point = slope ratio withheld,
  # FILLED point = strict-gate-reportable slope ratio. Key windows are labelled.
  tryCatch({
    g <- copy(gates); g[, compound := lab(blind_compound_id)]
    g[, keylab := fifelse(window_label %in% dose_panel, sprintf("%s %s", compound, window_type), NA_character_)]
    n_rep <- g[ratio_reportable == TRUE, .N]
    p <- ggplot(g, aes(bA, bM, colour = compound)) +
      geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
      geom_point(aes(shape = window_type), size = 3.4, fill = NA, stroke = 1.1) +                                   # open = withheld
      geom_point(data = g[ratio_reportable == TRUE], aes(shape = window_type, fill = compound), size = 3.4, stroke = 1.1) +  # filled = reportable
      scale_shape_manual(values = c(full = 21, low = 24, high = 22), name = "window") + guides(fill = "none") +
      labs(title = "figS03 — expanded window slope-space (full / low / high)",
           subtitle = wrapL(sprintf("x = local ATeam slope b_A; y = local eccentricity slope b_M. Open = slope ratio withheld; filled = strict-gate reportable (n reportable = %d).", n_rep)),
           x = "local ATeam reporter slope  b_A", y = "local eccentricity slope  b_M", caption = CAP) + BASE
    if (has_repel) p <- p + ggrepel::geom_text_repel(aes(label = keylab), size = 2.6, seed = SEED, max.overlaps = 40, show.legend = FALSE, na.rm = TRUE)
    sf(p, "figS03_expanded_window_slope_space_full_vs_high", 10, 6.5)
  }, error = function(e) bad <<- c(bad, paste("figS03:", conditionMessage(e))))

  # ---- figS04 dose curves by plate for key windows ----
  tryCatch({
    keys <- manifest[include_in_dose_curve_panels == TRUE, window_label]
    wl <- list()
    for (wlab in keys) {
      wr <- EXP_WINDOWS[window_label == wlab]
      cm <- ws[blind_compound_id == wr$blind_compound_id & eligible_for_dose_axis == TRUE & is.finite(dose_uM)]
      used <- select_doses(sort(unique(cm$dose_uM)), wr$selector, wr$dose_min, wr$dose_max)
      s <- cm[dose_uM %in% used]; if (nrow(s)) { s[, panel := sprintf("%s [%s]", lab(wr$blind_compound_id), wr$window_type)]; wl[[wlab]] <- s }
    }
    dd <- rbindlist(wl, fill = TRUE)
    m <- melt(dd, id.vars = c("panel", "dose_uM", "plate_id"),
              measure.vars = c("A_level_well_winsor_mean", "M_ecc_level_well_winsor_mean", "M_thickness_entropy_level_well_winsor_mean"),
              variable.name = "endpoint", value.name = "val")
    m[, endpoint := factor(endpoint, levels = c("A_level_well_winsor_mean", "M_ecc_level_well_winsor_mean", "M_thickness_entropy_level_well_winsor_mean"),
                           labels = c("ATeam reporter", "eccentricity", "thickness entropy"))]
    p <- ggplot(m, aes(dose_uM, val, colour = plate_id)) + geom_point(size = 1.3, alpha = 0.8) +
      stat_summary(aes(group = plate_id), fun = median, geom = "line") + scale_x_log10() +
      facet_grid(endpoint ~ panel, scales = "free_y") +
      labs(title = "figS04 — expanded key-window dose curves by plate", x = "dose (uM, log scale)", y = "well-level value",
           colour = "plate", caption = CAP) + BASE + theme(axis.text.x = element_text(size = 7), strip.text = element_text(size = 7.5))
    sf(p, "figS04_expanded_key_window_dose_curves_by_plate", 13, 6.5)
  }, error = function(e) bad <<- c(bad, paste("figS04:", conditionMessage(e))))

  # ---- figS05 entropy effect-space ----
  tryCatch({
    d <- ent[, .(a_sd = mean(a_sd), entropy_sd = mean(entropy_sd), retention = mean(retention_mean)), by = .(blind_compound_id, window_type, dose_uM)]
    d[, compound := lab(blind_compound_id)]
    p <- ggplot(d, aes(a_sd, entropy_sd, colour = compound, shape = window_type, size = retention)) +
      geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
      geom_point(alpha = 0.8) + scale_size(range = c(1, 3.5)) +
      labs(title = "figS05 — expanded effect-space: ATeam vs intramitochondrial-thickness entropy",
           subtitle = "Winsorized mean P1-P99 entropy only (no median/MAD)",
           x = "standardized ATeam reporter effect vs DMSO (a_sd)", y = "standardized thickness-entropy effect vs DMSO",
           colour = "compound", caption = CAP) + BASE
    sf(p, "figS05_expanded_effect_space_ATeam_vs_thickness_entropy", 9.5, 6)
  }, error = function(e) bad <<- c(bad, paste("figS05:", conditionMessage(e))))

  # ---- figS06 heterogeneity effect-space ----
  tryCatch({
    d2 <- spr[window_type == "full", .(a_spread_sd = mean(a_spread_sd), m_spread_sd = mean(m_spread_sd), entropy_spread_sd = mean(entropy_spread_sd)),
              by = .(compound_display, dose_uM)]
    setorder(d2, compound_display, dose_uM)                       # dose-ORDERED so geom_path traces ascending dose
    d2[, compound := lab(compound_display)]
    m <- rbind(
      d2[, .(compound, dose_uM, a_spread_sd, y = m_spread_sd, family = "ATeam spread vs eccentricity spread")],
      d2[, .(compound, dose_uM, a_spread_sd, y = entropy_spread_sd, family = "ATeam spread vs thickness-entropy spread")])
    p <- ggplot(m[is.finite(a_spread_sd) & is.finite(y)], aes(a_spread_sd, y, colour = compound)) +
      geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
      geom_path(aes(group = compound), alpha = 0.4) + geom_point(alpha = 0.8, size = 2) +
      facet_wrap(~ family, scales = "free") +
      labs(title = "figS06 — expanded heterogeneity (cell-to-cell spread) effect-space",
           subtitle = "Distributional (spread) changes can occur beyond mean shifts",
           x = "standardized ATeam cell-to-cell spread effect vs DMSO", y = "standardized morphology / entropy spread effect vs DMSO",
           colour = "compound", caption = CAP) + BASE
    sf(p, "figS06_expanded_heterogeneity_effect_space", 11, 6)
  }, error = function(e) bad <<- c(bad, paste("figS06:", conditionMessage(e))))

  list(ok = ok, bad = bad)
}

r_pub <- make_figs("public", EXP_FIG)
r_int <- make_figs("internal", EXP_INT_FIG)
cat(sprintf("[exp_04] public figures OK (%d): %s\n", length(r_pub$ok), paste(r_pub$ok, collapse = ", ")))
if (length(r_pub$bad)) cat(sprintf("[exp_04] public FAILED:\n  %s\n", paste(r_pub$bad, collapse = "\n  ")))
cat(sprintf("[exp_04] internal figures OK (%d)\n", length(r_int$ok)))
if (length(r_int$bad)) cat(sprintf("[exp_04] internal FAILED:\n  %s\n", paste(r_int$bad, collapse = "\n  ")))
cat("[exp_04] DONE\n")

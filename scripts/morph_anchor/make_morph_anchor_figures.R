#!/usr/bin/env Rscript
# make_morph_anchor_figures.R  — all required morph-anchor figures.
# Every figure shows PLATE-LEVEL or WELL-LEVEL data (never only pooled means).
# Public labels only (anchor_id = A01..). No real compound names. No biological sign interpretation.

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

.theme <- theme_bw(base_size = 10) +
  theme(plot.subtitle = element_text(size = 8), plot.caption = element_text(hjust = 0, size = 7),
        strip.text = element_text(size = 8), legend.position = "right")

.anchor_label <- function(aid, aid2class) sprintf("%s\n(%s)", aid, sub("_anchor","", aid2class[[aid]] %||% "?"))
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
.save_plot <- function(path, plot, ...) {
  if (exists("safe_ggsave", mode = "function")) safe_ggsave(path, plot, ...) else
    suppressWarnings(suppressMessages(ggsave(path, plot, ...)))
}

# long plate-resolved table of A_level / M_level medians vs dose for the anchors (both regimes)
.landscape_long <- function(landscape, aid2class) {
  L <- melt(landscape, id.vars = c("anchor_id","dose_uM","plate_id","dose_rank"),
            measure.vars = c("A_level_median","M_level_median"),
            variable.name = "channel", value.name = "y")
  L[, channel := factor(channel, levels = c("M_level_median","A_level_median"),
                        labels = c("M = morphology (median eccentricity)", "A = ATeam reporter (median pixel)"))]
  L[, alab := vapply(anchor_id, .anchor_label, character(1), aid2class = aid2class)]
  # standardize within anchor x channel for overlay comparability
  L[, z := { s <- sd(y, na.rm = TRUE); if (!is.finite(s) || s == 0) 0 else (y - mean(y, na.rm = TRUE)) / s },
    by = .(anchor_id, channel)]
  L[]
}

make_all_figures <- function(landscape, windows, slopes, recovery, classification, pseudoscreen,
                             window_defs, wide, aid2bid, aid2class, FIGDIR) {
  L <- .landscape_long(landscape, aid2class)

  # ---- FIG 1: dose landscape A & M, plate points + plate lines (raw medians, channel facets) ----
  p1 <- ggplot(L, aes(dose_uM, y, color = plate_id, group = plate_id)) +
    geom_line(linewidth = 0.4, alpha = 0.8) + geom_point(size = 1.6, alpha = 0.9) +
    scale_x_log10() + facet_grid(channel ~ alab, scales = "free_y", switch = "y") +
    labs(title = "Morphology-anchor dose landscape: A (ATeam) and M (morphology), plate-resolved",
         subtitle = "One well per dose per plate (3 plates = only replication). Raw well medians; lines connect a plate. Dose categorical, shown on log axis.",
         x = "dose (uM, log10)", y = NULL, color = "plate",
         caption = "ATeam reporter sign is NOT interpreted biologically. Direction is anchored by the predeclared intervention class only.") + .theme
  .save_plot(file.path(FIGDIR, "fig_anchor_dose_landscape_A_M.png"), p1,
             width = 2 + 2.2 * uniqueN(L$anchor_id), height = 5.4, dpi = 150, limitsize = FALSE)

  # ---- FIG 2: standardized A & M overlaid per anchor, plate-resolved (co-movement view) ----
  p2 <- ggplot(L, aes(dose_uM, z, color = plate_id, linetype = channel, shape = channel, group = interaction(plate_id, channel))) +
    geom_hline(yintercept = 0, color = "grey85", linewidth = 0.3) +
    geom_line(linewidth = 0.4, alpha = 0.8) + geom_point(size = 1.5, alpha = 0.9) +
    scale_x_log10() + facet_wrap(~ alab, scales = "free_x", nrow = 1) +
    labs(title = "Standardized A and M co-movement by plate (overlay)",
         subtitle = "z = within-anchor, within-channel standardized well median. Solid/triangle = M, dashed/circle = A. Each plate drawn separately.",
         x = "dose (uM, log10)", y = "standardized well median (z)", color = "plate", linetype = "channel", shape = "channel") + .theme
  .save_plot(file.path(FIGDIR, "fig_anchor_dose_landscape_by_plate.png"), p2,
             width = 2 + 2.4 * uniqueN(L$anchor_id), height = 4.6, dpi = 150, limitsize = FALSE)

  # ---- FIG 3 (pdf): full dose landscape, plate points + thick plate-median line, both channels ----
  pm <- L[, .(zmed = median(z, na.rm = TRUE)), by = .(anchor_id, alab, channel, dose_uM)]
  p3 <- ggplot(L, aes(dose_uM, z)) +
    geom_hline(yintercept = 0, color = "grey85", linewidth = 0.3) +
    geom_point(aes(color = plate_id), size = 1.5, alpha = 0.85) +
    geom_line(data = pm, aes(dose_uM, zmed), linewidth = 0.9, color = "black", alpha = 0.7) +
    scale_x_log10() + facet_grid(channel ~ alab, scales = "free", switch = "y") +
    labs(title = "Full morphology-anchor dose landscape (plate points + plate-median line)",
         subtitle = "Black line = across-plate median; colored points = individual plate wells. No pooled-only summary.",
         x = "dose (uM, log10)", y = "standardized well median (z)", color = "plate") + .theme
  .save_plot(file.path(FIGDIR, "fig_anchor_full_dose_landscape.pdf"), p3,
             width = 2 + 2.4 * uniqueN(L$anchor_id), height = 6, limitsize = FALSE)

  # ---- FIG 4 (pdf): morphology-centered windows with A overlay (selected windows; fallback to all) ----
  sel <- Filter(function(z) isTRUE(z$selected), window_defs)
  use_defs <- if (length(sel)) sel else window_defs
  wrows <- list()
  for (wd in use_defs) {
    bid <- aid2bid[[wd$anchor_id]]
    d <- wide[blind_compound_id == bid & is_combination == FALSE & solvent_regime == wd$regime &
                within_regime_dose_rank %in% wd$triple]
    if (!nrow(d)) next
    dl <- melt(d[, .(anchor_id = wd$anchor_id, window_id = wd$window_id, dose_uM, plate_id,
                     M = M_level_median, A = A_level_median)],
               id.vars = c("anchor_id","window_id","dose_uM","plate_id"),
               variable.name = "channel", value.name = "y")
    dl[, z := { s <- sd(y, na.rm = TRUE); if (!is.finite(s) || s == 0) 0 else (y - mean(y, na.rm = TRUE)) / s },
       by = .(window_id, channel)]
    wrows[[length(wrows)+1]] <- dl
  }
  if (length(wrows)) {
    W <- rbindlist(wrows)
    W[, channel := factor(channel, levels = c("M","A"), labels = c("M (morphology)","A (ATeam)"))]
    W[, wlab := paste0(window_id)]
    p4 <- ggplot(W, aes(dose_uM, z, color = plate_id, linetype = channel, shape = channel, group = interaction(plate_id, channel))) +
      geom_hline(yintercept = 0, color = "grey85", linewidth = 0.3) +
      geom_line(linewidth = 0.5) + geom_point(size = 2) + scale_x_log10() +
      facet_wrap(~ wlab, scales = "free_x") +
      labs(title = "Morphology-centered local 3-dose windows with ATeam (A) overlay",
           subtitle = "Where M changes most strongly, does A co-respond in the same/later local region? Each plate drawn separately.",
           x = "dose (uM, log10)", y = "standardized well median (z)", color = "plate", linetype = "channel", shape = "channel") + .theme
    .save_plot(file.path(FIGDIR, "fig_anchor_transition_windows.pdf"), p4,
               width = 11, height = 2 + 1.8 * ceiling(uniqueN(W$window_id)/3), limitsize = FALSE)
  } else { .save_plot(file.path(FIGDIR, "fig_anchor_transition_windows.pdf"), ggplot() + .theme + labs(title="no windows"), width=6, height=4) }

  # ---- FIG 5 (pdf): well-level A vs M scatter within windows, plate-labeled ----
  srows <- list()
  for (wd in use_defs) {
    bid <- aid2bid[[wd$anchor_id]]
    d <- wide[blind_compound_id == bid & is_combination == FALSE & solvent_regime == wd$regime &
                within_regime_dose_rank %in% wd$triple]
    if (!nrow(d)) next
    srows[[length(srows)+1]] <- d[, .(window_id = wd$window_id, plate_id, dose_uM = factor(dose_uM),
                                      M = M_level_median, A = A_level_median)]
  }
  if (length(srows)) {
    S <- rbindlist(srows)
    p5 <- ggplot(S, aes(M, A, color = plate_id, shape = dose_uM)) +
      geom_point(size = 2.6, alpha = 0.9) + facet_wrap(~ window_id, scales = "free") +
      labs(title = "Local well-level A vs M within morphology-centered windows",
           subtitle = "9 wells per window (3 doses x 3 plates). Cross-sectional well points; not a causal fit.",
           x = "M_level (median eccentricity, well)", y = "A_level (ATeam median pixel, well)",
           color = "plate", shape = "dose (uM)") + .theme
    .save_plot(file.path(FIGDIR, "fig_anchor_A_vs_M_local_windows.pdf"), p5,
               width = 11, height = 2 + 1.8 * ceiling(uniqueN(S$window_id)/3), limitsize = FALSE)
  } else { .save_plot(file.path(FIGDIR, "fig_anchor_A_vs_M_local_windows.pdf"), ggplot() + .theme + labs(title="no windows"), width=6, height=4) }

  # ---- FIG 6 (pdf): single-plate pseudo-screen recovery ----
  if (nrow(pseudoscreen)) {
    ps <- merge(pseudoscreen[, .(anchor_id, window_id, plate_id, pseudo_screen_class, pseudo_screen_nomination)],
                recovery[, .(window_id, full_three_plate_class, recovery_fraction)], by = "window_id", all.x = TRUE)
    ps[, wlab := sprintf("%s\nfull=%s rec=%.2f", window_id, full_three_plate_class, recovery_fraction)]
    p6 <- ggplot(ps, aes(plate_id, wlab, fill = pseudo_screen_class)) +
      geom_tile(color = "white", linewidth = 0.6) +
      geom_text(aes(label = ifelse(pseudo_screen_nomination, "*", "")), size = 4) +
      labs(title = "Single-plate (no-replicate) pseudo-screen recovery",
           subtitle = "Each cell = one plate's 3-concentration call. '*' = plate-only screen nominates coupling. 'full'/'rec' = three-plate class & recovery fraction.",
           x = "single plate analyzed alone", y = "window (full-data class; recovery fraction)", fill = "plate-only class") +
      .theme + theme(axis.text.y = element_text(size = 6))
    .save_plot(file.path(FIGDIR, "fig_anchor_no_replicate_recovery.pdf"), p6,
               width = 9, height = 2 + 0.5 * uniqueN(ps$window_id), limitsize = FALSE)
  } else { .save_plot(file.path(FIGDIR, "fig_anchor_no_replicate_recovery.pdf"), ggplot() + .theme + labs(title="no pseudo-screens"), width=6, height=4) }

  # ---- FIG 7 (pdf): structure-function evidence-level matrix + PLATE-LEVEL pseudo-screen overlay ----
  # The tile fill/label is the per-window evidence level; the 3 dots per window are the plate-level single-plate
  # (one well per dose) pseudo-screen calls -> the figure exposes the replicate (plate) structure, not a pooled-only summary.
  C <- copy(classification)
  C[, alab := vapply(anchor_id, .anchor_label, character(1), aid2class = aid2class)]
  C[, lvl := factor(structure_function_evidence_level, levels = 0:5)]
  wlev <- sort(unique(C$window_id)); alev <- sort(unique(C$alab))
  C[, x := match(window_id, wlev)][, y := match(alab, alev)]
  ps7 <- merge(pseudoscreen[, .(anchor_id, window_id, plate_id, nom = pseudo_screen_nomination)],
               unique(C[, .(anchor_id, window_id, alab)]), by = c("anchor_id", "window_id"))
  if (nrow(ps7)) {
    ps7[, pidx := as.integer(factor(plate_id))]
    ps7[, x := match(window_id, wlev)][, y := match(alab, alev)]
    ps7[, xoff := x + (pidx - 2) * 0.24]
    ps7[, nomf := factor(ifelse(nom, "plate couples", "plate not"), levels = c("plate couples", "plate not"))]
  }
  p7 <- ggplot() +
    geom_tile(data = C, aes(x, y, fill = lvl), color = "white", linewidth = 0.6) +
    geom_text(data = C, aes(x, y + 0.20, label = structure_function_evidence_level), size = 3.3) +
    { if (nrow(ps7)) geom_point(data = ps7, aes(xoff, y - 0.22, shape = nomf, color = nomf), size = 1.7) } +
    scale_x_continuous(breaks = seq_along(wlev), labels = wlev, expand = c(0.02, 0.4)) +
    scale_y_continuous(breaks = seq_along(alev), labels = alev, expand = c(0.05, 0.3)) +
    scale_fill_brewer(palette = "YlGnBu", drop = FALSE, name = "evidence level") +
    scale_shape_manual(values = c(`plate couples` = 16, `plate not` = 1), drop = FALSE, name = "single-plate call") +
    scale_color_manual(values = c(`plate couples` = "black", `plate not` = "grey55"), drop = FALSE, name = "single-plate call") +
    labs(title = "Morphology-anchored structure-function evidence-level matrix (with plate-level pseudo-screen calls)",
         subtitle = "Tile = per-window evidence level (0 none . 1 M-only or ATeam-at-lower-dose . 2 weak co-response . 3 recoverable . 4 strong PoP, not mediation . 5 reserved).\nThe 3 dots per window = the plate-level single-plate (one well/dose) pseudo-screen calls (filled = that plate alone nominates coupling).",
         x = "window", y = "anchor (class)") + .theme + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6))
  .save_plot(file.path(FIGDIR, "fig_anchor_evidence_matrix.pdf"), p7,
             width = 3.5 + 0.55 * uniqueN(C$window_id), height = 2.5 + 0.7 * uniqueN(C$anchor_id), limitsize = FALSE)

  invisible(TRUE)
}

#!/usr/bin/env Rscript
# s08_cross_drug_ER_figures.R
#
# FIGURES for the CROSS-DRUG EXCLUSION-RESTRICTION diagnostic (single-cell,
# blinded named-window sensitivity layer). A methods/sensitivity diagnostic
# asking whether multiple drug/instrument dose responses are consistent with ONE
# common ATeam-reporter-to-morphology proportional relationship (a "through-origin
# slope"). It is DESCRIPTIVE / hypothesis-generating. It does NOT establish causal
# mediation, an arrow, or a direction between ATeam reporter signal and morphology.
#
# This script ONLY draws figures from the CSVs written by the upstream data+models
# step; it does not recompute effects, slopes, or filters. Exact numbers in the
# main subtitle are pulled verbatim from the model CSVs.
#
# Inputs (READ-ONLY), in each of the two parallel result dirs:
#   cross_drug_ER_points_{BLINDED,unblinded}.csv      (per drug x dose points)
#   cross_drug_ER_model_summary.csv                   (slopes / F / r / rho)
#   cross_drug_ER_filter_sensitivity_summary.csv      (retention x dose grid)
#   cross_drug_ER_ratio_summary.csv                   (descriptive ratio spread)
#   cross_drug_ER_leave_one_drug_out.csv              (jackknife over instruments)
#   (bridge/endpoint figs) results/blinded_named_window_single_cell/
#     09_local_slope_ratios_by_endpoint_family.csv, conclusions_with_coupling_class.csv
#
# Outputs (PNG + SVG, 300 dpi, via save_dual):
#   PUBLIC  blinded  -> results/blinded_named_window_single_cell/sensitivity/
#                       cross_drug_exclusion_restriction/      (generic Instrument_A..D)
#   INTERNAL real    -> internal_unblinded_review_package/
#                       cross_drug_exclusion_restriction/      (real names as LABELS only)
#
# Real names NEVER appear in any PUBLIC output (deny-token scan before each public save).

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
suppressWarnings(suppressPackageStartupMessages(library(ggrepel)))

RNGkind("L'Ecuyer-CMRG"); set.seed(20260630L)   # jitter reproducibility

# ---- resolve paths (mirror s03 convention) ---------------------------------
args0 <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)[1]
SDIR <- if (!is.na(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)) else getwd()
ROOT <- normalizePath(file.path(SDIR, "..", "..", ".."), mustWork = TRUE)
Sys.setenv(ATPMM_ROOT = ROOT)
source(file.path(SDIR, "..", "_config.R"))     # ROOT, PUB, KEY_CSV, WINDOWS, deny_scan_named, SEED
source(file.path(SDIR, "_sens_common.R"))      # theme_sens, save_dual, SENS_STYLE, wrap_txt

ER_REL <- file.path("sensitivity", "cross_drug_exclusion_restriction")
ER_PUB <- file.path(PUB, ER_REL)                                            # public blinded
ER_INT <- file.path(ROOT, "internal_unblinded_review_package", "cross_drug_exclusion_restriction")
for (d in c(ER_PUB, ER_INT)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

NWDIR <- PUB                                    # named-window blinded outputs live at PUB root

# ---- shared (name-free) model CSVs -----------------------------------------
model_sum  <- as.data.frame(fread(file.path(ER_PUB, "cross_drug_ER_model_summary.csv")))
filt_sum   <- fread(file.path(ER_PUB, "cross_drug_ER_filter_sensitivity_summary.csv"))
ratio_sum  <- fread(file.path(ER_PUB, "cross_drug_ER_ratio_summary.csv"))

# safe getter from the model summary (returns NA if the row is absent)
gval <- function(m, col, term = NA_character_) {
  idx <- model_sum$model == m & (is.na(term) | model_sum$term == term)
  v <- model_sum[[col]][idx]
  if (!length(v) || all(is.na(v))) return(NA_real_)
  as.numeric(v[1])
}
fmt_n <- function(x, d = 3) if (!is.finite(x)) "n/a" else formatC(x, format = "f", digits = d)
fmt_p <- function(p) {
  if (!is.finite(p)) return("n/a")
  if (p < 1e-3) sprintf("%.1e", p) else formatC(p, format = "f", digits = 3)
}

# headline numbers (pulled verbatim from the model CSVs)
slope_origin   <- gval("A_through_origin_unweighted", "estimate", "a_sd")
slope_origin_p <- gval("A_through_origin_unweighted", "p_value",  "a_sd")
slope_wls      <- gval("A_through_origin_WLS_retention", "estimate", "a_sd")
pearson_r      <- gval("D_pearson",   "estimate")
spearman_rho   <- gval("D_spearman",  "estimate")
F_het          <- gval("C_slope_heterogeneity_through_origin", "statistic")
F_het_p        <- gval("C_slope_heterogeneity_through_origin", "p_value")
# descriptive morph/ATeam ratio spread: use the most-inclusive (smallest) |a_sd| gate as primary
ratio_primary  <- ratio_sum[which.min(a_sd_abs_threshold)]
ratio_spread   <- as.numeric(ratio_primary$q90_q10_abs_ratio_spread)
ratio_thr      <- as.numeric(ratio_primary$a_sd_abs_threshold)

MAIN_SUB <- sprintf(
  paste0("common through-origin slope = %s, p = %s; Pearson r = %s; Spearman rho = %s\n",
         "slope-heterogeneity F = %s, p = %s; morph/ATeam ratio spread = %s%s (descriptive)"),
  fmt_n(slope_origin, 3), fmt_p(slope_origin_p), fmt_n(pearson_r, 2), fmt_n(spearman_rho, 2),
  fmt_n(F_het, 2), fmt_p(F_het_p),
  if (is.finite(ratio_spread)) formatC(ratio_spread, format = "f", digits = 0) else "n/a",
  if (is.finite(ratio_spread)) "x" else "")

MAIN_CAP <- wrap_txt(paste(
  "Each point = one drug/instrument x dose after the stated retention and dose filters.",
  "Point size = retention/survival. Dashed line = common through-origin descriptive fit.",
  "If ATeam reporter signal were consistent with one shared upstream proportional relationship to",
  "morphology across instruments, points would approximately align on one common line with a stable slope.",
  "Heterogeneous drug-specific trajectories argue against a common proportional coupling relationship.",
  "This diagnostic does not establish causal direction or mediation."), 124)

# ---- locked styling --------------------------------------------------------
OKABE4   <- c("#E69F00", "#56B4E9", "#009E73", "#D55E00")  # by blind_drug_label A,B,C,D
LIGHT_PANEL <- theme(
  panel.background = element_rect(fill = "grey96", colour = NA),
  panel.border     = element_rect(fill = NA, colour = "grey80", linewidth = 0.4))
ZERO_H <- geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4)
ZERO_V <- geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.4)

# coupling-class palette + sign-class open shapes (for bridge + endpoint figs)
COUPLING_COLORS <- c(
  "indeterminate"                = "#999999",
  "decoupled_M_only"             = "#56B4E9",
  "nonproportional_multi_regime" = "#D55E00",
  "coordinated_co_response"      = "#009E73",
  "proportional_coupling"        = "#0072B2")
SIGN_SHAPES <- c("same_sign" = 1L, "opposite_sign" = 2L, "indeterminate_sign" = 0L)
SIGN_LABELS <- c("same_sign" = "same-sign (bA, bM)", "opposite_sign" = "opposite-sign",
                 "indeterminate_sign" = "sign not determined")

# helper: build the per-version drug factor + colour vector (keyed on blind label
# so Instrument_A and its real name always share a colour across the two versions)
drug_palette <- function(pts) {
  lev <- unique(pts[, .(blind_drug_label, drug_plot_label)])[order(blind_drug_label)]
  cols <- setNames(OKABE4[seq_len(nrow(lev))], lev$drug_plot_label)
  list(levels = lev$drug_plot_label, cols = cols)
}

generated <- character(0)
note_save <- function(paths) generated <<- c(generated, paths)

# ============================================================================
# CORE FIGURES (MAIN + A,B,C,D,E) — one builder, called for blinded & unblinded
# ============================================================================
make_core_figs <- function(points_file, loo_file, outdir, public) {
  pts <- fread(points_file)
  loo <- fread(loo_file)
  if (public) { deny_scan_named(pts, basename(points_file)); deny_scan_named(loo, basename(loo_file)) }

  # Baseline label: PUBLIC blinded copies say "vehicle" (the firewall forbids the raw
  # baseline token in shipped outputs); the gitignored INTERNAL real-name copies keep the
  # internal baseline label below. Computation is identical for both.
  bl <- if (public) "vehicle" else "DMSO"

  dp  <- drug_palette(pts)
  pts[, drug_f := factor(drug_plot_label, levels = dp$levels)]
  prim <- pts[include_primary_ER_plot == TRUE]
  setorder(prim, drug_f, dose_uM)

  size_scale <- scale_size_continuous(range = c(2, 6), name = "retention /\nsurvival",
                                      breaks = c(0.6, 0.8, 1.0))
  col_scale  <- scale_color_manual(values = dp$cols, name = "drug / instrument")

  # ---------- MAIN ----------------------------------------------------------
  pMAIN <- ggplot(prim, aes(a_sd, ecc_sd)) +
    ZERO_H + ZERO_V +
    geom_abline(intercept = 0, slope = slope_origin, colour = "black",
                linetype = "dashed", linewidth = 0.7) +
    geom_path(aes(group = drug_f, colour = drug_f), linewidth = 0.6, alpha = 0.65) +
    geom_point(aes(colour = drug_f, size = retention_surv), alpha = 0.9) +
    col_scale + size_scale +
    labs(title = "Cross-drug exclusion-restriction diagnostic: ATeam-morphology co-response",
         subtitle = MAIN_SUB,
         x = paste0("standardized ATeam reporter effect vs ", bl, "  (a_sd)"),
         y = paste0("standardized morphology effect vs ", bl, "  (median eccentricity, ecc_sd)"),
         caption = MAIN_CAP) +
    theme_sens() + LIGHT_PANEL +
    theme(plot.subtitle = element_text(size = 11, colour = "grey25"))
  note_save(save_dual(pMAIN, file.path(outdir, "figS_cross_drug_ER_ATeam_to_morphology"),
                      width = 14, height = 8))

  # ---------- A: dose labels ------------------------------------------------
  pA <- pMAIN +
    ggrepel::geom_text_repel(data = prim, aes(label = dose_uM, colour = drug_f),
                             size = 3.0, min.segment.length = 0, box.padding = 0.45,
                             max.overlaps = 30, seed = 20260630L, show.legend = FALSE) +
    labs(subtitle = paste0(MAIN_SUB, "\n(dose labels in uM; crowded clusters may overplot)"))
  note_save(save_dual(pA, file.path(outdir, "figS_cross_drug_ER_ATeam_to_morphology_dose_labels"),
                      width = 14, height = 8))

  # ---------- B: faceted by drug (shared axes) ------------------------------
  pB <- ggplot(prim, aes(a_sd, ecc_sd)) +
    ZERO_H + ZERO_V +
    geom_abline(intercept = 0, slope = slope_origin, colour = "black",
                linetype = "dashed", linewidth = 0.6) +
    geom_path(aes(group = drug_f, colour = drug_f), linewidth = 0.6, alpha = 0.7) +
    geom_point(aes(colour = drug_f, size = retention_surv), alpha = 0.9) +
    facet_wrap(~ drug_f, nrow = 1) +
    col_scale + size_scale + guides(colour = "none") +
    labs(title = "Cross-drug exclusion-restriction diagnostic, faceted by drug / instrument",
         subtitle = wrap_txt(paste0("Shared axes across panels. Black dashed line = common through-origin slope (",
                    fmt_n(slope_origin, 3), ") repeated in every panel. Coloured line = dose-ordered trajectory."), 124),
         x = paste0("standardized ATeam reporter effect vs ", bl, "  (a_sd)"),
         y = paste0("standardized morphology effect vs ", bl, "  (ecc_sd)"),
         caption = MAIN_CAP) +
    theme_sens() + LIGHT_PANEL +
    theme(plot.subtitle = element_text(size = 10, colour = "grey25"))
  note_save(save_dual(pB, file.path(outdir, "figS_cross_drug_ER_faceted_by_drug"),
                      width = 15, height = 6))

  # ---------- C: filter-sensitivity grid ------------------------------------
  dmax_map <- list(`dose <= 1` = list(v = 1, key = "1"),
                   `dose <= 3` = list(v = 3, key = "3"),
                   `full dose range` = list(v = Inf, key = "full_range"))
  rmins <- c(0.5, 0.6, 0.7)
  grid_pts <- list(); slope_df <- list(); n_df <- list()
  for (rm in rmins) for (dl in names(dmax_map)) {
    dd <- dmax_map[[dl]]
    sub <- pts[is.finite(a_sd) & is.finite(ecc_sd) & retention_surv >= rm & dose_uM <= dd$v]
    rlab <- sprintf("retention >= %.1f", rm)
    if (nrow(sub)) { sub <- copy(sub); sub[, `:=`(rlab = rlab, dlab = dl)]; grid_pts[[paste(rm, dl)]] <- sub }
    fs <- filt_sum[retention_min == rm & dose_max == dd$key]
    sl <- if (nrow(fs)) as.numeric(fs$slope_through_origin[1]) else NA_real_
    slope_df[[paste(rm, dl)]] <- data.table(rlab = rlab, dlab = dl, slope = sl)
    n_df[[paste(rm, dl)]] <- data.table(rlab = rlab, dlab = dl,
                                        lab = sprintf("n = %d\nslope = %s", nrow(sub), fmt_n(sl, 3)))
  }
  GP <- rbindlist(grid_pts); SLD <- rbindlist(slope_df); ND <- rbindlist(n_df)
  rlev <- sprintf("retention >= %.1f", rmins); dlev <- names(dmax_map)
  for (D in list(GP, SLD, ND)) { D[, rlab := factor(rlab, levels = rlev)]; D[, dlab := factor(dlab, levels = dlev)] }
  GP[, drug_f := factor(drug_plot_label, levels = dp$levels)]

  pC <- ggplot(GP, aes(a_sd, ecc_sd)) +
    ZERO_H + ZERO_V +
    geom_abline(data = SLD[is.finite(slope)], aes(slope = slope, intercept = 0),
                colour = "black", linetype = "dashed", linewidth = 0.5) +
    geom_point(aes(colour = drug_f), size = 1.7, alpha = 0.85) +
    geom_text(data = ND, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
              hjust = -0.08, vjust = 1.15, size = 2.9, colour = "grey20") +
    facet_grid(rlab ~ dlab, scales = "free") +
    scale_color_manual(values = dp$cols, name = "drug / instrument") +
    labs(title = "Cross-drug exclusion-restriction: filter-sensitivity grid",
         subtitle = wrap_txt(paste("Common through-origin slope and point set under retention floors {0.5, 0.6, 0.7}",
                    "x dose ceilings {<=1, <=3, full}. Axes are free per panel for legibility; n and slope annotated."), 124),
         x = paste0("standardized ATeam reporter effect vs ", bl, "  (a_sd)"),
         y = paste0("standardized morphology effect vs ", bl, "  (ecc_sd)"),
         caption = wrap_txt(paste("Descriptive diagnostic. The retention >= 0.6, dose <= 3 cell is the legacy primary window.",
                    "Stability of the near-flat common slope across cells is the message; it is not evidence of mediation or direction."), 124)) +
    theme_sens() + LIGHT_PANEL +
    theme(plot.subtitle = element_text(size = 9.5, colour = "grey25"),
          strip.text = element_text(size = 11, face = "bold"))
  note_save(save_dual(pC, file.path(outdir, "figS_cross_drug_ER_filter_sensitivity_grid"),
                      width = 13, height = 10))

  # ---------- D: leave-one-drug-out -----------------------------------------
  loo[, disp := fifelse(excluded_instrument == "none_all_instruments",
                        "none (all 4)", excluded_instrument)]
  loo[, disp := factor(disp, levels = disp)]                 # keep file order
  loo[, is_ref := excluded_instrument == "none_all_instruments"]
  loo[, lo := slope_through_origin - 1.96 * slope_se]
  loo[, hi := slope_through_origin + 1.96 * slope_se]
  ref_slope <- loo[is_ref == TRUE, slope_through_origin][1]

  pD <- ggplot(loo, aes(disp, slope_through_origin, colour = is_ref)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.4) +
    geom_hline(yintercept = ref_slope, colour = "grey45", linetype = "dashed", linewidth = 0.5) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.18, linewidth = 0.7) +
    geom_point(size = 4) +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "#0072B2"),
                        labels = c(`TRUE` = "all instruments", `FALSE` = "instrument excluded"),
                        name = NULL) +
    labs(title = "Cross-drug exclusion-restriction: leave-one-drug-out common slope",
         subtitle = wrap_txt(paste0("Through-origin common slope re-fit after dropping each instrument once. ",
                    "Dashed grey = all-instrument slope (", fmt_n(ref_slope, 3),
                    "). Error bars = +/- 1.96 x SE (descriptive; points are clustered by instrument, not iid)."), 124),
         x = "instrument left out", y = "common through-origin slope (a_sd -> ecc_sd)",
         caption = wrap_txt(paste("A slope that moves sharply when one instrument is dropped means that instrument dominates the",
                    "shared fit, i.e. the instruments are NOT mutually consistent with one common proportional relationship.",
                    "Descriptive only; not evidence of mediation or direction."), 124)) +
    theme_sens() + LIGHT_PANEL +
    theme(plot.subtitle = element_text(size = 10, colour = "grey25"),
          axis.text.x = element_text(angle = 20, hjust = 1))
  note_save(save_dual(pD, file.path(outdir, "figS_cross_drug_ER_leave_one_drug_out"),
                      width = 11, height = 7))

  # ---------- E: descriptive morph/ATeam ratio spread -----------------------
  er <- prim[abs(a_sd) >= ratio_thr]
  er[, ratio := abs(ecc_sd) / abs(a_sd)]
  med <- er[, .(m = median(ratio)), by = drug_f]
  pE <- ggplot(er, aes(drug_f, ratio, colour = drug_f)) +
    geom_hline(yintercept = 1, colour = "grey70", linetype = "dotted", linewidth = 0.4) +
    geom_crossbar(data = med, aes(drug_f, y = m, ymin = m, ymax = m),
                  width = 0.55, colour = "grey25", linewidth = 0.5, inherit.aes = FALSE) +
    geom_jitter(aes(size = retention_surv), width = 0.12, height = 0, alpha = 0.85) +
    scale_y_log10() +
    scale_color_manual(values = dp$cols, name = "drug / instrument") +
    scale_size_continuous(range = c(2, 5), name = "retention /\nsurvival", breaks = c(0.6, 0.8, 1.0)) +
    guides(colour = "none") +
    labs(title = "Cross-drug exclusion-restriction: descriptive morphology / ATeam ratio spread",
         subtitle = wrap_txt(sprintf(paste0("|morphology effect| / |ATeam reporter effect| at each dose with a safe denominator (|a_sd| >= %.2f). ",
                    "Grey bar = per-drug median. Descriptive q90/q10 spread across drugs/doses = %s%s."),
                    ratio_thr,
                    if (is.finite(ratio_spread)) formatC(ratio_spread, format = "f", digits = 0) else "n/a",
                    if (is.finite(ratio_spread)) "x" else ""), 124),
         x = "drug / instrument", y = "descriptive morphology / ATeam reporter effect ratio",
         caption = wrap_txt(paste("Ratio values are descriptive only and are not treated as reportable proportional coupling",
                    "unless strict gates pass. Log scale. This diagnostic does not establish causal direction or mediation."), 124)) +
    theme_sens() + LIGHT_PANEL +
    theme(plot.subtitle = element_text(size = 10, colour = "grey25"))
  note_save(save_dual(pE, file.path(outdir, "figS_cross_drug_ER_ratio_spread"),
                      width = 12, height = 7))

  invisible(TRUE)
}

# ============================================================================
# BRIDGE (F) + ENDPOINT-FAMILY SMALL-MULTIPLES (G): named-window analogue
# ============================================================================
# Read the blinded named-window slope table + coupling-class conclusions once.
s9   <- fread(file.path(NWDIR, "09_local_slope_ratios_by_endpoint_family.csv"))
ccc  <- fread(file.path(NWDIR, "conclusions_with_coupling_class.csv"))
key  <- fread(KEY_CSV)                                   # used ONLY for internal real-name labels
win_real <- merge(WINDOWS[, .(blind_window_id = window_label_blinded, blind_compound_id, regime_tag)],
                  key, by = "blind_compound_id", all.x = TRUE)
win_real[, real_label := sprintf("%s (%s)", real_compound, regime_tag)]

concl_join <- ccc[, .(blind_window_id, coupling_class, slopes_same_or_opposite_sign,
                      evidence_level_0_to_4)]

sign_class <- function(x) fifelse(x == "same", "same_sign",
                           fifelse(x == "opposite", "opposite_sign", "indeterminate_sign"))

# build one endpoint-family slice (bA,bM + coupling/sign/level + labels)
family_slice <- function(A_ep, M_ep, fam_label) {
  d <- s9[endpoint_family %in% c("level_to_level", "heterogeneity_to_heterogeneity") &
          A_endpoint == A_ep & M_endpoint == M_ep,
          .(blind_window_id = window_label_blinded, blind_compound_id, bA, bM)]
  d <- merge(d, concl_join, by = "blind_window_id", all.x = TRUE)
  d <- merge(d, win_real[, .(blind_window_id, real_label)], by = "blind_window_id", all.x = TRUE)
  d[, family := fam_label]
  d[, sign_cls := sign_class(slopes_same_or_opposite_sign)]
  d[, is_lvl3 := evidence_level_0_to_4 == 3L]
  d[]
}

# ---------- F: stand-alone bridge (level_to_level medians) ------------------
make_bridge <- function(outdir, public) {
  d <- family_slice("A_level_median", "M_level_median", "level")
  d[, coupling_f := factor(coupling_class, levels = names(COUPLING_COLORS))]
  if (public) {
    d[, lab := fifelse(is_lvl3 %in% TRUE, blind_window_id, NA_character_)]
    deny_scan_named(d[, .(blind_window_id, blind_compound_id, coupling_class, sign_cls, lab)], "bridge_F")
  } else {
    d[, lab := fifelse(is_lvl3 %in% TRUE, real_label, NA_character_)]
  }
  p <- ggplot(d, aes(bA, bM)) +
    ZERO_H + ZERO_V +
    geom_point(aes(colour = coupling_f, shape = sign_cls), size = 4.2, stroke = 1.2) +
    ggrepel::geom_text_repel(aes(label = lab), size = 3.6, min.segment.length = 0,
                             box.padding = 0.8, max.overlaps = 20, seed = 20260630L, na.rm = TRUE) +
    scale_colour_manual(values = COUPLING_COLORS, name = "coupling class", drop = TRUE) +
    scale_shape_manual(values = SIGN_SHAPES, labels = SIGN_LABELS, name = "slope signs", drop = TRUE) +
    labs(title = "Named-window analogue of the ATeam-morphology\nexclusion-restriction diagnostic",
         subtitle = wrap_txt(paste("One OPEN point per named window (10 windows): no reportable proportional ratio passed the strict gates,",
                    "so all points are open. Colour = coupling class; shape = slope-sign class. The two Level-3 windows are labelled."), 124),
         x = "local ATeam reporter slope  bA  (per log10 dose)",
         y = "local morphology slope  bM  (per log10 dose)",
         caption = wrap_txt(paste("Companion to the cross-drug instrument diagnostic, using the within-compound named-window dose slopes.",
                    "Open points = ratio withheld under strict gates. Descriptive only; does not establish causal mediation or direction.",
                    "Does NOT replace the primary local-slope-space figure (fig02)."), 124)) +
    theme_sens() + LIGHT_PANEL +
    theme(plot.subtitle = element_text(size = 9.5, colour = "grey25"))
  note_save(save_dual(p, file.path(outdir, "figS_named_window_ER_analogue_ATeam_to_morphology"),
                      width = 11, height = 7.2))
  invisible(d)
}

# ---------- G: endpoint-family small multiples -----------------------------
# Three SEPARATE families, never mixed on one axis:
#   1. level (A_level_median vs M_level_median)              [cell population level]
#   2. cell-to-cell heterogeneity (q90-q10 spread)            [cell-to-cell]
#   3. within-cell heterogeneity (within-cell MAD median)     [SECONDARY; never mixed w/ #1-2]
make_endpoint_multiples <- function(outdir, public) {
  fam_levels <- c("1. level\n(population median)",
                  "2. cell-to-cell heterogeneity\n(q90-q10)",
                  "3. within-cell heterogeneity (MAD)\n[SECONDARY - not mixed with 1-2]")
  fam1 <- family_slice("A_level_median",        "M_level_median",        fam_levels[1])
  fam2 <- family_slice("A_level_q90_minus_q10", "M_level_q90_minus_q10", fam_levels[2])
  fam3 <- family_slice("A_within_cell_MAD_median", "M_within_cell_MAD_median", fam_levels[3])
  D <- rbindlist(list(fam1, fam2, fam3))
  D[, family := factor(family, levels = fam_levels)]
  D[, coupling_f := factor(coupling_class, levels = names(COUPLING_COLORS))]
  if (public) {
    D[, lab := fifelse(is_lvl3 %in% TRUE, blind_window_id, NA_character_)]
    deny_scan_named(D[, .(blind_window_id, blind_compound_id, coupling_class, sign_cls, lab, family)], "endpoint_G")
  } else {
    D[, lab := fifelse(is_lvl3 %in% TRUE, real_label, NA_character_)]
  }
  p <- ggplot(D, aes(bA, bM)) +
    ZERO_H + ZERO_V +
    geom_point(aes(colour = coupling_f, shape = sign_cls), size = 3.6, stroke = 1.1) +
    ggrepel::geom_text_repel(aes(label = lab), size = 3.0, min.segment.length = 0,
                             box.padding = 0.6, max.overlaps = 20, seed = 20260630L, na.rm = TRUE) +
    facet_wrap(~ family, scales = "free", nrow = 1) +
    scale_colour_manual(values = COUPLING_COLORS, name = "coupling class", drop = TRUE) +
    scale_shape_manual(values = SIGN_SHAPES, labels = SIGN_LABELS, name = "slope signs", drop = TRUE) +
    labs(title = "Named-window endpoint families: ATeam vs morphology local slopes (open points)",
         subtitle = wrap_txt(paste("Each panel is a DISTINCT endpoint family with its own axes; one open point per window.",
                    "Panels 1-2 are cell-to-cell (population-level) families; panel 3 is the SECONDARY within-cell-heterogeneity",
                    "family and is NEVER combined with the cell-to-cell families. The two Level-3 windows are labelled."), 124),
         x = "local ATeam reporter slope  bA  (per log10 dose)",
         y = "local morphology slope  bM  (per log10 dose)",
         caption = wrap_txt(paste("Descriptive companion. Open points = no reportable proportional ratio under strict gates.",
                    "Cell-to-cell and within-cell heterogeneity are kept on separate panels by design.",
                    "Does not establish causal mediation or direction."), 124)) +
    theme_sens() + LIGHT_PANEL +
    theme(plot.subtitle = element_text(size = 9, colour = "grey25"),
          strip.text = element_text(size = 10, face = "bold"))
  note_save(save_dual(p, file.path(outdir, "figS_cross_drug_ER_endpoint_family_small_multiples"),
                      width = 15, height = 6))
  invisible(D)
}

# ============================================================================
# RUN
# ============================================================================
cat("== s08 cross-drug ER figures ==\n")
cat(sprintf("slope(through-origin)=%s p=%s | Pearson=%s | Spearman=%s | F_het=%s p=%s | ratio spread=%sx (|a_sd|>=%.2f)\n",
            fmt_n(slope_origin,3), fmt_p(slope_origin_p), fmt_n(pearson_r,2), fmt_n(spearman_rho,2),
            fmt_n(F_het,2), fmt_p(F_het_p),
            if (is.finite(ratio_spread)) formatC(ratio_spread,format="f",digits=0) else "n/a", ratio_thr))

# PUBLIC blinded
make_core_figs(file.path(ER_PUB, "cross_drug_ER_points_BLINDED.csv"),
               file.path(ER_PUB, "cross_drug_ER_leave_one_drug_out.csv"),
               ER_PUB, public = TRUE)
make_bridge(ER_PUB, public = TRUE)
make_endpoint_multiples(ER_PUB, public = TRUE)

# INTERNAL unblinded (real names as labels only)
make_core_figs(file.path(ER_INT, "cross_drug_ER_points_unblinded.csv"),
               file.path(ER_INT, "cross_drug_ER_leave_one_drug_out.csv"),
               ER_INT, public = FALSE)
make_bridge(ER_INT, public = FALSE)
make_endpoint_multiples(ER_INT, public = FALSE)

# ---- session + provenance helpers for the docs step ----
writeLines(capture.output(sessionInfo()), file.path(ER_PUB, "SESSIONINFO_figures.txt"))
cat("\n== wrote", length(generated), "figure files ==\n")
cat(paste(" ", sort(generated), collapse = "\n"), "\n")

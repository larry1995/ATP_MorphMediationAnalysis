#!/usr/bin/env Rscript
# s08_make_effect_space_ER_analogue_figures.R
#
# FIVE "effect-space / ER-analogue" SENSITIVITY figures built from the CURRENT
# strict named-window single-cell layer. Everything is a methods/sensitivity
# DIAGNOSTIC on the strict named-window result. These figures are DESCRIPTIVE /
# hypothesis-generating. They do NOT establish causal mediation or direction.
#
# The strict result is authoritative and unchanged:
#   10 named windows; 2 reach Level 3 (Window_002 high window; Window_003 low
#   window); 0 reach Level 4; 0 reportable slope ratios.
#
# Allowed language only: "ATeam reporter signal", "morphology", "standardized
# effect vs vehicle", "heterogeneity transition", "proportional local coupling".
# NEVER ATP production/depletion/synthesis/loss, "ATP effect", "mediation
# established", causal direction, A causes M / M causes A, mechanism proven.
#
# DUAL OUTPUT (identical computation; ONLY the display labels differ):
#   PUBLIC / BLINDED  -> results/blinded_named_window_single_cell/sensitivity/figures/
#                        Window_NNN labels only; NO real compound names anywhere.
#   INTERNAL/UNBLINDED -> internal_unblinded_review_package/named_window_effect_space/
#                        real names as LABELS ONLY (gitignored; never shipped).
#
# THE FIVE FIGURES (each PNG + SVG, 300 dpi):
#   1 figS_named_window_slope_space_ER_analogue       local bA vs bM slope space
#   2 figS_level3_effect_vs_<baseline>_ER_analogue    Level-3 windows, effect vs baseline
#   3 figS_all_named_windows_effect_vs_<baseline>_faceted   all 10 windows, faceted
#   4 figS_heterogeneity_effect_space                 cell-to-cell spread effect space
#   5 figS_within_cell_heterogeneity_effect_space     within-cell spread (SECONDARY)
#   where <baseline> = "vehicle" for PUBLIC blinded copies (the gitignored INTERNAL real-name
#   copies use the internal baseline label instead).
#
# ----------------------------------------------------------------------------
# EFFECT-vs-VEHICLE STANDARDIZATION (mirrors scripts/post_unblinded/07_crossdrug_iv_overid.R)
# ----------------------------------------------------------------------------
# Script 07 computed, for the cross-drug plot:
#   * a single pooled vehicle cell-level SD (sd over all vehicle cells), and
#   * a per-plate vehicle baseline LOCATION = mean(atp_median) / mean(morph_med_ecc)
#     over that plate's vehicle cells; then
#   * per condition x plate effect = (condition plate-MEAN - plate vehicle mean)/pooled SD,
#   * aggregated across plates with an unweighted MEAN.
#
# This script mirrors that structure on the FROZEN BLINDED cell table
# (results/blinded/02_cell_table.rds), with three explicit, documented
# robustifications that the task specifies:
#   (a) LOCATION uses the MEDIAN (per task: "A_level median at window-dose-plate").
#       Both the per-plate vehicle baseline location and the window-dose-plate
#       location are medians of the per-cell feature, so the two location
#       estimators are matched (median vs median).
#   (b) SCALE is the PER-PLATE vehicle SD of the per-cell feature (task: "per plate
#       ... SD"). Script 07 used one pooled SD; here the three per-plate SDs are
#       near-identical (A ~0.102-0.104; M ~0.0314-0.0320), so per-plate vs pooled
#       is immaterial (< ~2% of scale).
#   (c) AGGREGATION across plates is a RETENTION-WEIGHTED MEAN (weight = well
#       retention), which down-weights low-retention, collider-prone wells. The
#       unweighted across-plate MEDIAN is also stored and agrees to ~0.05 SD.
# vehicle baseline = analysis_role == "main_vehicle_control" cells (the blinded
# analogue of script-07's vehicle control), 22 wells/plate, all 3 plates.
# Eccentricity (M_level) is standardized on its RAW [0,1] scale (mirrors script
# 07's raw ecc_sd; no logit transform for the effect-vs-vehicle standardization).
#
# For the SPREAD figures (#4, #5) the SAME machinery is applied to spread
# metrics: the per-plate vehicle baseline LOCATION and SCALE of each spread metric
# are the median and SD of that metric ACROSS the 22 vehicle wells on that plate
# (a proper null distribution for a per-well spread statistic). Treatment-well
# spread metrics come from 04_well_distribution_summaries.csv and are computed
# with the identical formulas used by the generator (mad constant=1, IQR,
# type-7 q90-q10, per-cell within-cell medians), so vehicle and treatment spreads
# are directly comparable.
#
# Inputs (READ-ONLY): results/blinded/02_cell_table.rds,
#   results/blinded_named_window_single_cell/{04_well_distribution_summaries.csv,
#   09_local_slope_ratios_by_endpoint_family.csv, conclusions_with_coupling_class.csv}.
# Real-name label inputs (INTERNAL pass ONLY): KEY_CSV, PRIV_SELECTOR (via _config.R).

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
suppressWarnings(suppressPackageStartupMessages(library(ggrepel)))

# ---- locate repo; source central config + locked figure style --------------
args0    <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)[1]
SDIR <- if (!is.na(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)) else getwd()
ROOT <- normalizePath(file.path(SDIR, "..", "..", ".."), mustWork = TRUE)
Sys.setenv(ATPMM_ROOT = ROOT)
source(file.path(SDIR, "..", "_config.R"))   # PUB, SEED, WINDOWS, KEY_CSV, PRIV_SELECTOR, deny_scan_named
source(file.path(SDIR, "_sens_common.R"))    # theme_sens(), save_dual(), SENS_STYLE, wrap_txt()

set.seed(SEED)

PUB_FIG <- file.path(PUB, "sensitivity", "figures")                                  # public blinded
INT_DIR <- file.path(ROOT, "internal_unblinded_review_package", "named_window_effect_space")  # internal unblinded
SENS    <- file.path(PUB, "sensitivity")
dir.create(PUB_FIG, showWarnings = FALSE, recursive = TRUE)
dir.create(INT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- exact spread formulas (copied from 01_analyze_single_cell_named_windows.R) ----
qv   <- function(x, p) { x <- x[is.finite(x)]; if (!length(x)) return(NA_real_); as.numeric(quantile(x, p, names = FALSE, type = 7, na.rm = TRUE)) }
mad1 <- function(x)    { x <- x[is.finite(x)]; if (!length(x)) return(NA_real_); stats::mad(x, constant = 1, na.rm = TRUE) }
iqr1 <- function(x)    { x <- x[is.finite(x)]; if (!length(x)) return(NA_real_); IQR(x, na.rm = TRUE) }

WIN_ORDER <- WINDOWS[, .(analysis_id, window_label_blinded)][order(analysis_id)]   # NW001..NW010 (key-free)
LEVEL3    <- c("NW002", "NW003")                                                   # the two Level-3 windows

# ============================================================================
# (A) PER-PLATE VEHICLE BASELINES from the frozen blinded cell table
# ============================================================================
ct <- readRDS(CELLS_RDS); setDT(ct)
veh_cells <- ct[analysis_role == "main_vehicle_control"]
stopifnot(uniqueN(veh_cells$plate_id) == 3L)

# LEVEL baseline: per-plate median (location) + SD (scale) over vehicle cells.
base_level <- veh_cells[, .(A_loc = median(A_level, na.rm = TRUE), A_scale = sd(A_level, na.rm = TRUE),
                     M_loc = median(M_level, na.rm = TRUE), M_scale = sd(M_level, na.rm = TRUE)),
                 by = plate_id]

# SPREAD + WITHIN-CELL baseline: compute each per-cell-summary metric PER VEHICLE WELL
# (identical formulas to the generator), then per plate take median (location) + SD
# (scale) ACROSS the 22 vehicle wells -> the null distribution for a per-well spread stat.
veh_well <- veh_cells[, .(
  A_level_MAD                   = mad1(A_level),
  A_level_IQR                   = iqr1(A_level),
  A_level_q90_minus_q10         = qv(A_level, 0.90) - qv(A_level, 0.10),
  M_level_MAD                   = mad1(M_level),
  M_level_IQR                   = iqr1(M_level),
  M_level_q90_minus_q10         = qv(M_level, 0.90) - qv(M_level, 0.10),
  A_within_cell_variance_median = median(A_within_cell_variance, na.rm = TRUE),
  A_within_cell_MAD_median      = median(A_within_cell_MAD, na.rm = TRUE),
  M_within_cell_variance_median = median(M_within_cell_variance, na.rm = TRUE),
  M_within_cell_MAD_median      = median(M_within_cell_MAD, na.rm = TRUE)
), by = .(plate_id, well_id)]
N_VEH_WELLS <- veh_well[, .N, by = plate_id]

SPREAD_METS <- c("A_level_MAD","A_level_IQR","A_level_q90_minus_q10",
                 "M_level_MAD","M_level_IQR","M_level_q90_minus_q10",
                 "A_within_cell_variance_median","A_within_cell_MAD_median",
                 "M_within_cell_variance_median","M_within_cell_MAD_median")
base_spread <- veh_well[, {
  out <- list()
  for (m in SPREAD_METS) { out[[paste0(m, "__loc")]] <- median(get(m), na.rm = TRUE)
                           out[[paste0(m, "__scale")]] <- sd(get(m), na.rm = TRUE) }
  out
}, by = plate_id]

rm(ct); invisible(gc())

# ============================================================================
# (B) TREATMENT WELLS -> per-plate standardized effects -> window x dose aggregates
# ============================================================================
well <- fread(file.path(PUB, "04_well_distribution_summaries.csv"))
treat <- well[analysis_id %in% WIN_ORDER$analysis_id]
stopifnot(nrow(treat) == 123L, uniqueN(treat$analysis_id) == 10L)

# ---- LEVEL effect space (figs 2,3) ----
lvl <- merge(treat, base_level, by = "plate_id", all.x = TRUE)
lvl[, a_sd_p   := (A_level_median - A_loc) / A_scale]
lvl[, ecc_sd_p := (M_level_median - M_loc) / M_scale]
level_plate <- lvl[, .(analysis_id, window_label_blinded, dose_uM, plate_id,
                       well_id, retention, n_cells, a_sd_p, ecc_sd_p)]

# retention-weighted aggregate across plates per window x dose (+ robust median + sign QC)
wmean <- function(x, w) { ok <- is.finite(x) & is.finite(w) & w > 0; if (!any(ok)) return(NA_real_); weighted.mean(x[ok], w[ok]) }
level_agg <- level_plate[, .(
  n_wells = .N, n_cells = sum(n_cells), retention_mean = mean(retention),
  a_sd   = wmean(a_sd_p, retention),  ecc_sd = wmean(ecc_sd_p, retention),
  a_sd_plate_median = median(a_sd_p), ecc_sd_plate_median = median(ecc_sd_p),
  a_sign_consistent = uniqueN(sign(a_sd_p)) == 1L, ecc_sign_consistent = uniqueN(sign(ecc_sd_p)) == 1L
), by = .(analysis_id, window_label_blinded, dose_uM)][order(analysis_id, dose_uM)]

# ---- SPREAD effect space: cell-to-cell (fig 4) and within-cell (fig 5) ----
# long table: one row per (window,dose,plate,metric_family,side)->standardized effect
make_spread_long <- function(treat_dt, base_dt, families) {
  # families: list(name=, A=<col>, M=<col>) describing the matched A/M metric pair
  out <- rbindlist(lapply(families, function(f) {
    a_loc <- base_dt[[paste0(f$A, "__loc")]];  a_sc <- base_dt[[paste0(f$A, "__scale")]]
    m_loc <- base_dt[[paste0(f$M, "__loc")]];  m_sc <- base_dt[[paste0(f$M, "__scale")]]
    bk <- data.table(plate_id = base_dt$plate_id, a_loc, a_sc, m_loc, m_sc)
    d  <- merge(treat_dt[, .(analysis_id, window_label_blinded, dose_uM, plate_id, retention, n_cells,
                             A_val = get(f$A), M_val = get(f$M))], bk, by = "plate_id", all.x = TRUE)
    d[, `:=`(metric = f$name,
             a_eff_p = (A_val - a_loc) / a_sc,
             m_eff_p = (M_val - m_loc) / m_sc)]
    d[, .(analysis_id, window_label_blinded, dose_uM, plate_id, metric, retention, n_cells, a_eff_p, m_eff_p)]
  }))
  out
}
cell2cell_fam <- list(
  list(name = "MAD",         A = "A_level_MAD",           M = "M_level_MAD"),
  list(name = "IQR",         A = "A_level_IQR",           M = "M_level_IQR"),
  list(name = "q90_minus_q10", A = "A_level_q90_minus_q10", M = "M_level_q90_minus_q10"))
within_fam <- list(
  list(name = "within-cell variance (median)", A = "A_within_cell_variance_median", M = "M_within_cell_variance_median"),
  list(name = "within-cell MAD (median)",      A = "A_within_cell_MAD_median",      M = "M_within_cell_MAD_median"))

aggregate_spread <- function(long_dt) {
  long_dt[, .(n_wells = .N, n_cells = sum(n_cells), retention_mean = mean(retention),
              a_eff = wmean(a_eff_p, retention), m_eff = wmean(m_eff_p, retention),
              a_eff_plate_median = median(a_eff_p), m_eff_plate_median = median(m_eff_p)),
          by = .(analysis_id, window_label_blinded, dose_uM, metric)][order(analysis_id, metric, dose_uM)]
}
cell2cell_long <- make_spread_long(treat, base_spread, cell2cell_fam)
within_long    <- make_spread_long(treat, base_spread, within_fam)
cell2cell_agg  <- aggregate_spread(cell2cell_long)
within_agg     <- aggregate_spread(within_long)

# ============================================================================
# (C) FIGURE-1 slope-space table (local bA vs bM; coupling class; sign; level)
# ============================================================================
ratios <- fread(file.path(PUB, "09_local_slope_ratios_by_endpoint_family.csv"))
ccc    <- fread(file.path(PUB, "conclusions_with_coupling_class.csv"))
sl <- ratios[endpoint_family == "level_to_level" & A_endpoint == "A_level_median" & M_endpoint == "M_level_median",
             .(analysis_id, window_label_blinded, bA, bM, ratio_reportable)]
cc <- ccc[, .(analysis_id, coupling_class, slopes_same_or_opposite_sign, evidence_level_0_to_4)]
fig1 <- merge(sl[analysis_id %in% WIN_ORDER$analysis_id], cc, by = "analysis_id")
fig1[, sign_class := fifelse(slopes_same_or_opposite_sign == "same", "same",
                      fifelse(slopes_same_or_opposite_sign == "opposite", "opposite", "nd"))]
fig1[, evidence := paste0("Level ", evidence_level_0_to_4)]
# strict result: 0 reportable slope ratios -> every point OPEN
stopifnot(all(fig1$ratio_reportable %in% c(FALSE, NA)))
setorder(fig1, analysis_id)

# ============================================================================
# (D) LABEL MAPS  — public (blinded) vs internal (real names as labels only)
# ============================================================================
pub_lab <- WIN_ORDER[, .(analysis_id, win_disp = window_label_blinded)]
sel <- fread(PRIV_SELECTOR)                                  # analysis_id, real_name, requested_window_label_private
int_lab <- merge(WIN_ORDER[, .(analysis_id)], sel[, .(analysis_id, win_disp = requested_window_label_private)],
                 by = "analysis_id", all.x = TRUE)
int_lab[is.na(win_disp), win_disp := analysis_id]
# decode key is read here for provenance/label completeness (compound names not used as plot labels;
# window labels already carry the requested-window naming). Kept so the internal pass is self-documenting.
key <- fread(KEY_CSV)

# ============================================================================
# (E) SHARED STYLE + CAPTION HELPERS
# ============================================================================
COUPLING_COLORS <- c("nonproportional_multi_regime" = "#D55E00",
                     "decoupled_M_only"             = "#0072B2",
                     "coordinated_co_response"      = "#009E73",
                     "indeterminate"                = "#999999")
coupling_pretty <- function(x) gsub("_", " ", x)
SIGN_SHAPES <- c(same = 21L, opposite = 24L, nd = 22L)       # circle / triangle / square (all rendered OPEN)
# 10-colour qualitative palette for windows (Okabe-Ito 8 + 2), keyed later by display label
WIN_PAL10 <- c("#E69F00","#56B4E9","#009E73","#F0E442","#0072B2",
               "#D55E00","#CC79A7","#000000","#999933","#882255")

# Text labels (captions, axis titles, unit notes) are BASELINE-LABEL dependent and are
# therefore built per render mode: the PUBLIC blinded copies say "vehicle" (the firewall
# forbids the raw baseline token in shipped outputs); the gitignored INTERNAL real-name
# copies use the internal baseline label. Computation is identical either way.
make_labels <- function(bl) list(
  CAP_BASE = paste(
    "Descriptive methods/sensitivity diagnostic on the strict named-window single-cell result; it does NOT",
    "establish causal mediation or direction. Strict result (authoritative, unchanged): 10 named windows;",
    "2 reach Level 3 (Window_002, Window_003); 0 reach Level 4; 0 reportable slope ratios. Standardized",
    sprintf("effect vs %s = (per-plate median feature - per-plate %s median)/per-plate %s SD, retention-weighted", bl, bl, bl),
    sprintf("across plates (mirrors the cross-drug effect-vs-%s method).", bl)),
  # Short axis titles (units moved into captions so long titles never clip the canvas)
  AX_A  = sprintf("Standardized ATeam-reporter effect vs %s  (a_sd)", bl),
  AX_M  = sprintf("Standardized morphology effect vs %s  (ecc_sd)", bl),
  AX_AS = sprintf("Standardized ATeam-reporter spread effect vs %s", bl),
  AX_MS = sprintf("Standardized morphology spread effect vs %s", bl),
  AX_AW = sprintf("Standardized within-cell ATeam-reporter spread vs %s", bl),
  AX_MW = sprintf("Standardized within-cell morphology spread vs %s", bl),
  UNIT_LEVEL  = sprintf("Axes are in per-plate %s SD units (a_sd, ecc_sd).", bl),
  UNIT_SPREAD = sprintf("Axes are in per-plate %s across-well SD units (the SD of each spread metric across %s wells per plate).", bl, bl))

dose_path_aes <- function() list(
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.5),
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.5))

# ============================================================================
# (F) RENDER ALL FIVE FIGURES FOR ONE LABEL MODE
#     mode: "blinded" (public) or "unblinded" (internal). Computation identical;
#     only win_disp labels and a small mode tag differ.
# ============================================================================
render_all <- function(mode, outdir, lab) {
  is_pub  <- identical(mode, "blinded")
  # PUBLIC blinded copies say "vehicle"; the gitignored INTERNAL real-name copies use the
  # internal baseline label. `bl` drives BOTH the on-figure baseline label AND the figure-2/3
  # filename token, so the public files are *effect_vs_vehicle* (internal copies use the
  # corresponding internal-baseline filename token instead).
  bl <- if (is_pub) "vehicle" else "DMSO"
  L  <- make_labels(bl)
  CAP_BASE <- L$CAP_BASE
  AX_A <- L$AX_A; AX_M <- L$AX_M; AX_AS <- L$AX_AS; AX_MS <- L$AX_MS; AX_AW <- L$AX_AW; AX_MW <- L$AX_MW
  UNIT_LEVEL <- L$UNIT_LEVEL; UNIT_SPREAD <- L$UNIT_SPREAD
  # internal warning rides in the SUBTITLE (never the title), so titles stay short and never clip.
  sub2 <- function(txt) if (is_pub) txt else
    paste0("[INTERNAL UNBLINDED COPY - real names as labels only; not for distribution]\n", txt)
  ttl  <- function(txt) wrap_txt(txt, 64)
  th_eff <- theme(axis.title = element_text(size = 12), plot.subtitle = element_text(size = 9.5, colour = "grey30"))
  win_lev <- merge(WIN_ORDER, lab, by = "analysis_id")[order(analysis_id), win_disp]
  win_pal <- setNames(WIN_PAL10[seq_along(win_lev)], win_lev)
  add_disp <- function(dt) { d <- merge(dt, lab, by = "analysis_id"); d[, win_disp := factor(win_disp, levels = win_lev)]; d }

  # ---------------- FIGURE 1: local bA vs bM slope space ----------------
  f1 <- merge(fig1, lab, by = "analysis_id")
  f1[, lab_txt := fifelse(analysis_id %in% LEVEL3, win_disp, NA_character_)]
  f1[, coupling_disp := coupling_pretty(coupling_class)]
  coup_lev   <- intersect(names(COUPLING_COLORS), unique(f1$coupling_class))
  coup_vals  <- setNames(COUPLING_COLORS[coup_lev], coupling_pretty(coup_lev))
  f1[, coupling_disp := factor(coupling_disp, levels = coupling_pretty(coup_lev))]
  f1[, sign_class := factor(sign_class, levels = names(SIGN_SHAPES))]
  set.seed(SEED)
  p1 <- ggplot(f1, aes(bA, bM)) + dose_path_aes() +
    geom_point(aes(colour = coupling_disp, shape = sign_class), size = SENS_STYLE$point_size + 1.2,
               stroke = 1.1, fill = NA) +
    ggrepel::geom_text_repel(aes(label = lab_txt), size = 3.8, fontface = "bold", colour = "grey15",
                             min.segment.length = 0, box.padding = 0.8, max.overlaps = 30, na.rm = TRUE, seed = SEED) +
    scale_colour_manual(values = coup_vals, name = "Coupling class", drop = TRUE) +
    scale_shape_manual(values = SIGN_SHAPES, name = "Slope-sign class",
                       labels = c(same = "same-sign", opposite = "opposite-sign", nd = "not determined"), drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(shape = 21L, fill = NA, stroke = 1.1))) +
    labs(title = ttl("Local ATeam-reporter vs morphology slope space across named windows"),
         subtitle = sub2(wrap_txt(paste("ER-style slope-coupling analogue of the strict current analysis. One OPEN point per named window",
                                   "(all 10 ratios withheld under the strict gate). bA, bM = local slopes per log10 dose. The two",
                                   "Level-3 windows are labelled."), 112)),
         x = "Local ATeam-reporter slope  bA  (per log10 dose)",
         y = "Local morphology slope  bM  (per log10 dose)",
         caption = wrap_txt(paste(CAP_BASE, "Points are OPEN because no window yields a reportable slope ratio. Colour = coupling",
                                  "class; shape = whether local bA and bM share sign. Purpose: strict slope-coupling analogue;",
                                  "this does NOT replace the primary slope-space figure."), 118)) +
    theme_sens() + theme(plot.subtitle = element_text(size = 9.5, colour = "grey30"))
  save_dual(p1, file.path(outdir, "figS_named_window_slope_space_ER_analogue"), width = 9.8, height = 6.8)

  # ---------------- FIGURE 2: Level-3 windows, effect vs vehicle ----------------
  l3_agg <- add_disp(level_agg[analysis_id %in% LEVEL3])
  l3_pl  <- add_disp(level_plate[analysis_id %in% LEVEL3])
  l3_lab <- l3_agg[, .SD[c(1L, .N)], by = win_disp]                       # label first + last dose per window
  set.seed(SEED)
  p2 <- ggplot(l3_agg, aes(a_sd, ecc_sd, colour = win_disp)) + dose_path_aes() +
    geom_point(data = l3_pl, aes(a_sd_p, ecc_sd_p), shape = 21, fill = NA, size = 1.9, alpha = 0.45, stroke = 0.5) +
    geom_path(aes(group = win_disp), linewidth = SENS_STYLE$line_width, alpha = 0.9,
              arrow = arrow(length = unit(0.10, "inches"), type = "closed")) +
    geom_point(aes(size = retention_mean), alpha = 0.95) +
    ggrepel::geom_text_repel(data = l3_lab, aes(label = sprintf("%.2g uM", dose_uM)), size = 3.2,
                             min.segment.length = 0, box.padding = 0.55, max.overlaps = 30, seed = SEED, show.legend = FALSE) +
    scale_colour_manual(values = win_pal, name = "Named window") +
    scale_size_continuous(range = c(2.4, 6.2), name = sprintf("retention\n(mean vs %s)", bl)) +
    labs(title = ttl(sprintf("Level-3 windows: standardized effect vs %s (cross-drug-style effect space)", bl)),
         subtitle = sub2(wrap_txt(paste(sprintf("Closest readable analogue of the cross-drug effect-vs-%s plot, for the two Level-3 windows.", bl),
                                   "Large points = retention-weighted window x dose aggregate (dose-ordered arrow = increasing dose);",
                                   "small open points = per plate x dose. Point size = mean retention."), 116)),
         x = AX_A, y = AX_M,
         caption = wrap_txt(paste(CAP_BASE, "Trajectories show how the standardized ATeam-reporter and morphology effects co-move",
                                  "ACROSS dose; the arrow marks increasing dose and carries NO causal/temporal meaning.", UNIT_LEVEL), 118)) +
    theme_sens() + th_eff
  save_dual(p2, file.path(outdir, sprintf("figS_level3_effect_vs_%s_ER_analogue", bl)), width = 9.4, height = 6.8)

  # ---------------- FIGURE 3: all 10 windows, faceted, effect vs vehicle ----------------
  all_agg <- add_disp(level_agg)
  set.seed(SEED)
  p3 <- ggplot(all_agg, aes(a_sd, ecc_sd)) + dose_path_aes() +
    geom_path(aes(group = win_disp), colour = "grey55", linewidth = 0.6,
              arrow = arrow(length = unit(0.07, "inches"), type = "closed")) +
    geom_point(aes(fill = dose_uM), shape = 21, size = 3.0, stroke = 0.4, colour = "grey20") +
    facet_wrap(~ win_disp, nrow = 2) +
    scale_fill_viridis_c(trans = "log10", option = "C", name = "dose (uM)") +
    labs(title = ttl(sprintf("All 10 named windows: standardized effect vs %s (faceted)", bl)),
         subtitle = sub2(wrap_txt(paste("Full current result. One facet per named window (shared axes). Points = retention-weighted",
                                   "window x dose aggregate; grey arrow = dose-ordered trajectory (increasing dose). Reference lines at 0."), 118)),
         x = AX_A, y = AX_M,
         caption = wrap_txt(paste(CAP_BASE, sprintf("Faceting shows every window's effect-vs-%s trajectory on one shared scale;", bl),
                                  "descriptive co-movement only, no direction implied.", UNIT_LEVEL), 118)) +
    theme_sens() + th_eff + theme(strip.text = element_text(size = 10, face = "bold"),
                         panel.spacing = unit(0.6, "lines"))
  save_dual(p3, file.path(outdir, sprintf("figS_all_named_windows_effect_vs_%s_faceted", bl)), width = 12.2, height = 6.4)

  # ---------------- FIGURE 4: cell-to-cell heterogeneity effect space ----------------
  c2c <- add_disp(cell2cell_agg)
  c2c[, metric := factor(metric, levels = c("MAD","IQR","q90_minus_q10"),
                         labels = c("MAD","IQR","q90 - q10"))]
  set.seed(SEED)
  p4 <- ggplot(c2c, aes(a_eff, m_eff, colour = win_disp)) + dose_path_aes() +
    geom_path(aes(group = interaction(win_disp, metric)), linewidth = 0.5, alpha = 0.6) +
    geom_point(aes(size = dose_uM), alpha = 0.9) +
    facet_wrap(~ metric, nrow = 1) +
    scale_colour_manual(values = win_pal, name = "Named window") +
    scale_size_continuous(trans = "log10", range = c(1.8, 5.0), name = "dose (uM)") +
    labs(title = ttl(sprintf("Cell-to-cell heterogeneity effect space (spread vs %s)", bl)),
         subtitle = sub2(wrap_txt(paste("ATeam-reporter vs morphology CELL-TO-CELL spread. Per-well spread (MAD, IQR, q90-q10 of single-cell",
                                   sprintf("A_level / M_level), standardized vs the %s across-well spread baseline. One point per window x dose x", bl),
                                   "metric; faceted by spread metric; dose-ordered path per window."), 118)),
         x = AX_AS, y = AX_MS,
         caption = wrap_txt(paste(CAP_BASE, "Heterogeneity transition = dose-dependent change in cell-to-cell spread (not necessarily",
                                  sprintf("in the mean). Spread baselines use the median and SD of each metric across the %s wells per plate.", bl), UNIT_SPREAD), 118)) +
    theme_sens() + th_eff + theme(strip.text = element_text(size = 11, face = "bold"),
                         panel.spacing = unit(0.7, "lines"))
  save_dual(p4, file.path(outdir, "figS_heterogeneity_effect_space"), width = 12.4, height = 6.0)

  # ---------------- FIGURE 5: within-cell heterogeneity effect space (SECONDARY) ----------------
  wc <- add_disp(within_agg)
  wc[, metric := factor(metric, levels = c("within-cell variance (median)","within-cell MAD (median)"))]
  set.seed(SEED)
  p5 <- ggplot(wc, aes(a_eff, m_eff, colour = win_disp)) + dose_path_aes() +
    geom_path(aes(group = interaction(win_disp, metric)), linewidth = 0.5, alpha = 0.6) +
    geom_point(aes(size = dose_uM), alpha = 0.9) +
    facet_wrap(~ metric, nrow = 1) +
    scale_colour_manual(values = win_pal, name = "Named window") +
    scale_size_continuous(trans = "log10", range = c(1.8, 5.0), name = "dose (uM)") +
    labs(title = ttl("Within-cell heterogeneity effect space (SECONDARY)"),
         subtitle = sub2(wrap_txt(paste(sprintf("Intracellular spread vs %s. SECONDARY within-cell extension, DISTINCT from the cell-to-cell figure.", bl),
                                   "Uses per-cell INTRACELLULAR variability (A/M within-cell variance and MAD, median across cells per well),",
                                   sprintf("standardized vs the %s across-well baseline. One point per window x dose x metric.", bl)), 118)),
         x = AX_AW, y = AX_MW,
         caption = wrap_txt(paste("SECONDARY within-cell extension: per-cell intracellular spread, summarized across cells per well.",
                                  "This is DISTINCT from the cell-to-cell heterogeneity figure (do not conflate the two).", CAP_BASE, UNIT_SPREAD), 118)) +
    theme_sens() + th_eff + theme(strip.text = element_text(size = 11, face = "bold"),
                         panel.spacing = unit(0.7, "lines"))
  save_dual(p5, file.path(outdir, "figS_within_cell_heterogeneity_effect_space"), width = 11.4, height = 6.2)

  invisible(TRUE)
}

# ============================================================================
# (G) RENDER both modes; write supporting standardized-value tables
# ============================================================================
render_all("blinded",   PUB_FIG, pub_lab)
render_all("unblinded", INT_DIR, int_lab)

# blinded supporting table (level + spread + within effects), keyed by blinded window label.
# Each public table is passed through the canonical deny_scan_named() firewall (from _config.R)
# before it is written, so no real compound name / raw baseline token can leak into a public CSV.
sup_level  <- copy(level_agg)[, kind := "level_AvsM"]
deny_scan_named(level_agg,     "effect_space_level_vs_vehicle_standardized.csv")
deny_scan_named(cell2cell_agg, "effect_space_cell_to_cell_spread_vs_vehicle_standardized.csv")
deny_scan_named(within_agg,    "effect_space_within_cell_spread_vs_vehicle_standardized.csv")
fwrite(level_agg,   file.path(SENS, "effect_space_level_vs_vehicle_standardized.csv"))
fwrite(cell2cell_agg, file.path(SENS, "effect_space_cell_to_cell_spread_vs_vehicle_standardized.csv"))
fwrite(within_agg,  file.path(SENS, "effect_space_within_cell_spread_vs_vehicle_standardized.csv"))
# internal twins with real-name window labels
fwrite(merge(level_agg, int_lab, by = "analysis_id"),    file.path(INT_DIR, "effect_space_level_vs_DMSO_standardized_unblinded.csv"))
fwrite(merge(cell2cell_agg, int_lab, by = "analysis_id"), file.path(INT_DIR, "effect_space_cell_to_cell_spread_vs_DMSO_standardized_unblinded.csv"))
fwrite(merge(within_agg, int_lab, by = "analysis_id"),    file.path(INT_DIR, "effect_space_within_cell_spread_vs_DMSO_standardized_unblinded.csv"))

# ============================================================================
# (H) PUBLIC LEAK FIREWALL — handled inline by the canonical deny_scan_named()
# ============================================================================
# The public name-free firewall is enforced by deny_scan_named() (sourced from
# scripts/blinded_named_window/_config.R, the single source of truth for the
# denylist) applied to each public supporting table immediately before it is
# written above. The public figures are name-free by construction: the public
# render pass uses only the blinded window labels (pub_lab / Window_NNN) and the
# "vehicle" baseline token, so no real compound name can reach a shipped figure.
# Existence sanity check for the five public figure pairs:
pub_fig_files <- file.path(PUB_FIG, c(outer(
  c("figS_named_window_slope_space_ER_analogue", "figS_level3_effect_vs_vehicle_ER_analogue",
    "figS_all_named_windows_effect_vs_vehicle_faceted", "figS_heterogeneity_effect_space",
    "figS_within_cell_heterogeneity_effect_space"),
  c(".svg", ".png"), paste0)))
stopifnot(all(file.exists(pub_fig_files)))

cat("\n================ s08 effect-space ER-analogue figures: DONE ================\n")
cat(sprintf("vehicle baseline = main_vehicle_control; %s vehicle wells/plate; 3 plates.\n",
            paste(N_VEH_WELLS$N, collapse = "/")))
cat("Per-plate vehicle LEVEL baseline (location=median, scale=SD):\n"); print(base_level)
cat("\nPUBLIC (blinded) figures + tables ->\n  ", PUB_FIG, "\n")
cat("INTERNAL (unblinded) figures + tables ->\n  ", INT_DIR, "\n")
cat("\nPublic name-free firewall: deny_scan_named() passed on all public supporting tables.\n")
cat("\n-- Level-3 standardized effect vs vehicle (per window x dose) --\n")
print(level_agg[analysis_id %in% LEVEL3,
                .(window_label_blinded, dose_uM, n_cells, retention = round(retention_mean, 2),
                  a_sd = round(a_sd, 3), ecc_sd = round(ecc_sd, 3),
                  a_sign_ok = a_sign_consistent, ecc_sign_ok = ecc_sign_consistent)])

#!/usr/bin/env Rscript
# s03_make_sensitivity_figures.R
#
# §5 + §6 PUBLIC BLINDED sensitivity figures (SVG + PNG). All blinded
# (Window_NNN / Compound_NNN); no real names. Style locked in _sens_common.R.
#
#   fig_local_slope_space_sensitivity       (§5A) x = bA, y = bM, one point/window
#   fig_heterogeneity_transition            (§5B) A/M median vs heterogeneity by dose
#   fig_QC_gate_sensitivity_heatmap         (§6)  windows x gates, strict vs sensitivity
#
# Inputs (READ-ONLY, blinded): local_slope_ratios_by_endpoint_family.csv,
#   all_compound_conclusions.csv, 04_well_distribution_summaries.csv,
#   single_cell_added_value_conclusions.csv, sensitivity/qc_threshold_sensitivity.csv,
#   sensitivity/gate_proximity_to_Level4.csv

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
suppressWarnings(suppressPackageStartupMessages(library(ggrepel)))

args0 <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)[1]
SDIR <- if (!is.na(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)) else getwd()
ROOT <- normalizePath(file.path(SDIR, "..", "..", ".."), mustWork = TRUE)
Sys.setenv(ATPMM_ROOT = ROOT)
source(file.path(SDIR, "..", "_config.R"))
source(file.path(SDIR, "_sens_common.R"))
SENS <- file.path(PUB, "sensitivity"); FIGD <- file.path(SENS, "figures")
dir.create(FIGD, showWarnings = FALSE, recursive = TRUE)

CO_CAP  <- wrap_txt("This figure summarizes descriptive replicated dose-response co-movement between ATeam reporter signal and morphology. It does not establish causal mediation or direction.")
HET_CAP <- wrap_txt("Heterogeneity transition means a dose-dependent change in cell-to-cell spread or distribution shape, not necessarily a change in the mean.")
QC_CAP  <- wrap_txt("QC sensitivity asks whether a stronger conclusion is near the threshold. If large relaxation is required, the safer interpretation is no robust proportional coupling. Fieller is reported explicitly and is never converted from unbounded to finite.")

# ---- inputs ----
ratios <- fread(file.path(PUB, "local_slope_ratios_by_endpoint_family.csv"))
concl  <- fread(file.path(PUB, "all_compound_conclusions.csv"))
well   <- fread(file.path(PUB, "04_well_distribution_summaries.csv"))
addval <- fread(file.path(PUB, "single_cell_added_value_conclusions.csv"))
qc     <- fread(file.path(SENS, "qc_threshold_sensitivity.csv"))
prox   <- fread(file.path(SENS, "gate_proximity_to_Level4.csv"))

# ============================================================================
# FIGURE 1 — local slope space (x = bA, y = bM)
# ============================================================================
sl <- ratios[endpoint_family == "level_to_level" & A_endpoint == "A_level_median",
             .(blind_window_id = window_label_blinded, bA, bM, fieller_type, ratio_reportable)]
cc <- concl[, .(blind_window_id, evidence_level_0_to_4, A_response_detected, M_response_detected,
                slopes_same_or_opposite_sign)]
fig1 <- merge(sl, cc, by = "blind_window_id")
fig1 <- merge(fig1, prox[, .(blind_window_id, proximity = conclusion)], by = "blind_window_id", all.x = TRUE)
fig1[, level := level_label(evidence_level_0_to_4)]
fig1[, reportable := fifelse(ratio_reportable %in% TRUE, "reportable", "withheld")]
fig1[, sign_shape := fifelse(sign(bA) == sign(bM), "same_sign", "opposite_sign")]
fig1[, near_threshold := proximity == "near-threshold sensitivity candidate"]
fig1[, lab := fifelse(evidence_level_0_to_4 == 3L | near_threshold == TRUE, blind_window_id, NA_character_)]

p1 <- ggplot(fig1, aes(bA, bM)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.5) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.5) +
  # secondary ring marks near-threshold (sensitivity-only) windows
  geom_point(data = fig1[near_threshold == TRUE], aes(bA, bM), shape = 21, size = SENS_STYLE$point_size + 3.4,
             colour = "#D55E00", fill = NA, stroke = 1.2) +
  geom_point(aes(fill = level, shape = sign_shape), size = SENS_STYLE$point_size + 1, stroke = SENS_STYLE$point_stroke, colour = "grey20") +
  ggrepel::geom_text_repel(aes(label = lab), size = 3.7, min.segment.length = 0, box.padding = 0.7, max.overlaps = 20, na.rm = TRUE) +
  scale_fill_manual(values = SENS_LEVEL_COLORS, name = "Primary evidence level", drop = TRUE) +
  scale_shape_manual(values = c(same_sign = 21L, opposite_sign = 24L),
                     labels = c(same_sign = "same-sign (bA,bM)", opposite_sign = "opposite-sign"), name = "Slope signs") +
  guides(fill = guide_legend(override.aes = list(shape = 21L))) +
  labs(title = "Local ATeam-morphology slope space across requested windows",
       subtitle = wrap_txt("One point per named window. A red ring marks a near-threshold window (reaches Level 4 only under sensitivity relaxation - NOT a primary result). Labels: Level 3 + near-threshold windows.", 112),
       x = "Local ATeam reporter slope  bA  (per log10 dose)",
       y = "Local morphology slope  bM  (per log10 dose)",
       caption = CO_CAP) +
  theme_sens() + theme(plot.subtitle = element_text(size = 9.5, colour = "grey30"))
save_dual(p1, file.path(FIGD, "fig_local_slope_space_sensitivity"), width = 9.2, height = 6.0)

# ============================================================================
# FIGURE 2 — heterogeneity transition (mean vs spread, by dose, plate points)
# ============================================================================
het_windows <- addval[single_cell_added_value_class == "heterogeneity_reveals_transition", window_label_blinded]
W2 <- WINDOWS[window_label_blinded %in% het_windows]
panels <- rbindlist(lapply(seq_len(nrow(W2)), function(i) {
  aid <- W2$analysis_id[i]; bw <- W2$window_label_blinded[i]
  w <- well[analysis_id == aid]
  if (!nrow(w)) return(NULL)
  rbindlist(list(
    w[, .(blind_window_id = bw, dose_uM, plate_id, panel = "1. Morphology median", value = M_level_median)],
    w[, .(blind_window_id = bw, dose_uM, plate_id, panel = "2. Morphology heterogeneity (q90-q10)", value = M_level_q90_minus_q10)],
    w[, .(blind_window_id = bw, dose_uM, plate_id, panel = "3. ATeam median", value = A_level_median)],
    w[, .(blind_window_id = bw, dose_uM, plate_id, panel = "4. ATeam heterogeneity (q90-q10)", value = A_level_q90_minus_q10)]
  ))
}))
panels[, plate_id := factor(plate_id)]
# plate-level median line (median across that plate's wells at each dose) — never pool cells as replicates
pl_line <- panels[, .(value = median(value, na.rm = TRUE)), by = .(blind_window_id, panel, plate_id, dose_uM)]

p2 <- ggplot(panels, aes(dose_uM, value, colour = plate_id)) +
  geom_line(data = pl_line, aes(group = plate_id), linewidth = SENS_STYLE$line_width, alpha = 0.85) +
  geom_point(size = 2.3, alpha = 0.8) +
  facet_grid(panel ~ blind_window_id, scales = "free", switch = "y") +
  scale_x_log10() +
  scale_colour_brewer(palette = "Dark2", name = "Plate") +
  labs(title = "Single-cell value-add: dose-modulated heterogeneity vs mean",
       subtitle = wrap_txt("Mean/median (rows 1,3) shown separately from heterogeneity spread (rows 2,4). Points = wells; lines = plate medians.", 120),
       x = "Dose (uM, log scale)", y = NULL, caption = HET_CAP) +
  theme_sens() +
  theme(strip.text.y.left = element_text(angle = 0, hjust = 1, size = 9.5),
        strip.text.x = element_text(size = 10), plot.subtitle = element_text(size = 9.5, colour = "grey30"),
        panel.spacing = unit(0.7, "lines"))
save_dual(p2, file.path(FIGD, "fig_heterogeneity_transition"),
          width = 3.0 + 2.6 * nrow(W2), height = 8.4)

# ============================================================================
# FIGURE 3 — QC gate sensitivity heatmap (windows x gates)
# ============================================================================
GATES <- c("retention", "denominator", "one_slope", "plate_consistency", "saturation", "fieller")
PRIMcfg <- list(retention = "primary(0.60)", denominator = "primary(|t|>=3.2)",
                one_slope = "strict", plate_consistency = "two_thirds", saturation = "primary")
extreme_levels <- list(retention = "none", denominator = "none", one_slope = "ignored",
                       plate_consistency = "none", saturation = "ignored")
relax_levels <- list(
  retention = c("0.50", "0.40", "0.30", "none"),
  denominator = c("|t|>=2.5", "|t|>=2.0", "|t|>=1.5", "none"),
  one_slope = c("relaxed", "warn_only", "ignored"),
  plate_consistency = c("none"),
  saturation = c("relaxed", "ignored"))
colmap <- c(retention = "retention_threshold", denominator = "denominator_gate", one_slope = "one_slope_rule",
            plate_consistency = "plate_consistency_rule", saturation = "saturation_floor_rule")

prim_rows <- qc[retention_threshold == PRIMcfg$retention & denominator_gate == PRIMcfg$denominator &
                  one_slope_rule == PRIMcfg$one_slope & plate_consistency_rule == PRIMcfg$plate_consistency &
                  saturation_floor_rule == PRIMcfg$saturation]

cell_status <- function(bw, gate) {
  pf <- prim_rows[blind_window_id == bw]
  failed <- strsplit(pf$gates_failed, ";")[[1]]
  if (gate == "fieller") {
    return(if ("fieller_unbounded" %in% failed) "fail_hard" else "strict_pass")
  }
  fails_strict <- gate %in% failed
  if (!fails_strict) return("strict_pass")
  # single-gate relaxation of THIS gate (others primary); does the window become reportable?
  sub <- qc[blind_window_id == bw &
              get(colmap["retention"]) == ifelse(gate == "retention", get(colmap["retention"]), PRIMcfg$retention)]
  # build single-gate filter explicitly
  flt <- qc[blind_window_id == bw]
  for (g2 in names(PRIMcfg)) if (g2 != gate) flt <- flt[get(colmap[g2]) == PRIMcfg[[g2]]]
  flt <- flt[get(colmap[gate]) %in% c(PRIMcfg[[gate]], relax_levels[[gate]])]
  rec <- flt[slope_ratio_reportable == TRUE]
  if (!nrow(rec)) return("fail_hard")
  if (all(rec[[colmap[gate]]] == extreme_levels[[gate]])) return("extreme_only")
  "sensitivity_recoverable"
}

heat <- CJ(blind_window_id = sort(unique(prim_rows$blind_window_id)), gate = GATES, sorted = FALSE)
heat[, status := mapply(cell_status, blind_window_id, gate)]
heat <- merge(heat, prox[, .(blind_window_id, proximity = conclusion)], by = "blind_window_id", all.x = TRUE)
# y label carries the proximity-to-L4 verdict
prox_tag <- c("near-threshold sensitivity candidate" = "near-threshold",
              "no robust proportional coupling" = "no robust L4",
              "not close under tested sensitivity grid" = "not close")
heat[, ylab := paste0(blind_window_id, "  [", prox_tag[proximity], "]")]
heat[, gate := factor(gate, levels = GATES,
                      labels = c("retention", "denominator\nstrength", "one-slope\nadequacy",
                                 "plate\nconsistency", "saturation/\nfloor", "Fieller\nstatus"))]
heat[, status := factor(status, levels = c("strict_pass", "sensitivity_recoverable", "extreme_only", "fail_hard"))]
ylev <- heat[, .(o = max(proximity == "near-threshold sensitivity candidate")), by = ylab][order(-o, ylab), ylab]
heat[, ylab := factor(ylab, levels = rev(ylev))]
status_fill <- c(strict_pass = "#1B7837", sensitivity_recoverable = "#A6DBA0",
                 extreme_only = "#7B3294", fail_hard = "#C2A5CF")
status_lab <- c(strict_pass = "pass\n(strict)", sensitivity_recoverable = "pass\n(relax)",
                extreme_only = "extreme\nonly", fail_hard = "fail")

p3 <- ggplot(heat, aes(gate, ylab, fill = status)) +
  geom_tile(colour = "white", linewidth = 1.1) +
  geom_text(aes(label = status_lab[as.character(status)]), size = 3.0, colour = "grey10", lineheight = 0.9) +
  scale_fill_manual(values = status_fill, name = "Gate status",
                    labels = c(strict_pass = "passes strict", sensitivity_recoverable = "passes only under reasonable relaxation",
                               extreme_only = "passes only under extreme relaxation", fail_hard = "fails (structural / co-blocked)"),
                    drop = FALSE) +
  labs(title = "QC gate sensitivity by named window",
       subtitle = wrap_txt("Rows = windows (with proximity-to-Level-4 verdict). Columns = strict gates. No window passes all gates at strict thresholds.", 116),
       x = NULL, y = NULL, caption = QC_CAP) +
  theme_sens() +
  theme(panel.grid = element_blank(), axis.text.x = element_text(size = 9.5, lineheight = 0.9),
        plot.subtitle = element_text(size = 9.5, colour = "grey30"), legend.position = "right")
save_dual(p3, file.path(FIGD, "fig_QC_gate_sensitivity_heatmap"), width = 11.6, height = 6.2)

cat("s03: wrote 3 blinded figures (SVG + PNG) to", FIGD, "\n")
cat("  - fig_local_slope_space_sensitivity\n  - fig_heterogeneity_transition\n  - fig_QC_gate_sensitivity_heatmap\n")

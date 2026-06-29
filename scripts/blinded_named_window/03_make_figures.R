#!/usr/bin/env Rscript
# 03_make_figures.R — presentation figures for the BLINDED NAMED-WINDOW deliverable.
# Reads ONLY the finalized public outputs (all blinded). Writes PNG+PDF to results/.../figures/.
# Primary:   fig_ATeam_vs_morphology_local_slopes  (A-slope vs M-slope, one point per window)
# Secondary: fig_compound_window_conclusion_heatmap (one row per window x conclusion metrics)
# Captions state: descriptive replicated dose-response co-response; NOT causal mediation/direction;
#   "Level 5 not assignable" = the DESIGN cannot establish mediation (reading B), not "no mediation found".
# FIREWALL: blinded IDs only; deny_scan the label tables; never read the key; never write results/blinded/.

args0 <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)[1]
script_dir <- if (!is.na(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)) else getwd()
source(file.path(script_dir, "_config.R"))
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
set.seed(SEED); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

# ---- load finalized blinded outputs ----
ac  <- fread(file.path(PUB, "all_compound_conclusions.csv"))
f09 <- fread(file.path(PUB, "09_local_slope_ratios_by_endpoint_family.csv"))
sav <- fread(file.path(PUB, "single_cell_added_value_conclusions.csv"))
ll  <- f09[endpoint_family == "level_to_level" & A_endpoint == "A_level_median" & M_endpoint == "M_level_median",
           .(analysis_id, bA, bM, se_bA, se_bM, ratio_reportable)]
named <- ac[included_in_named_window_inventory == TRUE]
dt <- merge(ll, named[, .(analysis_id, blind_window_id, blind_compound_id, highest_allowed_conclusion,
                          slopes_same_or_opposite_sign, evidence_level_0_to_4, slope_ratio_reportable)],
            by = "analysis_id")

# ---- conclusion class (the requested 4-class palette; simple_association/QC-capped -> 4th class) ----
CLASS_LEVELS <- c("proportional_local_coupling", "coordinated_co_response",
                  "single_endpoint_response", "indeterminate_or_QC_fragile")
CLASS_COLS <- c(proportional_local_coupling = "#1b7837", coordinated_co_response = "#2c7fb8",
                single_endpoint_response = "#d95f02", indeterminate_or_QC_fragile = "#9e9e9e")
to_class <- function(hac) data.table::fcase(
  hac == "proportional_local_coupling", "proportional_local_coupling",
  hac %in% c("coordinated_dose_associated_co_response", "opposite_direction_dose_associated_co_response"),
    "coordinated_co_response",
  hac == "single_endpoint_response", "single_endpoint_response",
  default = "indeterminate_or_QC_fragile")
dt[, conclusion_class := factor(to_class(highest_allowed_conclusion), levels = CLASS_LEVELS)]
dt[, sign_class := factor(fifelse(is.na(slopes_same_or_opposite_sign) | slopes_same_or_opposite_sign == "",
                                  "ambiguous/NA", slopes_same_or_opposite_sign),
                          levels = c("opposite", "same", "ambiguous/NA"))]
dt[, fill_class := factor(fifelse(slope_ratio_reportable, as.character(conclusion_class), NA_character_),
                          levels = CLASS_LEVELS)]

# ---- Compound_021 frozen carry-forward (original-gate, narrow window) read from FROZEN bundle (read-only) ----
cf <- tryCatch({
  fz <- fread(file.path(ROOT, "results/blinded/08_slope_ratio_estimates.csv"))
  r <- fz[blind_compound_id == "Compound_021" & solvent_regime == "SolventRegime_02"][1]
  if (nrow(r)) data.table(bM = r$bM, bA = r$bA, lab = "Compound_021 (frozen CF, original gate)") else NULL
}, error = function(e) NULL)

deny_scan_named(dt[, .(blind_window_id, blind_compound_id, conclusion_class, sign_class)], "fig slopes labels")

CAP <- paste(
  "This plot summarizes descriptive replicated dose-response co-response. It does not establish causal mediation or direction.",
  "(Well-level slopes; cells are not treatment replicates.)",
  "'Level 5 (causal mediation/direction) not assignable' = this cross-sectional dose-response DESIGN cannot",
  "establish mediation (it is NOT a claim that 'no mediation was found'). Blinded IDs; frozen dataset reused read-only.",
  sep = "\n")

p <- ggplot(dt, aes(x = bM, y = bA)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey65") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey65") +
  geom_errorbar(aes(ymin = bA - se_bA, ymax = bA + se_bA), width = 0, colour = "grey75", alpha = 0.7) +
  geom_errorbarh(aes(xmin = bM - se_bM, xmax = bM + se_bM), height = 0, colour = "grey75", alpha = 0.7) +
  geom_point(aes(shape = sign_class, colour = conclusion_class, fill = fill_class), size = 4.2, stroke = 1.2) +
  ggrepel::geom_text_repel(aes(label = blind_window_id), size = 3, colour = "grey20",
                           min.segment.length = 0, max.overlaps = 20, seed = SEED) +
  { if (!is.null(cf)) geom_point(data = cf, aes(x = bM, y = bA), shape = 23, size = 4.6,
                                 fill = "grey85", colour = "grey25", inherit.aes = FALSE) } +
  { if (!is.null(cf)) ggrepel::geom_text_repel(data = cf, aes(x = bM, y = bA, label = lab), size = 2.8,
                                 colour = "grey30", inherit.aes = FALSE, seed = SEED, nudge_y = 0.05) } +
  scale_colour_manual(values = CLASS_COLS, drop = FALSE, name = "Highest allowed conclusion",
                      labels = function(x) gsub("_", " ", x)) +
  scale_fill_manual(values = CLASS_COLS, na.value = "white", drop = FALSE, guide = "none") +
  scale_shape_manual(values = c(opposite = 21, same = 24, `ambiguous/NA` = 22), drop = FALSE,
                     name = "Slope signs (A vs M)") +
  labs(x = "Local morphology (M) dose-response slope  (bM)",
       y = "Local ATeam (A) dose-response slope  (bA)",
       title = "ATeam vs morphology local dose-response slopes",
       subtitle = paste("One point per requested blinded window. Open symbols = slope ratio WITHHELD (none reportable here);",
                        "a filled symbol would mark a reportable ratio.\nGrey diamond = Compound_021 frozen carry-forward (reference).", sep = " "),
       caption = CAP) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), plot.caption = element_text(hjust = 0, size = 8, colour = "grey25"),
        plot.subtitle = element_text(size = 8.5, colour = "grey30"), legend.position = "right")

ggsave(file.path(FIG, "fig_ATeam_vs_morphology_local_slopes.png"), p, width = 10, height = 7, dpi = 200, type = "cairo")
ggsave(file.path(FIG, "fig_ATeam_vs_morphology_local_slopes.pdf"), p, width = 10, height = 7, device = cairo_pdf)
cat("wrote fig_ATeam_vs_morphology_local_slopes.{png,pdf}\n")

# ============================ secondary: conclusion heatmap ============================
het_flag <- function(x) grepl("heterogeneity", x, ignore.case = TRUE)
short_hac <- function(x) data.table::fcase(
  x == "coordinated_dose_associated_co_response", "coordinated\nco-response",
  x == "opposite_direction_dose_associated_co_response", "opposite-dir\nco-response",
  x == "proportional_local_coupling", "proportional\ncoupling",
  x == "simple_association", "simple\nassociation",
  x == "single_endpoint_response", "single-endpoint",
  x == "not_interpretable_due_to_QC", "QC-indeterminate",
  default = gsub("_", " ", x))
hm <- named[order(blind_window_id)]
hm <- merge(hm, sav[, .(analysis_id, single_cell_added_value_class)], by = "analysis_id", all.x = TRUE, suffixes = c("", "_sav"))
cells <- rbindlist(lapply(seq_len(nrow(hm)), function(i) {
  r <- hm[i]
  m_resp <- isTRUE(r$M_response_detected); a_resp <- isTRUE(r$A_response_detected)
  het    <- het_flag(r$single_cell_added_value_class)
  wnone  <- grepl("no_within", r$within_well_correlation_summary)
  rep_ok <- isTRUE(r$slope_ratio_reportable)
  data.table(
    window   = as.character(r$blind_window_id),
    compound = as.character(r$blind_compound_id),
    metric = c("Morphology\nresponse", "ATeam\nresponse", "Heterogeneity\n@transition",
               "Within-well\nA-M coupling", "Slope-ratio\nreportable", "Highest allowed\nconclusion"),
    label  = c(ifelse(m_resp, "yes", "no"), ifelse(a_resp, "yes", "no"), ifelse(het, "yes", "no"),
               ifelse(wnone, "~0", "present"), ifelse(rep_ok, "yes", "no"),
               short_hac(as.character(r$highest_allowed_conclusion))),
    tone   = c(ifelse(m_resp, "pos", "neg"), ifelse(a_resp, "pos", "neg"), ifelse(het, "pos", "neg"),
               ifelse(wnone, "neg", "pos"), ifelse(rep_ok, "pos", "neg"), "concl"))
}))
metric_levels <- c("Morphology\nresponse", "ATeam\nresponse", "Heterogeneity\n@transition",
                   "Within-well\nA-M coupling", "Slope-ratio\nreportable", "Highest allowed\nconclusion")
cells[, metric := factor(metric, levels = metric_levels)]
cells[, row := factor(sprintf("%s | %s", window, compound))]
cells[, row := factor(row, levels = rev(sort(levels(row))))]
TONE_COLS <- c(pos = "#a6dba0", neg = "#f0f0f0", concl = "#cfe3f2")
deny_scan_named(cells[, .(window, compound, metric, label, tone)], "fig heatmap labels")

ph <- ggplot(cells, aes(x = metric, y = row, fill = tone)) +
  geom_tile(colour = "white", linewidth = 1.1) +
  geom_text(aes(label = label), size = 2.7, colour = "grey15") +
  scale_fill_manual(values = TONE_COLS, guide = "none") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Per-window conclusion matrix (blinded named windows)",
       caption = CAP) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0, face = "bold", size = 9),
        axis.text.y = element_text(size = 9),
        plot.title = element_text(face = "bold"), panel.grid = element_blank(),
        plot.margin = margin(10, 16, 10, 10),
        plot.caption = element_text(hjust = 0, size = 8, colour = "grey25"))
ggsave(file.path(FIG, "fig_compound_window_conclusion_heatmap.png"), ph, width = 11, height = 6.5, dpi = 200, type = "cairo")
ggsave(file.path(FIG, "fig_compound_window_conclusion_heatmap.pdf"), ph, width = 11, height = 6.5, device = cairo_pdf)
cat("wrote fig_compound_window_conclusion_heatmap.{png,pdf}\n")

# ============================ Figure 1: slope-space (x = bA ATeam, y = bM morphology) ============================
CAP1 <- "Blinded named-window slope-space summary. This plot summarizes descriptive replicated dose-response co-movement between ATeam reporter signal and morphology. It does not establish causal mediation or direction."
wrap <- function(s, w = 96) paste(strwrap(s, width = w), collapse = "\n")
l3 <- dt[evidence_level_0_to_4 == 3, blind_window_id]
p1 <- ggplot(dt, aes(x = bA, y = bM)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey65") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey65") +
  geom_errorbar(aes(ymin = bM - se_bM, ymax = bM + se_bM), width = 0, colour = "grey75", alpha = 0.7) +
  geom_errorbarh(aes(xmin = bA - se_bA, xmax = bA + se_bA), height = 0, colour = "grey75", alpha = 0.7) +
  geom_point(aes(shape = sign_class, colour = conclusion_class, fill = fill_class), size = 4.2, stroke = 1.2) +
  ggrepel::geom_text_repel(data = dt[blind_window_id %in% l3], aes(label = blind_window_id), size = 3.3,
                           fontface = "bold", colour = "grey15", min.segment.length = 0, seed = SEED) +
  { if (!is.null(cf)) geom_point(data = cf, aes(x = bA, y = bM), shape = 23, size = 4.6, fill = "grey85", colour = "grey25", inherit.aes = FALSE) } +
  { if (!is.null(cf)) ggrepel::geom_text_repel(data = cf, aes(x = bA, y = bM, label = lab), size = 2.8, colour = "grey30", inherit.aes = FALSE, seed = SEED, nudge_y = -0.03) } +
  scale_colour_manual(values = CLASS_COLS, drop = FALSE, name = "Highest allowed conclusion", labels = function(x) gsub("_", " ", x)) +
  scale_fill_manual(values = CLASS_COLS, na.value = "white", drop = FALSE, guide = "none") +
  scale_shape_manual(values = c(opposite = 21, same = 24, `ambiguous/NA` = 22), drop = FALSE, name = "Slope signs (A vs M)") +
  labs(x = "Local ATeam reporter dose-response slope  (bA)", y = "Local morphology dose-response slope  (bM)",
       title = "Blinded named-window slope-space (ATeam bA vs morphology bM)",
       subtitle = wrap("One point per requested blinded window; the two Level-3 windows are labelled. Open = slope ratio WITHHELD; filled = reportable (none here). Grey diamond = Compound_021 frozen carry-forward (not counted in the 10).", 92),
       caption = wrap(CAP1, 100)) +
  theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold"),
       plot.caption = element_text(hjust = 0, size = 8, colour = "grey25"), plot.subtitle = element_text(size = 8.2, colour = "grey30"))
ggsave(file.path(FIG, "fig_named_window_ATeam_x_morphology_y_slope_space.png"), p1, width = 10, height = 7, dpi = 200, type = "cairo")
ggsave(file.path(FIG, "fig_named_window_ATeam_x_morphology_y_slope_space.pdf"), p1, width = 10, height = 7, device = cairo_pdf)
cat("wrote fig_named_window_ATeam_x_morphology_y_slope_space.{png,pdf}\n")

# ============================ Figure 2: Level-3 dose-response curves by plate ============================
w04 <- fread(file.path(PUB, "04_well_distribution_summaries.csv"))
d2 <- w04[analysis_id %in% c("NW002", "NW003"),
          .(window = sprintf("%s | %s", window_label_blinded, blind_compound_id),
            plate_id, dose_uM, ATeam = A_level_median, Morphology = M_level_median)]
d2 <- melt(d2, id.vars = c("window", "plate_id", "dose_uM"), variable.name = "endpoint", value.name = "well_median")
d2[, endpoint := factor(endpoint, levels = c("ATeam", "Morphology"),
     labels = c("ATeam reporter (A_level median)", "Morphology (M_level median)"))]
deny_scan_named(d2[, .(window, plate_id)], "fig L3 dose-response labels")
CAP2 <- "These windows show coordinated dose-associated co-response, not proportional local coupling, because Level 4 gates were not met."
p2 <- ggplot(d2, aes(x = dose_uM, y = well_median, colour = plate_id)) +
  geom_line(aes(group = plate_id), alpha = 0.7) + geom_point(size = 2.6) +
  facet_grid(endpoint ~ window, scales = "free_y", switch = "y") +
  scale_x_log10() + scale_colour_brewer(palette = "Dark2", name = "Plate") +
  labs(x = "Dose (uM, log scale)", y = NULL, title = "Level-3 windows: replicated dose-response by plate",
       subtitle = "Points = wells; lines = plates. Raw well-median endpoint values; panels have independent y-scales.",
       caption = wrap(CAP2, 96)) +
  theme_bw(base_size = 11) + theme(plot.title = element_text(face = "bold"), strip.placement = "outside",
       plot.caption = element_text(hjust = 0, size = 8.5, colour = "grey25"), plot.subtitle = element_text(size = 8.5, colour = "grey30"))
ggsave(file.path(FIG, "fig_Level3_windows_dose_response_by_plate.png"), p2, width = 9, height = 6.5, dpi = 200, type = "cairo")
ggsave(file.path(FIG, "fig_Level3_windows_dose_response_by_plate.pdf"), p2, width = 9, height = 6.5, device = cairo_pdf)
cat("wrote fig_Level3_windows_dose_response_by_plate.{png,pdf}\n")

# ============================ Figure 3: single-cell heterogeneity value-add ============================
het_wins <- ac[included_in_named_window_inventory == TRUE & grepl("heterogeneity", single_cell_added_value_class), analysis_id]
d3 <- w04[analysis_id %in% het_wins,
          .(window = sprintf("%s | %s", window_label_blinded, blind_compound_id), plate_id, dose_uM,
            `ATeam spread (q90-q10)` = A_level_q90_minus_q10, `Morphology spread (q90-q10)` = M_level_q90_minus_q10)]
d3 <- melt(d3, id.vars = c("window", "plate_id", "dose_uM"), variable.name = "spread", value.name = "value")
deny_scan_named(d3[, .(window, plate_id)], "fig heterogeneity labels")
CAP3 <- "Single-cell data add value by revealing dose-modulated distributional heterogeneity. This is distinct from within-well cell-by-cell A-M coupling and does not identify causal mediation."
p3 <- ggplot(d3, aes(x = dose_uM, y = value, colour = plate_id)) +
  geom_line(aes(group = plate_id), alpha = 0.7) + geom_point(size = 2.4) +
  facet_grid(spread ~ window, scales = "free_y", switch = "y") +
  scale_x_log10() + scale_colour_brewer(palette = "Dark2", name = "Plate") +
  labs(x = "Dose (uM, log scale)", y = "Cell-to-cell spread (q90 - q10), per well",
       title = "Single-cell heterogeneity by dose and plate (heterogeneity-reveals-transition windows)",
       subtitle = wrap("Each point = one well's cell-to-cell spread; lines = plates. Cells are NOT pooled as treatment replicates.", 100),
       caption = wrap(CAP3, 100)) +
  theme_bw(base_size = 11) + theme(plot.title = element_text(face = "bold"), strip.placement = "outside",
       plot.caption = element_text(hjust = 0, size = 8.5, colour = "grey25"), plot.subtitle = element_text(size = 8.5, colour = "grey30"))
ggsave(file.path(FIG, "fig_single_cell_heterogeneity_value_add.png"), p3, width = 10, height = 6.5, dpi = 200, type = "cairo")
ggsave(file.path(FIG, "fig_single_cell_heterogeneity_value_add.pdf"), p3, width = 10, height = 6.5, device = cairo_pdf)
cat("wrote fig_single_cell_heterogeneity_value_add.{png,pdf}\n")

# ============================ Figure 4 (optional): QC retention + withhold-reason matrix ============================
g09 <- f09[endpoint_family == "level_to_level" & A_endpoint == "A_level_median" & M_endpoint == "M_level_median",
           .(analysis_id, denominator_gate_pass, one_slope_adequacy, retention_qc, fieller_type, ratio_reportable)]
g09 <- merge(g09, ac[included_in_named_window_inventory == TRUE, .(analysis_id, blind_window_id, blind_compound_id, multi_regime_flag)], by = "analysis_id")
GATE_LEVELS <- c("Retention\nQC", "One-slope\nadequacy", "Denominator\nstrength", "Fieller\nbounded", "Multi-regime\nOK", "Ratio\nreportable")
qc <- rbindlist(lapply(seq_len(nrow(g09)), function(i) { r <- g09[i]
  data.table(row = sprintf("%s | %s", r$blind_window_id, r$blind_compound_id), gate = GATE_LEVELS,
    pass = c(isTRUE(r$retention_qc), isTRUE(r$one_slope_adequacy), isTRUE(r$denominator_gate_pass),
             r$fieller_type == "bounded", !isTRUE(r$multi_regime_flag), isTRUE(r$ratio_reportable))) }))
qc[, gate := factor(gate, levels = GATE_LEVELS)]
qc[, row := factor(row, levels = rev(sort(unique(row))))]
qc[, status := ifelse(pass, "pass", "fail")]
deny_scan_named(qc[, .(row, gate, status)], "fig QC matrix labels")
p4 <- ggplot(qc, aes(x = gate, y = row, fill = status)) +
  geom_tile(colour = "white", linewidth = 1.1) +
  geom_text(aes(label = status), size = 2.8, colour = "grey15") +
  scale_fill_manual(values = c(pass = "#a6dba0", fail = "#f4a3a3"), name = "Gate") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Why no named window reaches Level 4: QC gate matrix",
       caption = wrap("Every gate must pass for a reportable slope ratio; 'Ratio reportable' is FALSE for every named window. A window is Level 4 only if every gate passes - none does here (stricter named-window gates).", 120)) +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0, face = "bold", size = 8.3),
       plot.title = element_text(face = "bold"), panel.grid = element_blank(), plot.margin = margin(12, 16, 10, 10),
       plot.caption = element_text(hjust = 0, size = 8.5, colour = "grey25"))
ggsave(file.path(FIG, "fig_named_window_QC_retention_and_withhold_reasons.png"), p4, width = 10, height = 6.5, dpi = 200, type = "cairo")
ggsave(file.path(FIG, "fig_named_window_QC_retention_and_withhold_reasons.pdf"), p4, width = 10, height = 6.5, device = cairo_pdf)
cat("wrote fig_named_window_QC_retention_and_withhold_reasons.{png,pdf}\n")

# ---- companion captions file (full text) ----
cap_md <- c(
  "# Figure captions — blinded named-window deliverable",
  "",
  "## fig_ATeam_vs_morphology_local_slopes",
  "",
  "One point per requested blinded named window. x-axis = local morphology (M) dose-response slope (bM); y-axis = local ATeam (A) dose-response slope (bA), both from the well-level `level_to_level` fit (A_level_median vs M_level_median). Error bars are +/-1 SE. Point colour = highest allowed conclusion class; point shape = whether the A and M slopes have the same or opposite mathematical sign; open symbols = the local slope ratio is WITHHELD by the QC gates (no window is reportable in this analysis once multi-regime and retention gates are enforced; a filled symbol would mark a reportable ratio). The grey diamond is the Compound_021 frozen carry-forward (original-gate, narrow window) shown for reference only.",
  "",
  "Colour classes follow the requested palette (`proportional_local_coupling`, `coordinated_co_response`, `single_endpoint_response`, `indeterminate_or_QC_fragile`). In this deliverable only two classes are populated: two windows are `coordinated_co_response` (Level 3, ratio withheld) and the remaining eight fall in `indeterminate_or_QC_fragile` — these are windows capped at Level 2 simple-association, mostly by failed retention QC. No window reached `proportional_local_coupling` (Level 4).",
  "",
  "**This plot summarizes descriptive replicated dose-response co-response. It does not establish causal mediation or direction.** Wells/plates are the experimental units; single cells contribute within-well distribution summaries only.",
  "",
  "**\"Level 5 (causal mediation / direction) is not assignable in this dataset\"** means: the *kind* of data collected — a replicated cross-sectional dose-response screen — is **not suitable for establishing causal mediation or direction** (reading **B**). It does **not** mean that no causal mediation was found (reading A). The data neither establishes nor refutes mediation; the highest supported conclusion is descriptive co-response (and, only where all QC gates pass, approximately proportional local coupling - a level that NO named window in this deliverable reaches).",
  "",
  "## fig_compound_window_conclusion_heatmap",
  "",
  "One row per requested blinded window; columns = morphology response, ATeam response, heterogeneity-at-transition, within-well A-M coupling, slope-ratio reportability, and highest allowed conclusion. Same interpretation caveats as above: descriptive co-response only; Level 5 (causal mediation/direction) is not assignable because the dataset design cannot identify it, not because mediation was tested and found absent.",
  "",
  "## fig_named_window_ATeam_x_morphology_y_slope_space",
  "",
  "Slope-space analogue with **x = local ATeam reporter slope (bA), y = local morphology slope (bM)**. One point per requested blinded named window; Compound_021 (grey diamond) is a direct-question frozen carry-forward shown for reference only and is NOT counted in the 10-window denominator. Colour = highest allowed conclusion; shape = same vs opposite mathematical slope sign; open symbol = slope ratio withheld, filled = reportable (none reportable here). The two Level-3 windows are labelled.",
  "",
  "Caption: \"Blinded named-window slope-space summary. This plot summarizes descriptive replicated dose-response co-movement between ATeam reporter signal and morphology. It does not establish causal mediation or direction.\"",
  "",
  "## fig_Level3_windows_dose_response_by_plate",
  "",
  "The two Level-3 windows only. Rows = endpoint (ATeam reporter A_level median; morphology M_level median); columns = blinded window/compound. x = dose (log scale); points = wells; lines = plates. Raw well-median endpoint values are shown (panels have independent y-scales).",
  "",
  "Caption: \"These windows show coordinated dose-associated co-response, not proportional local coupling, because Level 4 gates were not met.\"",
  "",
  "## fig_single_cell_heterogeneity_value_add",
  "",
  "Windows whose `single_cell_added_value_class` indicates heterogeneity-reveals-transition. Cell-to-cell heterogeneity (per-well q90-q10 spread of A_level and of M_level) by dose and plate; points are plate-specific wells; cells are NOT pooled as treatment replicates.",
  "",
  "Caption: \"Single-cell data add value by revealing dose-modulated distributional heterogeneity. This is distinct from within-well cell-by-cell A-M coupling and does not identify causal mediation.\"",
  "",
  "## fig_named_window_QC_retention_and_withhold_reasons",
  "",
  "Rows = requested blinded windows; columns = retention QC, one-slope adequacy, denominator strength, Fieller bounded, multi-regime OK, ratio reportable. Each cell marks pass/fail (green = pass, red = fail). Explains why no named window reaches Level 4 proportional coupling under the stricter named-window gates: 'Ratio reportable' is FALSE for every window because at least one upstream gate fails.")
writeLines(cap_md, file.path(FIG, "FIGURE_CAPTIONS.md"))
cat("wrote FIGURE_CAPTIONS.md\n== figures complete ==\n")

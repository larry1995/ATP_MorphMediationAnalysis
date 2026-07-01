#!/usr/bin/env Rscript
# v2_05_figures.R
# All v2 clean-cells figures (PNG 300dpi + SVG via svglite). Blinded, no causal /
# ATP-production-depletion wording, left-aligned captions, readable typography.
# Also writes the vehicle-standardized effect-space CSVs used by figS03.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_feature_config_v2_clean_cells.R"))
source(file.path(sd, "_v2_common.R"))
set.seed(SEED)

ws_all      <- readRDS(file.path(PUB, "well_summary_v2_clean_cells.rds")); setDT(ws_all)
concl       <- fread(file.path(PUB, "all_compound_conclusions_v2.csv"))
setnames(concl, "blind_window_id", "window_label_blinded")   # align with ratios/het/within column name
ratios      <- fread(file.path(PUB, "local_slope_ratios_by_endpoint_family_v2.csv"))
het         <- fread(file.path(PUB, "heterogeneity_transition_v2_winsor_variance.csv"))
wcv         <- fread(file.path(PUB, "within_cell_variance_extension_v2.csv"))
within      <- fread(file.path(PUB, "within_well_single_cell_coupling_v2.csv"))

BASE <- theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 13),
        plot.caption = element_text(hjust = 0, size = 9, colour = "grey30"),
        legend.position = "right", panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92"))
CAP_NC <- "Descriptive blinded co-response; not causal mediation.\nATeam reporter-signal sign is a mathematical property only."
ok <- c(); bad <- c()
save_fig <- function(p, name, w = 9, h = 6) {
  tryCatch({
    ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
    ggsave(file.path(FIG, paste0(name, ".svg")), p, width = w, height = h, device = svglite::svglite, bg = "white")
    ok <<- c(ok, name)
  }, error = function(e) { bad <<- c(bad, sprintf("%s: %s", name, conditionMessage(e))) })
}
try_fig <- function(name, expr) tryCatch(expr, error = function(e) { bad <<- c(bad, sprintf("%s: %s", name, conditionMessage(e))) })

# window subsets
win_wells <- list()
for (i in seq_len(nrow(WINDOWS))) {
  w <- WINDOWS[i]; cm <- ws_all[blind_compound_id == w$blind_compound_id & eligible_for_dose_axis == TRUE & is.finite(dose_uM)]
  used <- select_doses(sort(unique(cm$dose_uM)), w$selector, w$dose_min, w$dose_max); sub <- cm[dose_uM %in% used]
  if (nrow(sub)) { sub[, `:=`(analysis_id = w$analysis_id, window_label_blinded = w$window_label_blinded, regime_tag = w$regime_tag)]; win_wells[[i]] <- sub }
}
assignments <- rbindlist(win_wells, fill = TRUE)

# =========================================================================
# vehicle-standardized effect space (per plate, vs main vehicle control)
# =========================================================================
veh <- ws_all[analysis_role == "main_vehicle_control", .(
  A_ref = mean(A_level_well_winsor_mean, na.rm = TRUE), A_sd = sd(A_level_well_winsor_mean, na.rm = TRUE),
  M_ref = mean(M_ecc_level_well_winsor_mean, na.rm = TRUE), M_sd = sd(M_ecc_level_well_winsor_mean, na.rm = TRUE),
  E_ref = mean(M_thickness_entropy_level_well_winsor_mean, na.rm = TRUE), E_sd = sd(M_thickness_entropy_level_well_winsor_mean, na.rm = TRUE),
  Acc_ref = mean(A_level_cell_to_cell_variance, na.rm = TRUE), Acc_sd = sd(A_level_cell_to_cell_variance, na.rm = TRUE),
  Mcc_ref = mean(M_ecc_level_cell_to_cell_variance, na.rm = TRUE), Mcc_sd = sd(M_ecc_level_cell_to_cell_variance, na.rm = TRUE),
  Ecc_ref = mean(M_thickness_entropy_level_cell_to_cell_variance, na.rm = TRUE), Ecc_sd = sd(M_thickness_entropy_level_cell_to_cell_variance, na.rm = TRUE),
  Awc_ref = mean(A_within_cell_variance_well_winsor_mean, na.rm = TRUE), Awc_sd = sd(A_within_cell_variance_well_winsor_mean, na.rm = TRUE),
  Mwc_ref = mean(M_ecc_within_cell_variance_well_winsor_mean, na.rm = TRUE), Mwc_sd = sd(M_ecc_within_cell_variance_well_winsor_mean, na.rm = TRUE)
), by = plate_id]
es <- merge(assignments, veh, by = "plate_id")
z <- function(x, r, s) (x - r) / s
eff_level <- es[, .(analysis_id, window_label_blinded, blind_compound_id, dose_uM, plate_id, retention,
  std_A_level = z(A_level_well_winsor_mean, A_ref, A_sd),
  std_M_ecc_level = z(M_ecc_level_well_winsor_mean, M_ref, M_sd),
  std_entropy_level = z(M_thickness_entropy_level_well_winsor_mean, E_ref, E_sd))]
eff_cc <- es[, .(analysis_id, window_label_blinded, blind_compound_id, dose_uM, plate_id, retention,
  std_A_cell_to_cell = z(A_level_cell_to_cell_variance, Acc_ref, Acc_sd),
  std_M_ecc_cell_to_cell = z(M_ecc_level_cell_to_cell_variance, Mcc_ref, Mcc_sd),
  std_entropy_cell_to_cell = z(M_thickness_entropy_level_cell_to_cell_variance, Ecc_ref, Ecc_sd))]
eff_wc <- es[, .(analysis_id, window_label_blinded, blind_compound_id, dose_uM, plate_id, retention,
  std_A_within_cell = z(A_within_cell_variance_well_winsor_mean, Awc_ref, Awc_sd),
  std_M_ecc_within_cell = z(M_ecc_within_cell_variance_well_winsor_mean, Mwc_ref, Mwc_sd))]
safe_fwrite_v2(eff_level, file.path(PUB, "effect_space_level_vs_vehicle_standardized_v2.csv"))
safe_fwrite_v2(eff_cc,    file.path(PUB, "effect_space_cell_to_cell_spread_vs_vehicle_standardized_v2.csv"))
safe_fwrite_v2(eff_wc,    file.path(PUB, "effect_space_within_cell_spread_vs_vehicle_standardized_v2.csv"))

# =========================================================================
# fig01 conclusion heatmap
# =========================================================================
try_fig("fig01", {
  h <- melt(concl[, .(window_label_blinded, blind_compound_id,
                      `A response` = as.integer(A_response_detected), `M response` = as.integer(M_response_detected),
                      `co-move` = as.integer(dose_response_co_movement),
                      `ratio reportable` = as.integer(slope_ratio_reportable),
                      `evidence level` = evidence_level_0_to_4)],
            id.vars = c("window_label_blinded", "blind_compound_id"), variable.name = "metric", value.name = "val")
  h[, lab := ifelse(metric == "evidence level", as.character(val), ifelse(val > 0, "yes", "no"))]
  p <- ggplot(h, aes(metric, window_label_blinded, fill = val)) +
    geom_tile(colour = "white") + geom_text(aes(label = lab), size = 3.2) +
    scale_fill_gradient(low = "grey93", high = "#2c7fb8", guide = "none") +
    labs(title = "v2 clean-cells: named-window conclusion matrix", x = NULL, y = "Blinded window",
         subtitle = "A = ATeam reporter (Winsor mean); M = eccentricity (Winsor mean)", caption = CAP_NC) + BASE
  save_fig(p, "fig01_conclusion_heatmap_v2_clean_cells", 9.5, 6)
})

# =========================================================================
# fig02 / fig02b slope-space (A slope vs M slope)
# =========================================================================
slope_space <- function(fam, title, name, ylab) {
  d <- ratios[endpoint_family == fam & is.finite(bA) & is.finite(bM)]
  if (!nrow(d)) return(invisible())
  d <- merge(d, concl[, .(window_label_blinded, evidence_level_0_to_4, slopes_same_or_opposite_sign)], by = "window_label_blinded", all.x = TRUE)
  p <- ggplot(d, aes(bA, bM)) +
    geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
    geom_point(aes(colour = factor(evidence_level_0_to_4), shape = slopes_same_or_opposite_sign,
                   alpha = ratio_reportable), size = 3.6) +
    ggrepel::geom_text_repel(aes(label = window_label_blinded), size = 3, max.overlaps = 20, seed = SEED) +
    scale_alpha_manual(values = c("FALSE" = 0.55, "TRUE" = 1), name = "ratio reportable") +
    scale_colour_brewer(palette = "Set1", name = "evidence level") +
    labs(title = title, x = "ATeam (A) local dose-response slope  b_A", y = ylab, caption = CAP_NC) + BASE
  save_fig(p, name, 8.5, 6)
}
if (requireNamespace("ggrepel", quietly = TRUE)) {
  try_fig("fig02", slope_space("A_winsor_mean_to_M_ecc_winsor_mean",
    "v2 slope-space: ATeam x eccentricity (Winsorized mean level)",
    "fig02_ATeam_x_morphology_slope_space_v2_winsorized_mean", "Eccentricity (M) local dose-response slope  b_M"))
  try_fig("fig02b", slope_space("A_winsor_mean_to_thickness_entropy_winsor_mean",
    "v2 slope-space: ATeam x intramitochondrial-thickness entropy (Winsorized mean)",
    "fig02b_ATeam_x_entropy_slope_space_v2", "Thickness-entropy (M) local dose-response slope  b_M"))
} else bad <- c(bad, "fig02/fig02b: ggrepel not available")

# =========================================================================
# fig03 / fig03b dose curves by plate (Level-3 windows; + entropy)
# =========================================================================
L3 <- concl[evidence_level_0_to_4 == 3L, window_label_blinded]
dose_curve <- function(cols, labels, title, name) {
  d <- assignments[window_label_blinded %in% L3]
  if (!nrow(d)) { d <- assignments[window_label_blinded %in% concl[evidence_level_0_to_4 >= 2L, window_label_blinded]] }
  m <- melt(d, id.vars = c("window_label_blinded", "dose_uM", "plate_id"), measure.vars = cols, variable.name = "endpoint", value.name = "val")
  m[, endpoint := factor(endpoint, levels = cols, labels = labels)]
  p <- ggplot(m, aes(dose_uM, val, colour = plate_id)) +
    geom_point(size = 1.6, alpha = 0.8) + stat_summary(aes(group = plate_id), fun = median, geom = "line") +
    scale_x_log10() + facet_grid(endpoint ~ window_label_blinded, scales = "free_y") +
    labs(title = title, x = "dose (uM, log scale)", y = "well-level value", colour = "plate", caption = CAP_NC) + BASE
  save_fig(p, name, 10, 6)
}
try_fig("fig03", dose_curve(c("A_level_well_winsor_mean", "M_ecc_level_well_winsor_mean"),
  c("ATeam (Winsor mean)", "Eccentricity (Winsor mean)"),
  "v2 Level-3 windows: ATeam and eccentricity dose curves by plate", "fig03_Level3_dose_curves_by_plate_v2"))
try_fig("fig03b", dose_curve(c("A_level_well_winsor_mean", "M_thickness_entropy_level_well_winsor_mean"),
  c("ATeam (Winsor mean)", "Thickness entropy (Winsor mean)"),
  "v2: ATeam and intramitochondrial-thickness entropy dose curves by plate", "fig03b_entropy_dose_curves_by_plate_v2"))

# =========================================================================
# fig04 heterogeneity transition (location + cell-to-cell variance by dose)
# =========================================================================
try_fig("fig04", {
  d <- assignments
  m <- melt(d, id.vars = c("window_label_blinded", "dose_uM"),
            measure.vars = c("A_level_well_winsor_mean", "A_level_cell_to_cell_variance",
                             "M_ecc_level_well_winsor_mean", "M_ecc_level_cell_to_cell_variance"),
            variable.name = "endpoint", value.name = "val")
  m[, kind := ifelse(grepl("cell_to_cell", endpoint), "cell-to-cell variance", "location (Winsor mean)")]
  m[, feat := ifelse(grepl("^A_", endpoint), "ATeam", "Eccentricity")]
  agg <- m[, .(val = median(val, na.rm = TRUE)), by = .(window_label_blinded, dose_uM, kind, feat)]
  p <- ggplot(agg, aes(dose_uM, val, colour = window_label_blinded)) + geom_line(alpha = 0.85) + geom_point(size = 1) +
    scale_x_log10() + facet_grid(feat + kind ~ ., scales = "free_y") +
    labs(title = "v2 heterogeneity transition: location vs cell-to-cell spread by dose",
         x = "dose (uM, log scale)", y = "well median of endpoint", colour = "window", caption = CAP_NC) + BASE +
    theme(legend.position = "bottom", legend.text = element_text(size = 7))
  save_fig(p, "fig04_heterogeneity_transition_v2_winsorized_variance", 9, 8)
})

# fig04b within-cell variance extension
try_fig("fig04b", {
  d <- assignments
  m <- melt(d, id.vars = c("window_label_blinded", "dose_uM"),
            measure.vars = c("A_within_cell_variance_well_winsor_mean", "M_ecc_within_cell_variance_well_winsor_mean"),
            variable.name = "endpoint", value.name = "val")
  m[, feat := ifelse(grepl("^A_", endpoint), "ATeam within-cell variance", "Eccentricity within-cell variance")]
  agg <- m[, .(val = median(val, na.rm = TRUE)), by = .(window_label_blinded, dose_uM, feat)]
  p <- ggplot(agg, aes(dose_uM, val, colour = window_label_blinded)) + geom_line(alpha = 0.85) + geom_point(size = 1) +
    scale_x_log10() + facet_wrap(~ feat, scales = "free_y") +
    labs(title = "v2 within-cell variance extension (spatial variation inside cells)",
         x = "dose (uM, log scale)", y = "well Winsorized mean of per-cell variance", colour = "window", caption = CAP_NC) + BASE +
    theme(legend.position = "bottom", legend.text = element_text(size = 7))
  save_fig(p, "fig04b_within_cell_variance_extension_v2", 9, 6)
})

# =========================================================================
# fig05 within-well Spearman (A-ecc and A-entropy) by dose
# =========================================================================
try_fig("fig05", {
  d <- assignments
  m <- melt(d, id.vars = c("window_label_blinded", "dose_uM"),
            measure.vars = c("AM_ecc_spearman", "AM_entropy_spearman"), variable.name = "pair", value.name = "rho")
  m[, pair := factor(pair, levels = c("AM_ecc_spearman", "AM_entropy_spearman"),
                     labels = c("ATeam vs eccentricity", "ATeam vs thickness entropy"))]
  p <- ggplot(m[is.finite(rho)], aes(factor(dose_uM), rho)) +
    geom_hline(yintercept = 0, colour = "grey70") +
    geom_boxplot(outlier.size = 0.5, fill = "grey95") + facet_wrap(~ pair) +
    labs(title = "v2 within-well single-cell Spearman association by dose",
         subtitle = "Within-well correlation across cells (a benchmark), NOT dose-response coupling",
         x = "dose (uM)", y = "within-well Spearman rho", caption = CAP_NC) + BASE
  save_fig(p, "fig05_within_well_Spearman_association_v2", 9, 5)
})

# =========================================================================
# fig06 QC gate sensitivity heatmap (central family gate status per window)
# =========================================================================
try_fig("fig06", {
  g <- concl[, .(window_label_blinded,
                 `denominator (|tA|>=3.2)` = as.integer(abs(A_slope) >= 0 & grepl("strong", A_response_summary)),
                 `plate consistency` = as.integer(plate_consistency),
                 `one-slope adequacy` = as.integer(one_slope_adequacy),
                 `retention QC` = as.integer(retention_qc),
                 `saturation QC` = as.integer(saturation_qc),
                 `not multi-regime` = as.integer(!multi_regime_flag),
                 `ratio reportable` = as.integer(slope_ratio_reportable))]
  m <- melt(g, id.vars = "window_label_blinded", variable.name = "gate", value.name = "pass")
  p <- ggplot(m, aes(gate, window_label_blinded, fill = factor(pass))) +
    geom_tile(colour = "white") +
    geom_text(aes(label = ifelse(pass > 0, "pass", "fail")), size = 2.9) +
    scale_fill_manual(values = c("0" = "#fdd", "1" = "#cde8cd"), guide = "none") +
    labs(title = "v2 strict-gate status by named window (ratio reportability as an outcome)",
         x = NULL, y = "Blinded window", caption = CAP_NC) + BASE +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_fig(p, "fig06_QC_gate_sensitivity_heatmap_v2", 9, 6)
})

# =========================================================================
# figS03 cross-window effect-space vs DMSO (standardized)
# =========================================================================
try_fig("figS03", {
  a <- eff_level[, .(window_label_blinded, dose_uM, plate_id, retention, std_A = std_A_level,
                     `eccentricity` = std_M_ecc_level, `thickness entropy` = std_entropy_level)]
  m <- melt(a, id.vars = c("window_label_blinded", "dose_uM", "plate_id", "retention", "std_A"),
            variable.name = "endpoint_family", value.name = "std_M")
  p <- ggplot(m[is.finite(std_A) & is.finite(std_M)], aes(std_A, std_M, colour = window_label_blinded, size = retention)) +
    geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") +
    geom_point(alpha = 0.75) + facet_wrap(~ endpoint_family, scales = "free") +
    scale_size(range = c(0.6, 3.2)) +
    labs(title = "v2 cross-window effect-space vs vehicle (standardized)",
         subtitle = "x = standardized ATeam effect vs vehicle; y = standardized morphology / entropy effect vs vehicle; point = plate x dose",
         x = "standardized ATeam effect (vehicle SD units)", y = "standardized morphology / entropy effect",
         colour = "window", size = "retention", caption = CAP_NC) + BASE +
    theme(legend.text = element_text(size = 7))
  save_fig(p, "figS03_cross_window_effect_space_v2", 11, 6)
})

# =========================================================================
# figS01 / figS02 v2 vs v1 comparisons (need v1 frozen files)
# =========================================================================
V1_CONCL <- file.path(V1_PUB, "all_compound_conclusions.csv")
V1_RATIOS <- file.path(V1_PUB, "local_slope_ratios_by_endpoint_family.csv")
if (file.exists(V1_CONCL)) try_fig("figS01", {
  v1 <- fread(V1_CONCL)[included_in_named_window_inventory == TRUE | is.na(included_in_named_window_inventory)]
  v1s <- v1[, .(blind_window_id, v1_level = evidence_level_0_to_4)]
  v2s <- concl[, .(blind_window_id = window_label_blinded, v2_level = evidence_level_0_to_4)]
  cmp <- merge(v1s, v2s, by = "blind_window_id")
  m <- melt(cmp, id.vars = "blind_window_id", variable.name = "profile", value.name = "level")
  m[, profile := ifelse(profile == "v1_level", "v1 (median/MAD)", "v2 (Winsor/variance)")]
  p <- ggplot(m, aes(profile, blind_window_id, fill = factor(level))) +
    geom_tile(colour = "white") + geom_text(aes(label = level), size = 3.4) +
    scale_fill_brewer(palette = "YlGnBu", name = "evidence level") +
    labs(title = "figS01: v2 vs v1 evidence level by named window",
         x = NULL, y = "Blinded window", caption = CAP_NC) + BASE
  save_fig(p, "figS01_v2_vs_v1_result_comparison_heatmap", 7.5, 6)
})
if (file.exists(V1_RATIOS) && requireNamespace("ggrepel", quietly = TRUE)) try_fig("figS02", {
  v1r <- fread(V1_RATIOS)[endpoint_family == "level_to_level" & A_endpoint == "A_level_median"]
  v1r <- v1r[, .(window_label_blinded, bA, bM, profile = "v1 median/MAD")]
  v2c <- ratios[endpoint_family == CENTRAL_FAMILY, .(window_label_blinded, bA, bM, profile = "v2 Winsor mean")]
  v2e <- ratios[endpoint_family == "A_winsor_mean_to_thickness_entropy_winsor_mean", .(window_label_blinded, bA, bM, profile = "v2 entropy")]
  d <- rbindlist(list(v1r, v2c, v2e), fill = TRUE)[is.finite(bA) & is.finite(bM)]
  p <- ggplot(d, aes(bA, bM, colour = profile)) +
    geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") +
    geom_point(size = 3, alpha = 0.85) +
    ggrepel::geom_text_repel(aes(label = window_label_blinded), size = 2.6, max.overlaps = 30, seed = SEED) +
    scale_colour_manual(values = c("v1 median/MAD" = "#7570b3", "v2 Winsor mean" = "#1b9e77", "v2 entropy" = "#d95f02")) +
    labs(title = "figS02: feature-profile sensitivity in ATeam x morphology slope-space",
         x = "ATeam (A) slope  b_A", y = "morphology / entropy (M) slope  b_M", colour = "profile", caption = CAP_NC) + BASE
  save_fig(p, "figS02_v2_feature_profile_sensitivity_slope_space", 9, 6)
})

cat(sprintf("[v2_05] figures OK (%d): %s\n", length(ok), paste(ok, collapse = ", ")))
if (length(bad)) cat(sprintf("[v2_05] figures FAILED/SKIPPED (%d):\n  %s\n", length(bad), paste(bad, collapse = "\n  ")))
cat("[v2_05] DONE\n")

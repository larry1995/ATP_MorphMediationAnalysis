#!/usr/bin/env Rscript
# 11_generate_blinded_figures.R — BLINDED ANALYSIS (plan PHASE 12, figures): render the 7 prespecified blinded
# figure types from the already-audited result tables. FIREWALL: sources ONLY _common_public.R; reads ONLY
# results/blinded/*; writes PNGs ONLY under results/blinded/figures/ (guarded). All plotted data come from
# leak-clean blinded CSVs and every rendered label uses blinded vocabulary only (Compound_NN, feature names,
# Plate_NN, generic axis terms) — figures are blinded by construction. Each plot's source data is re-scanned by
# assert_public_clean as a tripwire before rendering.
#
# Figures: 01 categorical dose-response, 02 retention/cell-count QC, 03 heterogeneity-by-dose,
#          04 transition-window distributions, 05 within-well association, 06 local slope-ratio fits,
#          07 response-pattern matrix. Manifest: 11_figure_manifest.csv (figure -> source table).

source("/opt/GitHub/ATP_MorphMediationAnalysis/scripts/blinded/_common_public.R")
SCRIPT <- "11_generate_blinded_figures"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")
suppressPackageStartupMessages(library(ggplot2))
theme_set(theme_bw(base_size = 10))
POSL <- c("lo","mid","hi")
REGION_LABELS_F <- c("stable_low","transition","stable_high","vehicle_control","other")
CLASS_LABELS_F  <- c("coordinated, same mathematical direction","coordinated, opposite mathematical directions",
                     "A-leading on the dose axis","M-leading on the dose axis","A-dominant","M-dominant",
                     "multi-regime or nonproportional","indeterminate")

FIGDIR <- file.path(OUT, "figures"); dir_create_guarded(FIGDIR)
deny_scan <- function(x, ctx) { hay <- tolower(paste(unlist(x), collapse = " "))
  hit <- PUBLIC_DENY[vapply(PUBLIC_DENY, function(t) grepl(paste0("(^| |_|/)", t, "($| |_|/|\\.)"), hay), logical(1))]
  assert_or_stop(length(hit) == 0, sprintf("denylist token in %s: %s", ctx, paste(hit, collapse = ","))) }
manifest <- list()
save_fig <- function(p, name, src, w = 8, h = 5) {
  path <- guard_write_path(file.path(FIGDIR, name)); deny_scan(name, "figure name")
  suppressMessages(ggsave(path, p, width = w, height = h, dpi = 120, device = "png"))
  manifest[[length(manifest)+1]] <<- data.table(figure = name, source_table = src); invisible(path)
}

land <- fread(file.path(OUT, "04_categorical_dose_landscape.csv"))
flg  <- fread(PUB_FLAGS)
hm   <- fread(file.path(OUT, "06_heterogeneity_window_metrics.csv"))
ec   <- fread(file.path(OUT, "06_heterogeneity_ecdf_deciles.csv"))
breg <- fread(file.path(OUT, "07_coupling_by_region.csv"))
wf   <- fread(file.path(OUT, "08_slope_ratio_wellfits.csv"))
est  <- fread(file.path(OUT, "08_slope_ratio_estimates.csv"))
cls  <- fread(file.path(OUT, "09_response_pattern_classification.csv"))
ssum <- fread(file.path(OUT, "10_sensitivity_summary.csv"))
NOM <- c("Compound_004","Compound_021")

# ---- 01 categorical dose-response (nominated series, A & M well-means vs log10 dose, per plate) ----
d1 <- land[blind_compound_id %in% NOM & eligible_for_dose_axis == TRUE & feature %in% c("A_level","M_level")]
assert_public_clean(d1[, .(blind_compound_id, plate_id, feature)], context = "fig01")
p1 <- ggplot(d1, aes(dose_uM, mean, color = plate_id, group = plate_id)) +
  geom_line() + geom_point(size = 1) + scale_x_log10() +
  facet_grid(feature ~ blind_compound_id, scales = "free_y") +
  labs(x = "dose (log10 uM)", y = "well-mean feature value", color = "plate",
       title = "Categorical dose-response (nominated series)")
save_fig(p1, "fig01_categorical_dose_response.png", "04_categorical_dose_landscape.csv")

# ---- 02 retention + cell-count QC (per-well distributions with locked thresholds) ----
qc <- melt(flg[, .(well_id, retention, n_cells_well)], id.vars = "well_id", variable.name = "metric")
deny_scan(c(as.character(qc$metric), qc$well_id), "fig02 qc")   # qc is self-built metric names + W#### + numbers
thr <- data.table(metric = c("retention","n_cells_well"), x = c(RETENTION_MIN, MIN_CELLS_PER_WELL))
p2 <- ggplot(qc, aes(value)) + geom_histogram(bins = 40, fill = "grey70", color = "grey30") +
  geom_vline(data = thr, aes(xintercept = x), color = "red", linetype = 2) +
  facet_wrap(~ metric, scales = "free") +
  labs(x = "value", y = "wells", title = "Retention and cell-count QC (red = locked threshold)")
save_fig(p2, "fig02_retention_cellcount_qc.png", "03_well_survival_flags.csv", w = 8, h = 4)

# ---- 03 heterogeneity-by-dose (stabilized spread of the nominated feature across the window, per plate) ----
h3 <- hm[is_nominated_feature == TRUE]; h3[, position := factor(position, levels = POSL)]
assert_public_clean(h3[, .(nom_compound, feature, plate_id, position = as.character(position))], allow_vocab = POSL, context = "fig03")
p3 <- ggplot(h3, aes(position, sd_stable, color = plate_id, group = plate_id)) +
  geom_line() + geom_point() + facet_wrap(~ paste(nom_compound, feature)) +
  labs(x = "window position", y = "stabilized spread (sd_stable)", color = "plate",
       title = "Cell-to-cell heterogeneity across the transition window")
save_fig(p3, "fig03_heterogeneity_by_dose.png", "06_heterogeneity_window_metrics.csv", w = 8, h = 4)

# ---- 04 transition-window distributions (ECDF deciles of the nominated feature, per position, per plate) ----
e4 <- ec[feature == nom_feature]; e4[, position := factor(position, levels = POSL)]
assert_public_clean(e4[, .(nom_compound, nom_feature, plate_id, position = as.character(position))], allow_vocab = POSL, context = "fig04")
p4 <- ggplot(e4, aes(value, prob, color = position, group = interaction(position, plate_id))) +
  geom_line(alpha = 0.8) + facet_wrap(~ paste(nom_compound, nom_feature), scales = "free_x") +
  labs(x = "feature value (decile grid)", y = "cumulative proportion", color = "position",
       title = "Transition-window cell distributions (ECDF deciles, per plate)")
save_fig(p4, "fig04_transition_window_distributions.png", "06_heterogeneity_ecdf_deciles.csv", w = 8, h = 4)

# ---- 05 within-well association (pooled within-well-centered r by region + per-well r distribution) ----
b5 <- breg[n_wells > 0]
assert_public_clean(b5[, .(series_compound, region)], allow_vocab = REGION_LABELS_F, context = "fig05")
p5 <- ggplot(b5, aes(region, pooled_centered_r, fill = series_compound)) +
  geom_col(position = position_dodge(0.8), width = 0.7) + geom_hline(yintercept = 0, color = "grey40") +
  labs(x = "region", y = "pooled within-well-centered r(A,M)", fill = "series",
       title = "Within-well ATeam-morphology association by region") +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_fig(p5, "fig05_within_well_association.png", "07_coupling_by_region.csv", w = 8, h = 4.5)

# ---- 06 local slope-ratio fits (A & M well-means vs log10 dose with the OLS slope; ratio annotated) ----
w6 <- melt(wf, measure.vars = c("A_mean","M_mean"), variable.name = "feature", value.name = "val")
w6[, feature := sub("_mean", "_level", feature)]
assert_public_clean(w6[, .(blind_compound_id, plate_id, feature)], context = "fig06")
lab6 <- est[, .(blind_compound_id, txt = sprintf("bM/bA=%.2f%s", ratio_bM_bA,
                ifelse(report_ratio, sprintf(" [%.2f,%.2f]", fieller_lo, fieller_hi), " (withheld)")))]
assert_public_clean(lab6[, .(blind_compound_id)], context = "fig06 lab"); deny_scan(lab6$txt, "fig06 annotation")
p6 <- ggplot(w6, aes(dose_uM, val, color = plate_id)) +
  geom_point(size = 1) + geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "black", linewidth = 0.5, aes(group = 1)) +
  scale_x_log10() + facet_grid(feature ~ blind_compound_id, scales = "free_y") +
  geom_text(data = lab6, aes(x = Inf, y = Inf, label = txt), inherit.aes = FALSE, hjust = 1.05, vjust = 1.4, size = 3) +
  labs(x = "dose (log10 uM)", y = "well-mean feature value", color = "plate",
       title = "Local dose-response slope ratio bM/bA (well-level; Fieller 95% if reported)")
save_fig(p6, "fig06_local_slope_ratio.png", "08_slope_ratio_wellfits.csv;08_slope_ratio_estimates.csv")

# ---- 07 response-pattern matrix (per-window classification + per-compound sensitivity robustness) ----
ss_c <- ssum[, .(n_agree = n_agree[1], n_axes = n_axes[1], primary_all_agree = all(primary_all_agree)), by = compound]
m7 <- merge(cls[, .(blind_compound_id, classification)],
            ss_c[, .(blind_compound_id = compound, n_agree, n_axes, primary_all_agree)],
            by = "blind_compound_id", all.x = TRUE)
m7[, lab := sprintf("%s\n(%d/%d axes; primary %s)", classification, n_agree, n_axes, primary_all_agree)]
assert_public_clean(m7[, .(blind_compound_id, classification)], allow_vocab = CLASS_LABELS_F, context = "fig07")
p7 <- ggplot(m7, aes(x = 1, y = blind_compound_id, fill = classification)) +
  geom_tile(color = "white") + geom_text(aes(label = lab), size = 3) +
  scale_x_continuous(breaks = NULL) +
  labs(x = NULL, y = NULL, fill = "pattern", title = "Response-pattern classification + sensitivity robustness")
save_fig(p7, "fig07_response_pattern_matrix.png", "09_response_pattern_classification.csv;10_sensitivity_summary.csv", w = 9, h = 3.5)

# ---- manifest + gates ----
man <- rbindlist(manifest)
deny_scan(c(man$figure, man$source_table), "manifest")
assert_or_stop(all(grepl("^fig0[1-7]_.*\\.png$", man$figure)), "a figure name is malformed")
assert_or_stop(nrow(man) == 7L, sprintf("expected 7 figures, got %d", nrow(man)))
present <- file.exists(file.path(FIGDIR, man$figure))
assert_or_stop(all(present), sprintf("missing rendered figures: %s", paste(man$figure[!present], collapse = ", ")))
safe_fwrite(man, file.path(OUT, "11_figure_manifest.csv"))

cat("\n-- figures rendered --\n"); print(man)
log_line(SCRIPT, sprintf("rendered %d figures under results/blinded/figures | firewall+leak-guard clean", nrow(man)))
cat("\n== PHASE 12 (blinded figures) PASSED ==\n")

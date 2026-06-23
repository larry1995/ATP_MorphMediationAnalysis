#!/usr/bin/env Rscript
# 05_figures.R — figures for the dose-resolved coupling screen (reads results/ CSVs).
#  fig1: dose-response of median eccentricity (reproduces Eccentricity_median.svg) + cell-to-cell CV
#  fig2: cell-level ATP-morphology coupling (partial r) across the dose-response
#  fig3: treatment-effect screen (per-plate points + mean), baseline-cell-SD standardized

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"; OUT <- file.path(ROOT, "results")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)
FAMLAB <- c(FCCP="FCCP+Oligo", COH="COH-SR4", MIC="MIC-100", Doxa="Doxazosin")

# ---------- fig1: dose-response + heterogeneity ----------
land <- fread(file.path(OUT, "heterogeneity_landscape.csv"))
d1 <- land[metric == "morph_med_ecc" & dose > 0]
d1[, family := factor(FAMLAB[family], levels = FAMLAB)]
m1 <- melt(d1, id.vars = c("family","dose"), measure.vars = c("mean","cell_cv"))
m1[, panel := factor(ifelse(variable == "mean", "median eccentricity (cell mean)",
                            "cross-cell CV of median ecc (shape spread)"),
                     levels = c("median eccentricity (cell mean)", "cross-cell CV of median ecc (shape spread)"))]
p1 <- ggplot(m1, aes(dose, value)) +
  geom_line(color = "#2b6cb0") + geom_point(color = "#2b6cb0", size = 1.6) +
  scale_x_log10() + facet_grid(panel ~ family, scales = "free_y") +
  labs(x = "dose (µM, log scale)", y = NULL,
       title = "Mitochondrial eccentricity dose-response and its cell-to-cell heterogeneity",
       subtitle = "Bottom = cross-cell CV of median eccentricity (a shape/level-spread metric, NOT the pre-registered morph_var_ecc); its peak co-occurs with the mean collapse — partly a bounded-metric / survivor effect") +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
ggsave(file.path(FIG, "fig1_doseresponse_cv.png"), p1, width = 11, height = 5.2, dpi = 150)

# ---------- fig2: coupling across dose ----------
cbd <- fread(file.path(OUT, "coupling_by_dose.csv"))
d2 <- cbd[family %in% c("COH","FCCP") & dose > 0 &
          ((atp == "atp_var_resid" & morph %in% c("morph_var_ecc","morph_var_ecc_resid")) |
           (atp == "atp_median" & morph == "morph_var_ecc"))]
d2[, family := factor(FAMLAB[family], levels = FAMLAB[c("COH","FCCP")])]
d2[, pair := fcase(
     atp == "atp_var_resid" & morph == "morph_var_ecc",       "ATP disp × morph disp (ATP-side corrected)",
     atp == "atp_var_resid" & morph == "morph_var_ecc_resid", "ATP disp × morph disp (symmetric)",
     default = "ATP level × morph disp")]
pp <- melt(d2, id.vars = c("family","dose","pair"),
           measure.vars = c("pr_DST1","pr_DST2","pr_DST3"),
           value.name = "r_plate", variable.name = "plate")
p2 <- ggplot(d2, aes(dose, partial_r, color = pair)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
  geom_point(data = pp, aes(dose, r_plate, color = pair), alpha = 0.35, size = 1.2) +
  geom_line() + geom_point(size = 2.2) +
  scale_x_log10() + facet_wrap(~ family) +
  labs(x = "dose (µM, log scale)", y = "partial r ( | plate )", color = NULL,
       title = "Cell-level ATP–morphology coupling across the dose-response",
       subtitle = "Faint points = per-plate r (3 wells); line = pooled partial r. Weak, and unstable at 3-well points.") +
  theme_bw(base_size = 11) + theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave(file.path(FIG, "fig2_coupling_by_dose.png"), p2, width = 10, height = 4.8, dpi = 150)

# ---------- fig3: treatment-effect screen ----------
scr <- fread(file.path(OUT, "treatment_effect_screen.csv"))
mets <- c("atp_median","atp_var_resid","morph_med_ecc","morph_var_ecc")
d3 <- scr[metric %in% mets]; d3[, metric := factor(metric, levels = mets)]
pp3 <- melt(d3, id.vars = c("drug","metric"), measure.vars = c("DST1","DST2","DST3"),
            value.name = "std", variable.name = "plate")
p3 <- ggplot(d3, aes(mean_std_diff, drug)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
  geom_point(data = pp3, aes(std, drug), color = "grey55", size = 1.3, alpha = 0.6) +
  geom_point(color = "#c05621", size = 2.4) +
  facet_wrap(~ metric, nrow = 1) +
  labs(x = "standardized difference (baseline cell-SD units)", y = NULL,
       title = "Treatment effect vs baseline (orange = mean, grey = per-plate)",
       subtitle = "3 wells/condition → no CI; per-plate consistency is the evidence") +
  theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())
ggsave(file.path(FIG, "fig3_treatment_screen.png"), p3, width = 12, height = 4.5, dpi = 150)

cat("wrote:", list.files(FIG, pattern = "\\.png$", full.names = FALSE), sep = "\n  ")
cat("\n")

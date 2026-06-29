#!/usr/bin/env Rscript
# 06_presentation_figures.R — extra figures for Presentation/ (reads results/ CSVs).
#  fig4: control coupling shrinks under symmetric correction (the honest headline)
#  fig5: per-well retention vs dose (survivor/collider context for the ATP "rises")
#  fig6: the "heterogeneity peak" is shape-spread, NOT the pre-registered fragmentation metric

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"; OUT <- file.path(ROOT, "results")
FIG  <- file.path(ROOT, "PresentationFolder", "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
FAMLAB <- c(FCCP="FCCP+Oligo", COH="COH-SR4", MIC="MIC-100", Doxa="Doxazosin")
theme_set(theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank()))

# ---------- fig4: coupling shrinkage ----------
cr <- unique(fread(file.path(OUT, "coupling_results.csv"))[cond_idx == 3, .(atp, morph, partial_r)])
pick <- function(a, m) cr[atp == a & morph == m, partial_r][1]
df4 <- data.table(
  label = c("ATP level × morph dispersion\n(comparator)",
            "Dispersion × dispersion\n(ATP-side corrected only)",
            "Dispersion × dispersion\n(symmetric — honest)",
            "Dispersion × morph shape\n(post-hoc grid max, not pre-reg)"),
  r   = c(pick("atp_median","morph_var_ecc"), pick("atp_var_resid","morph_var_ecc"),
          pick("atp_var_resid","morph_var_ecc_resid"), pick("atp_var_resid","morph_med_ecc")),
  cat = c("comparator","apparent (one-sided)","pre-registered primary","post-hoc extremum"))
df4[, `:=`(absr = abs(r), r2 = 100 * r^2)]
df4[, label := factor(label, levels = label[order(absr)])]
p4 <- ggplot(df4, aes(absr, label, fill = cat)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = sprintf("r = %+.3f   (r² = %.1f%%)", r, r2)), hjust = -0.04, size = 3.5) +
  scale_x_continuous(limits = c(0, max(df4$absr) * 1.5), expand = c(0, 0)) +
  scale_fill_manual(values = c("comparator"="grey70","apparent (one-sided)"="#e9a23b",
                               "pre-registered primary"="#2b6cb0","post-hoc extremum"="#9b2d6e")) +
  labs(x = "|partial r|  (control DMSO, 59,190 cells, | plate)", y = NULL, fill = NULL,
       title = "ATP–morphology coupling is weak — and shrinks
under symmetric correction",
       subtitle = "Honest headline: r ≈ 0.07 (~0.4% shared variance);
the 0.117 value corrected only the ATP side.") +
  theme(legend.position = "top")
ggsave(file.path(FIG, "fig4_coupling_shrinkage.png"), p4, width = 10.5, height = 4.6, dpi = 150)

# ---------- fig5: retention vs dose ----------
land <- fread(file.path(OUT, "heterogeneity_landscape.csv"))
sv <- unique(land[dose > 0, .(family, dose, survival_frac)])
sv[, family := factor(FAMLAB[family], levels = FAMLAB)]
p5 <- ggplot(sv, aes(dose, survival_frac, color = family)) +
  geom_hline(yintercept = 1, linetype = 3, color = "grey60") +
  geom_hline(yintercept = 0.5, linetype = 3, color = "grey80") +
  geom_line(linewidth = 0.7) + geom_point(size = 2) +
  scale_x_log10() + scale_y_continuous(limits = c(0, NA)) +
  labs(x = "dose (µM, log scale)", y = "per-well retention vs each drug's matched vehicle", color = NULL,
       title = "Survivor selection at high dose — but only for some drugs",
       subtitle = "COH-SR4 >1 µM falls to ~0.35 (its ATP surge IS survivor-exposed); MIC-100 ~0.59.
FCCP retains ~0.95 vs its Oligomycin vehicle — its 'rise' is NOT survival-driven (pH/saturation instead).") +
  theme(legend.position = "top")
ggsave(file.path(FIG, "fig5_retention_by_dose.png"), p5, width = 9.5, height = 4.6, dpi = 150)

# ---------- fig6: the heterogeneity rise survives mean-decoupling (COH-SR4 transition) ----------
# Show that the cross-cell spread of MEDIAN eccentricity genuinely rises across the COH-SR4 1->3 uM
# transition by mean-INDEPENDENT measures (logit-SD, MAD), not just the mean-inflated CV.
hm <- land[family == "COH" & dose >= 1 & metric == "morph_med_ecc",
           .(dose, `logit-SD (mean-decoupled)` = logit_sd,
                   `MAD (mean-decoupled)`      = cell_mad,
                   `raw CV (mean-inflated)`    = cell_cv)]
m6 <- melt(hm, id.vars = "dose", variable.name = "measure", value.name = "val")
m6[, fold := val / val[dose == 1], by = measure]            # fold-change vs the 1 uM transition onset
m6[, measure := factor(measure, levels = c("logit-SD (mean-decoupled)",
                                           "MAD (mean-decoupled)", "raw CV (mean-inflated)"))]
p6 <- ggplot(m6, aes(dose, fold, color = measure)) +
  geom_hline(yintercept = 1, linetype = 3, color = "grey70") +
  geom_line(linewidth = 0.8) + geom_point(size = 2.2) +
  scale_x_log10() +
  scale_color_manual(values = c("#1d4e89", "#2b9c5a", "#c0392b")) +
  labs(x = "dose (µM, log scale)", y = "median-ecc cross-cell spread (fold vs 1 µM)", color = NULL,
       title = "The COH-SR4 heterogeneity rise is real — it survives mean-decoupling",
       subtitle = "Cross-cell spread of median eccentricity rises across the 1→3 µM transition by mean-INDEPENDENT measures
(logit-SD, MAD), not just the mean-inflated CV. It is median-ecc spread, NOT the pre-registered morph_var_ecc;
the 1.5→3 µM increment is survivor-exposed (retention →0.35).") +
  theme(legend.position = "top")
ggsave(file.path(FIG, "fig6_metric_substitution.png"), p6, width = 10.8, height = 5.0, dpi = 150)

cat("wrote:", list.files(FIG, pattern = "^fig[456]", full.names = FALSE), sep = "\n  "); cat("\n")

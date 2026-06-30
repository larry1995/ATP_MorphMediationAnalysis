#!/usr/bin/env Rscript
# _sens_common.R — shared, locked figure style + dual SVG/PNG export for the
# blinded named-window sensitivity-and-presentation layer.
#
# This file is BLINDED and key-free: it contains NO real compound names and never
# reads the decode key. It is sourced by both the public blinded figure script
# (s03_make_sensitivity_figures.R) and the private/internal presentation script
# (.atpmm_private/blinded_named_window/make_presentation_figures.R) so that the
# public and private figures share one reusable, editable style.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ---- Locked figure style (see FIGURE_STYLE_GUIDE.md) -----------------------
SENS_STYLE <- list(
  base_size      = 13,    # base font
  axis_title     = 14,    # axis titles
  axis_text      = 12,    # tick labels
  legend_text    = 11,    # legend entries
  legend_title   = 12,
  title_size     = 15,    # plot title
  caption_size   = 9.5,   # footnote / caption
  line_width     = 0.7,   # primary line/segment weight
  point_size     = 3.4,   # primary point size
  point_stroke   = 0.9,   # open-point outline weight
  errorbar_width = 0.7,
  width_in       = 9.0,   # default export width (inches)
  height_in      = 5.6,   # default export height (inches)
  dpi            = 300
)

# Evidence-level color palette (colour-blind safe; Okabe-Ito derived).
# Levels are the conclusion-ladder evidence_level_0_to_4.
SENS_LEVEL_COLORS <- c(
  "Level 0" = "#999999",
  "Level 1" = "#E69F00",
  "Level 2" = "#56B4E9",
  "Level 3" = "#009E73",
  "Level 4" = "#D55E00"   # appears only in sensitivity-only / extreme-relaxation contexts
)
# Slope-ratio reportability -> point fill style (filled = reportable, open = withheld).
SENS_REPORTABLE_SHAPE <- c("reportable" = 21L, "withheld" = 21L)  # both circles; fill differs
# Same-sign vs opposite-sign slopes -> point shape.
SENS_SIGN_SHAPE <- c("same_sign" = 21L, "opposite_sign" = 24L)    # circle vs triangle
# Gate pass/fail palette for QC heatmaps.
SENS_GATE_FILL <- c(
  "strict_pass"      = "#1B7837",  # passes even under strict gate
  "sensitivity_pass" = "#A6DBA0",  # fails strict, passes only under relaxation
  "fail"             = "#C2A5CF",  # fails under strict and reasonable relaxation
  "extreme_only"     = "#7B3294",  # passes only under extreme relaxation
  "not_applicable"   = "#EDEDED"
)

theme_sens <- function() {
  theme_minimal(base_size = SENS_STYLE$base_size) +
    theme(
      plot.title    = element_text(size = SENS_STYLE$title_size, face = "bold"),
      plot.caption  = element_text(size = SENS_STYLE$caption_size, hjust = 0,
                                   colour = "grey25", margin = margin(t = 8)),
      axis.title    = element_text(size = SENS_STYLE$axis_title),
      axis.text     = element_text(size = SENS_STYLE$axis_text, colour = "grey15"),
      legend.text   = element_text(size = SENS_STYLE$legend_text),
      legend.title  = element_text(size = SENS_STYLE$legend_title),
      legend.position = "right",
      panel.grid.minor = element_blank(),
      plot.margin   = margin(12, 14, 10, 12)
    )
}

# wrap long caption/label text to a fixed width for legible figure footnotes.
wrap_txt <- function(x, width = 96) paste(strwrap(x, width = width), collapse = "\n")

# ---- Dual vector + raster export -------------------------------------------
# Writes <path_noext>.svg (editable vector, svglite preferred; cairo svg fallback)
# and <path_noext>.png (raster, 300 dpi). Returns the two paths invisibly.
save_dual <- function(plot, path_noext,
                      width = SENS_STYLE$width_in, height = SENS_STYLE$height_in,
                      dpi = SENS_STYLE$dpi) {
  dir.create(dirname(path_noext), showWarnings = FALSE, recursive = TRUE)
  svg_path <- paste0(path_noext, ".svg")
  png_path <- paste0(path_noext, ".png")

  # SVG: prefer svglite (text stays editable); fall back to grDevices cairo svg.
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(filename = svg_path, width = width, height = height)
    print(plot); dev.off()
  } else {
    grDevices::svg(filename = svg_path, width = width, height = height)
    print(plot); dev.off()
  }
  # PNG: 300 dpi raster for slides.
  ggplot2::ggsave(png_path, plot = plot, width = width, height = height,
                  dpi = dpi, bg = "white")
  invisible(c(svg = svg_path, png = png_path))
}

# Convenience: map an integer evidence level to its palette key.
level_label <- function(lv) paste0("Level ", lv)

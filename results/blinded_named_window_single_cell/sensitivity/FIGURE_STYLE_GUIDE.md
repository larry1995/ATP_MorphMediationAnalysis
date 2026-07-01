# Figure Style Guide — Blinded Named-Window Sensitivity Layer

All new sensitivity / presentation figures are exported as **both SVG and PNG**.
SVG is the editable master (font sizes, line weights, and labels can be changed
later in Illustrator/Inkscape); PNG (300 dpi) is the slide-ready raster.

The single source of truth for the style is
`scripts/blinded_named_window/sensitivity/_sens_common.R` (`SENS_STYLE`,
`theme_sens()`, `save_dual()`). The same file is sourced by the private
presentation script so blinded and unblinded copies look identical.

## Locked parameters (`SENS_STYLE`)

| Element | Value |
|---|---|
| Base font size | 13 pt |
| Axis title size | 14 pt |
| Axis tick text | 12 pt |
| Legend text / title | 11 / 12 pt |
| Plot title | 15 pt, bold |
| Caption / footnote | 9.5 pt, left-aligned, grey |
| Line / segment width | 0.7 |
| Point size | 3.4 (open-point stroke 0.9) |
| Error-bar width | 0.7 |
| Export size | 9.0 × 5.6 in (default; per-figure overrides allowed) |
| Raster resolution | 300 dpi |

## Color and shape mapping

- **Evidence level** → fill/colour (`SENS_LEVEL_COLORS`, Okabe-Ito, colour-blind safe):
  Level 0 grey, Level 1 orange, Level 2 sky-blue, Level 3 green, Level 4 vermillion
  (Level 4 appears only in sensitivity-only / extreme-relaxation contexts).
- **Slope-ratio reportability** → point fill: **filled = reportable**, **open = withheld**.
- **Slope sign** → point shape: circle = same-sign (bA, bM), triangle = opposite-sign.
- **QC gate status** (heatmaps, `SENS_GATE_FILL`): dark green = passes strict;
  light green = passes only under relaxation; purple-grey = fails; dark purple =
  passes only under extreme relaxation; light grey = not applicable.

## Export pattern

```r
source("scripts/blinded_named_window/sensitivity/_sens_common.R")
p <- ggplot(...) + theme_sens()
# writes figure.svg (editable vector) + figure.png (300 dpi)
save_dual(p, "results/.../figures/figure", width = 9, height = 5.6)
```

`save_dual()` prefers `svglite::svglite()` for the SVG (text stays selectable /
editable) and falls back to `grDevices::svg()` (cairo) if svglite is unavailable.

```r
if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(filename = "figure.svg", width = 9, height = 5.6)
  print(p); dev.off()
}
ggplot2::ggsave("figure.png", p, width = 9, height = 5.6, dpi = 300)
```

## SVG QA checklist (verify after each render)

- [ ] text is editable (svglite) or at least legible (cairo fallback);
- [ ] line weights are not too thin at slide scale (≥ 0.7);
- [ ] legends do not overlap the panel;
- [ ] axis labels are readable;
- [ ] point labels do not collide badly (ggrepel used where needed).

## Constraints

- No proprietary font files are committed; figures use the default device font.
- Public sensitivity figures stay **blinded** (Window_NNN / Compound_NNN). Real
  compound names appear **only** in the internal unblinded copies under the
  gitignored repo-root `internal_unblinded_review_package/` (outside the public deliverable root).

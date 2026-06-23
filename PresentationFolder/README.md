# Presentation/ — ATP × morphology (ongoing / future project)

Self-contained lab-presentation deck for the dose-resolved ATP × mitochondrial-morphology
coupling screen, framed as an **ongoing / future project**. Built from the post-academic-review
results (`../results/SUMMARY.md`).

## Contents
- **`outline.md`** — slide-by-slide narrative (13 content slides + appendix).
- **`figures/`** — `fig1` dose-response+CV · `fig2` coupling-by-dose · `fig3` treatment screen
  (from `../scripts/05_figures.R`); `fig4` coupling-shrinkage · `fig5` retention-by-dose ·
  `fig6` metric-substitution caveat (from `../scripts/06_presentation_figures.R`).
- **`tables/key_numbers.md`** — the load-bearing numbers.
- **`build_deck.py`** → **`ATP_Morph_ongoing_project.pptx`** (14 slides, 16:9).

## Rebuild
```bash
Rscript ../scripts/06_presentation_figures.R   # regenerate fig4–6 (fig1–3 via 05_figures.R)
python3 build_deck.py                          # emit ATP_Morph_ongoing_project.pptx
```
Requires R (data.table, ggplot2) and python-pptx (+ Pillow for image auto-fit).

## The honest one-liner
A rigorous **nominating screen**: the central aim (resolve ATP↔morphology ordering via
cell-to-cell heterogeneity) is **inconclusive** — coupling ≤ r 0.07 (~0.4% variance), direction
non-identifiable, the ATP "rises" are artifact-suspect. What stands: the dose-response landscape,
MIC-100 ATP depletion, and the methodology. **Next:** well-level replication, a ΔΨm co-channel,
and time-resolved imaging — see `outline.md` slide 13.

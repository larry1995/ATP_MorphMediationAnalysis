# ATP_MorphMediationAnalysis

Dose-resolved single-cell analysis of the relationship between **mitochondrial ATP**
(ATeam FRET biosensor) and **mitochondrial morphology** in a chronic drug screen.
Gerencser Lab, Buck Institute for Research on Aging.

## Data
`MetaData/` — one cell per row (`chronic-single-cell_objects.csv`: 538k cells, 720 wells,
3 plates, 218 conditions), a category decoder, the well-level rollup, and an example
dose-response SVG. See **[docs/data_dictionary.md](docs/data_dictionary.md)**.

> The 57 MB `chronic-single-cell_objects.csv` is **not tracked** (size). Keep it in `MetaData/`
> locally to reproduce; all derived `results/` are tracked.

## Method — honest posture
Treatment is applied at the **well level with only 3 wells per condition**, so this is a
candidate-**nominating screen**, not confirmatory: no calibrated treatment p-value is
obtainable, and direction (ATP→Morph vs Morph→ATP) is not identifiable from a cross-sectional
snapshot. See **[docs/analysis_plan.md](docs/analysis_plan.md)** (v2, written after two
adversarial review rounds — lmer and 3-well-bootstrap approaches were both rejected).

## Pipeline
| Script | Role |
|---|---|
| `scripts/01_build_analysis_table.R` | tidy per-cell table for the top-dose contrasts |
| `scripts/04_dose_resolved_coupling.R` | **main**: heterogeneity landscape, per-plate treatment screen, cell-level coupling (partial r ǀ plate), between-well mediation nominations |
| `scripts/05_figures.R` | figures |
| `scripts/02_*`, `scripts/03_*` | superseded approaches (kept for provenance; see plan §0) |

## Key results (`results/`, `results/SUMMARY.md`)
- Cell-to-cell **heterogeneity peaks at the dose-response transition** (confirmed).
- COH-SR4 has **two regimes**: morphology (≤1 µM) and an ATP surge (>1 µM).
- Cell-level ATP–morphology coupling is **weak** (control partial r ≈ 0.12, dispersion↔dispersion).
- Figures: `results/figures/` (dose-response + CV; coupling-by-dose; treatment screen).

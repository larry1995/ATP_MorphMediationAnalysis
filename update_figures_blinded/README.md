# `update_figures_blinded/` — consolidated BLINDED figures for the ATeam × morphology coupling analysis

**Purpose.** One browsable, self-contained, **tracked / shareable** folder holding *every*
updated figure from the single-cell named-window screen relating **A = ATeam FRET reporter
signal** (a mitochondrial-function reporter proxy) to **M = mitochondrial morphology** across
compounds and doses — plus the documentation and provenance needed to read them. This is the
public (blinded) package; a coworker can be handed this folder safely.

**Generated:** 2026-07-01.

---

## ⚠️ Blinding firewall (read first)

**This folder (`update_figures_blinded/`) is 100% blinded and safe to commit / share.**
Ready-to-read **real-name** twins of the same figures live in a SEPARATE gitignored folder,
**`update_figures/`** — *not* nested here — so a directory-level `cp -r` / `zip -r
update_figures_blinded/` can never sweep in real names.

| Package | Path | Labels | Tracked by git? | Share externally? |
|---|---|---|---|---|
| **Blinded (this folder)** | `update_figures_blinded/` | `Window_NNN` / `Compound_NNN` / `Instrument_A–D` | ✅ yes (tracked) | ✅ safe |
| **Real-name (sibling)** | `../update_figures/` | **Real compound names** | ❌ **gitignored** | ❌ internal only — never commit / never send outside the team |

The blinded package was scanned: **0 real compound names and 0 vehicle/inhibitor structural
tokens** (70 files; a simulated `tar` of `update_figures_blinded/` carries no real name). The
real-name sibling `update_figures/` is excluded by `.gitignore` (`/update_figures/`).

**Numbers are identical** across the two packages — only the point/panel *labels* differ.
Real names in the sibling are cosmetic labels attached after all computation; they change no value.

---

## Language contract (applies to every figure & caption here)

- **A is "ATeam reporter signal"** (a mitochondrial-function reporter proxy) — never "ATP
  production / depletion / synthesis / loss," never "a measure of ATP being made or used up."
- These are **descriptive, replicated, cross-sectional dose-response** results. They do
  **not** establish **causal mediation** or **direction** (no `A→M`, no `M→A`).
- **Level 5 (causal mediation / direction) is not assignable** by this design — because the
  *kind* of data cannot identify it, **not** because mediation was tested and found absent.
- Highest conclusion any window reaches is **Level 3** (coordinated dose-associated
  co-response); **zero** windows reach **Level 4** (approximately proportional local
  coupling) under the strict QC gates.

---

## 📊 Master figure index — what each figure shows

### Group 01 — Canonical named-window figures (frozen) · PNG + PDF · `01_canonical_named_window/`

| # | Figure | What it shows |
|---|---|---|
| 1 | `fig_ATeam_vs_morphology_local_slopes` | **Primary local-slope-space summary.** One point per named window; x = local morphology (M) dose-response slope, y = local ATeam (A) dose-response slope. Colour = highest allowed conclusion level; shape = same- vs opposite-sign slopes; **open symbol = slope ratio withheld** (no window is reportable). |
| 2 | `fig_compound_window_conclusion_heatmap` | **Per-window conclusion matrix.** Rows = named windows; columns = morphology response, ATeam response, heterogeneity-at-transition, within-well A–M coupling, slope-ratio reportability, and highest allowed conclusion. |
| 3 | `fig_Level3_windows_dose_response_by_plate` | **Dose-response curves, by plate**, for the two Level-3 windows (Window_002, Window_003) — shows replication across the 3 plates. |
| 4 | `fig_named_window_ATeam_x_morphology_y_slope_space` | Slope-space with the **alternate axis assignment** (x = ATeam local slope, y = morphology local slope); companion view to figure 1. |
| 5 | `fig_named_window_QC_retention_and_withhold_reasons` | **QC transparency:** per-window cell/well retention fraction under the strict gates, and the reason each window's slope ratio is withheld. |
| 6 | `fig_single_cell_heterogeneity_value_add` | **Why single cells add value:** dose-modulated distributional heterogeneity — distinct from within-well cell-by-cell A–M coupling (and not causal mediation). |

### Group 02 — Sensitivity & effect-space figures · PNG + **SVG** · `02_sensitivity/`

| # | Figure | What it shows |
|---|---|---|
| 7 | `figS01_QC_relaxation_path_heatmap` | **QC relaxation path.** Gate pass/fail per window across named relaxation levels (strict → mild → moderate → large → unsafe). |
| 8 | `figS02_minimum_relaxation_for_Level4_by_window` | **How far you'd have to bend QC** for each window to reach Level 4 — Window_002/006 are near-threshold-reasonable; 007/009/010 only under unsafe relaxation; 5 windows never reach L4. |
| 9 | `figS03_heterogeneity_without_mean_shift_summary` | Windows with a **dispersion change but no mean shift** (A: Window_001, Window_005; M: Window_004). |
| 10 | `figS04_within_cell_heterogeneity_extension` | **Secondary within-cell heterogeneity** (per-cell MAD/variance) extension summary. |
| 11 | `fig_local_slope_space_sensitivity` | Local slope-space rendered under the shared sensitivity theme (strict result). |
| 12 | `fig_QC_gate_sensitivity_heatmap` | QC gate status heatmap with the strict/primary config highlighted. |
| 13 | `fig_heterogeneity_transition` | Heterogeneity-at-transition flags per window and endpoint. |
| 14 | `figS_named_window_slope_space_ER_analogue` | Named-window slope-space cast as an **exclusion-restriction (effect-space) analogue**. |
| 15 | `figS_level3_effect_vs_vehicle_ER_analogue` | Level-3 windows: **standardized effect vs vehicle** (ER analogue). |
| 16 | `figS_all_named_windows_effect_vs_vehicle_faceted` | **All named windows faceted:** standardized A and M effect vs the vehicle baseline. |
| 17 | `figS_heterogeneity_effect_space` | Heterogeneity **effect-space** (cell-to-cell spread vs vehicle). |
| 18 | `figS_within_cell_heterogeneity_effect_space` | Within-cell heterogeneity **effect-space**. |

### Group 03 — Cross-drug exclusion-restriction (ER) diagnostic · PNG + **SVG** · `03_cross_drug_ER/`

Regenerated from the frozen blinded single-cell table; reproduces the legacy 26/26 points
(max \|Δ\| ≈ 1.2e-14). Headline stats: through-origin slope **0.071** (p 0.284);
Pearson **−0.23**; Spearman **0.21**; slope-heterogeneity **F = 38.22, p = 6.7e-09**;
ratio spread **91×** (all descriptive only). *The old plot
`results/post_unblinded/figures/fig_crossdrug_iv_overid.png` was **not** modified.*

| # | Figure | What it shows |
|---|---|---|
| 19 | `figS_cross_drug_ER_ATeam_to_morphology` | **Main diagnostic.** Standardized morphology effect vs standardized ATeam effect across instruments (plate-matched), with a common **through-origin slope**. Descriptive; not a mediation test. |
| 20 | `figS_cross_drug_ER_ATeam_to_morphology_dose_labels` | Same as main, with **dose labels** on each point. |
| 21 | `figS_cross_drug_ER_faceted_by_drug` | **Faceted by instrument** — per-drug through-origin slopes (basis of the heterogeneity F-test). |
| 22 | `figS_cross_drug_ER_filter_sensitivity_grid` | Sensitivity of the diagnostic to **QC filter choices** (grid of relaxations). |
| 23 | `figS_cross_drug_ER_leave_one_drug_out` | **Leave-one-instrument-out** robustness of the common slope. |
| 24 | `figS_cross_drug_ER_ratio_spread` | Spread of per-point **morphology-per-ATeam ratio** (q90/q10 = 91×); flagged descriptive only. |
| 25 | `figS_named_window_ER_analogue_ATeam_to_morphology` | **Named-window bridge** (Window_002 / Window_003) placed in the ER frame; does **not** replace the primary local-slope-space figure (fig 1). |
| 26 | `figS_cross_drug_ER_endpoint_family_small_multiples` | **Endpoint-family small multiples** — level, cell-to-cell heterogeneity, within-cell heterogeneity kept on separate panels by design. |

---

## Formats & style

- **Sensitivity + cross-drug ER figures (19 stems):** PNG (300 dpi, slide-ready) **and SVG**
  (editable vector master — font/line/label editable in Illustrator/Inkscape). Every PNG has
  an SVG twin (verified).
- **Canonical figures (6 stems):** PNG (300 dpi) **and PDF** (frozen vector master — these are
  the byte-frozen canonical set and are intentionally not re-exported to SVG).
- Shared style: `scripts/blinded_named_window/sensitivity/_sens_common.R`
  (`theme_sens()`, `save_dual()`); colour/shape mapping documented in
  `_supporting_docs/FIGURE_STYLE_GUIDE.md`.

## Supporting documentation (`_supporting_docs/`)

| File | Use |
|---|---|
| `BLINDED_NAMED_WINDOW_SUMMARY.md` | Top-level result narrative + evidence-level definitions. |
| `STRICT_PRIMARY_VERIFICATION.md` | Authoritative strict-primary result (10 windows; 2 L3; 0 L4; 0 reportable). |
| `METHODS_PAPER_INTERPRETATION.md` | Methods-first framing for a methods paper. |
| `WORK_REPORT.md` | Full analysis narrative and language guardrails. |
| `ANALYSIS_CLARIFICATIONS.md` | Correlation vs co-response vs proportional coupling vs causal mediation. |
| `FIGURE_STYLE_GUIDE.md` | Locked style parameters, colour/shape legend, SVG QA checklist. |
| `FIGURE_INDEX.csv` (folder root) | Machine-readable index of all 26 blinded figures. |

## Provenance & integrity

- Source data (frozen): `results/blinded/02_cell_table.rds`.
- Cross-drug ER lineage + deviations from the original plot:
  `03_cross_drug_ER/CROSS_DRUG_ER_PROVENANCE.md`; sessionInfo in
  `03_cross_drug_ER/SESSIONINFO_figures.txt`.
- Canonical figures are copies of the byte-frozen set (`results/blinded/BLINDED_FREEZE.sha256`,
  52/52 `OK`); originals under `results/blinded_named_window_single_cell/…` are unchanged.

## Real-name twins — sibling `../update_figures/` (gitignored — internal only)

Ready-to-read **real-name** twins of the same figures live in the **sibling folder
`update_figures/` at the repo root** (deliberately *not* nested inside this package, so a
copy/zip of `update_figures_blinded/` stays name-free). They are organized as
`01_canonical_named_window/`, `02_sensitivity/`, `03_cross_drug_ER/`, same numbers, real
labels. See `update_figures/README.md`. **`update_figures/` is gitignored — never commit or
share it.**

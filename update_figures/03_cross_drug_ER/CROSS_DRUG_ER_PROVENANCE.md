# Cross-drug exclusion-restriction diagnostic — provenance

## Lineage

| Item | Path |
|---|---|
| **Original (provenance) script** | `scripts/post_unblinded/07_crossdrug_iv_overid.R` |
| Original output table (unchanged) | `results/post_unblinded/crossdrug_iv_instrument_doses.csv` |
| Original figure (unchanged) | `results/post_unblinded/figures/fig_crossdrug_iv_overid.png` |
| **Latest replacement — data + models** | wrote `cross_drug_ER_points_*`, `cross_drug_ER_model_summary.csv`, `cross_drug_ER_filter_sensitivity_summary.csv`, `cross_drug_ER_ratio_summary.csv`, `cross_drug_ER_leave_one_drug_out.csv` |
| **Latest replacement — figures (this script)** | `scripts/blinded_named_window/sensitivity/s08_cross_drug_ER_figures.R` |
| Shared figure style | `scripts/blinded_named_window/sensitivity/_sens_common.R` (`theme_sens`, `save_dual`) |
| Source data (frozen) | `results/blinded/02_cell_table.rds` |
| Decode key (internal labels only) | `.atpmm_private/keys/01_unblinding_key_compounds.csv` |

The original script / table / figure under `results/post_unblinded/` and
`results/figures/` were **NOT** modified or overwritten.

## Git SHA

```
git rev-parse HEAD
cb74bc72fd0aac3952e00334622c2311defe7a94
```

## Generated files

Each stem is written as **`.png` + `.svg`** (300 dpi) to BOTH:
- public blinded: `results/blinded_named_window_single_cell/sensitivity/cross_drug_exclusion_restriction/`
- internal real-name: `internal_unblinded_review_package/cross_drug_exclusion_restriction/`

| # | File stem (.png + .svg) | Public labels | Internal labels |
|---|---|---|---|
| 1 | `figS_cross_drug_ER_ATeam_to_morphology` | Instrument_A..D | real instrument names |
| 2 | `figS_cross_drug_ER_ATeam_to_morphology_dose_labels` | Instrument_A..D | real instrument names |
| 3 | `figS_cross_drug_ER_faceted_by_drug` | Instrument_A..D | real instrument names |
| 4 | `figS_cross_drug_ER_filter_sensitivity_grid` | Instrument_A..D | real instrument names |
| 5 | `figS_cross_drug_ER_leave_one_drug_out` | Instrument_A..D | real instrument names |
| 6 | `figS_cross_drug_ER_ratio_spread` | Instrument_A..D | real instrument names |
| 7 | `figS_named_window_ER_analogue_ATeam_to_morphology` | Window_002 / Window_003 | real compound + regime |
| 8 | `figS_cross_drug_ER_endpoint_family_small_multiples` | Window_002 / Window_003 | real compound + regime |

Also written: `SESSIONINFO_figures.txt` (public dir).

Verification (this run): public dir is grep-clean of all decode-key real names;
each PNG has a matching SVG (8 + 8 per directory); main-figure subtitle numbers
match `cross_drug_ER_model_summary.csv` and `cross_drug_ER_ratio_summary.csv`
exactly (slope 0.071 / p 0.284; Pearson -0.23; Spearman 0.21; heterogeneity
F 38.22 / p 6.7e-09; ratio spread 91x).

## Deviations from the original plot (`fig_crossdrug_iv_overid.png`)

1. **Language / framing.** "ATP effect / ATP -> morphology mediation test" ->
   "**ATeam reporter signal**" and "**exclusion-restriction diagnostic**" with a
   "**through-origin slope**". All causal/mediation/direction and MIC negative-control
   "verdict" language removed; framing is **descriptive / hypothesis-generating**.
2. **Blinding.** Real drug names (and the vehicle/instrument identities) -> generic
   **Instrument_A..D** in every public figure. Real names appear only in the
   gitignored internal copies, as labels.
3. **Data source.** Recomputed from the frozen blinded single-cell table
   `results/blinded/02_cell_table.rds` (`A_level`, `M_level`) rather than
   `MetaData/chronic-single-cell_objects.csv` (`atp_median`, `morph_med_ecc`). The
   **per-plate-matched standardization vs the vehicle baseline is identical**
   in construction to the original.
4. **Headline heterogeneity statistic.** Original headline was slope-homogeneity
   *given drug intercepts* (F ~ 2.56, p ~ 0.09). The replacement headline is the
   **through-origin slope-heterogeneity** test (4 drug-specific through-origin
   slopes vs 1 common; F = 38.22, p = 6.7e-09). The legacy statistic is retained as
   a provenance cross-check (`C_legacy_overid_slope_homogeneity`, reproduces
   ~2.56 / 0.087).
5. **Ratio-spread definition.** Original spread = max/min of per-instrument
   morph-per-ATP at each instrument's largest |ATP| move. Replacement spread =
   **q90/q10 of `|ecc_sd|/|a_sd|`** across usable dose levels with a safe denominator
   (`|a_sd| >= 0.1`) = 91x. Both are flagged **descriptive only**.
6. **New companion figures** (not in the original single plot): dose-labelled,
   faceted-by-drug, filter-sensitivity grid, leave-one-drug-out, ratio-spread, the
   named-window bridge analogue, and the endpoint-family small multiples. The bridge
   figure does **not** replace the named-window primary local-slope-space figure
   (`fig02`).
7. **Style / export.** Locked `_sens_common.R` theme, light-grey panel, dual
   **SVG + PNG at 300 dpi** (original was a single 150-dpi PNG).

## sessionInfo()

```
R version 4.5.2 (2025-10-31)
Platform: x86_64-pc-linux-gnu
Running under: Debian GNU/Linux 12 (bookworm)

Random number generation:
 RNG:     L'Ecuyer-CMRG
 Normal:  Inversion
 Sample:  Rejection
 (script seed: set.seed(20260630L))

other attached packages:
[1] ggrepel_0.9.6     ggplot2_4.0.1     data.table_1.18.0

loaded via a namespace (and not attached):
 vctrs_0.6.5  svglite_2.2.2  cli_3.6.5  rlang_1.1.7  generics_0.1.4
 textshaping_1.0.4  S7_0.2.1  glue_1.8.0  labeling_0.4.3  ragg_1.5.0
 scales_1.4.0  grid_4.5.2  tibble_3.3.0  lifecycle_1.0.5  compiler_4.5.2
 dplyr_1.1.4  RColorBrewer_1.1-3  Rcpp_1.1.0  pkgconfig_2.0.3
 systemfonts_1.3.1  farver_2.1.2  R6_2.6.1  tidyselect_1.2.1  pillar_1.11.1
 magrittr_2.0.4  tools_4.5.2  withr_3.0.2  gtable_0.3.6
```

Full capture: `SESSIONINFO_figures.txt` in this directory.

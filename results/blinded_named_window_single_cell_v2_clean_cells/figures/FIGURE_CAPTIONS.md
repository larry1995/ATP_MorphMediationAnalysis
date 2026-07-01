# v2 Clean-Cells Figure Captions

All figures are blinded (Compound_NN / Window_NNN / Plate_NN), exported as PNG (300 dpi) and SVG.
A = ATeam FRET reporter signal (per-cell Winsorized mean P1-P99 of ATeam-Subcellular pixel values);
M = mitochondrial morphology. Every figure is DESCRIPTIVE, blinded co-response — **not causal
mediation** — and the ATeam reporter-signal sign is a mathematical property only (never given a
biological ATP up/down interpretation).

- **fig01_conclusion_heatmap_v2_clean_cells** — Named-window conclusion matrix: per blinded window,
  A response, M (eccentricity) response, dose co-movement, slope-ratio reportability, and the L0-L4
  evidence level.
- **fig02_ATeam_x_morphology_slope_space_v2_winsorized_mean** — Slope-space for the primary family
  `A_winsor_mean_to_M_ecc_winsor_mean`: x = ATeam local dose-response slope b_A, y = eccentricity
  slope b_M; colour = evidence level, shape = same/opposite mathematical sign, transparency = ratio
  withheld.
- **fig02b_ATeam_x_entropy_slope_space_v2** — Same slope-space for the new
  `A_winsor_mean_to_thickness_entropy_winsor_mean` (intramitochondrial-thickness normalized-share-
  entropy) family.
- **fig03_Level3_dose_curves_by_plate_v2** — Replicated per-plate dose-response curves (points =
  wells, lines = per-plate median) of ATeam and eccentricity behind the two Level-3 coordinated-
  co-response windows.
- **fig03b_entropy_dose_curves_by_plate_v2** — ATeam and intramitochondrial-thickness entropy dose
  curves by dose and plate.
- **fig04_heterogeneity_transition_v2_winsorized_variance** — Location (Winsorized-mean level) vs
  cell-to-cell variance across dose, for ATeam and eccentricity, per window.
- **fig04b_within_cell_variance_extension_v2** — Raw within-cell variance endpoints (spatial
  variation inside each cell, aggregated to the well by Winsorized mean) vs dose — kept distinct from
  cell-to-cell spread.
- **fig05_within_well_Spearman_association_v2** — Within-well single-cell Spearman association (ATeam
  vs eccentricity, ATeam vs thickness entropy) by dose. Within-well correlation is a benchmark, NOT
  dose-response coupling.
- **fig06_QC_gate_sensitivity_heatmap_v2** — Strict-gate pass/fail matrix per window (denominator
  strength, plate consistency, one-slope adequacy, retention, saturation, not-multi-regime), with
  ratio reportability shown as an OUTCOME, not a gate.
- **figS01_v2_vs_v1_result_comparison_heatmap** — Evidence level per named window under v1
  (median/MAD) vs v2 (Winsorized mean / variance) feature profiles.
- **figS02_v2_feature_profile_sensitivity_slope_space** — ATeam x morphology slope-space overlaying
  v1 median/MAD, v2 Winsorized-mean, and v2 entropy profiles.
- **figS03_cross_window_effect_space_v2** — Cross-window effect-space vs vehicle (standardized): x =
  standardized ATeam effect vs vehicle (vehicle-SD units), y = standardized eccentricity / entropy
  effect; point = plate x dose; size = retention; facet = endpoint family.

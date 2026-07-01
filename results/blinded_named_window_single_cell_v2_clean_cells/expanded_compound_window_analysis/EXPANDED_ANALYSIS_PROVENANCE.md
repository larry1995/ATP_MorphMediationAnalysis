# Expanded Analysis - Provenance

- Git commit (HEAD): `e3ac5be8fef92e1e0ec53d9443d2ece7053f39be`  (working tree has uncommitted expanded-analysis files)
- Run timestamp: 2026-07-01 14:00:59 PDT  (provenance only; the data CSV outputs are deterministic and timestamp-free)
- Feature profile: `v2_clean_cells_winsorized_mean_variance_entropy`

## Input file MD5 hashes
- MetaData/chronic_v2.csv: `cd577c015d1fcf31feb02aa6f0cb6388`
- MetaData/chronic_v2_objects.csv: `e85035c927f994a20d998e991be98d71`
- MetaData/chronic_v2_categories.csv: `c511ae67f18dec4d824852485c282d5e`

## Scripts (relative to repo root)
- scripts/blinded_named_window/_exp_common.R
- scripts/blinded_named_window/exp_01_manifest_and_availability.R
- scripts/blinded_named_window/exp_02_effect_space.R
- scripts/blinded_named_window/exp_03_models.R
- scripts/blinded_named_window/exp_04_figures.R
- scripts/blinded_named_window/exp_05_qc_figures.R
- scripts/blinded_named_window/exp_06_internal_report_verify.R
- driver: scripts/blinded_named_window/exp_run_all.R

## Generated public file inventory (this README + provenance excluded)
- EXPANDED_ANALYSIS_PROVENANCE.md
- EXPANDED_Compound_017_INTERPRETATION.md
- expanded_compound_dose_availability.csv
- expanded_compound_name_resolution.csv
- expanded_effect_space_ATeam_vs_entropy_vs_DMSO_standardized.csv
- expanded_effect_space_cell_to_cell_spread_vs_DMSO_standardized.csv
- expanded_effect_space_Compound_017_full_vs_high_summary.csv
- expanded_effect_space_distance_to_common_line.csv
- expanded_effect_space_level_vs_DMSO_standardized.csv
- expanded_effect_space_model_summary.csv
- expanded_effect_space_ratio_summary.csv
- expanded_effect_space_window_slope_summary.csv
- EXPANDED_FINAL_CHECKS.md
- expanded_QC_relaxation_ladder.csv
- expanded_window_local_slopes_and_gates.csv
- expanded_window_manifest.csv
- EXPANDED_WORK_REPORT.md
- figures/figS00_expanded_compound_window_inclusion_map.png
- figures/figS00_expanded_compound_window_inclusion_map.svg
- figures/figS01_expanded_effect_space_full_range_ATeam_vs_morphology_dose_labels_all.png
- figures/figS01_expanded_effect_space_full_range_ATeam_vs_morphology_dose_labels_all.svg
- figures/figS01_expanded_effect_space_full_range_ATeam_vs_morphology_dose_labels_key.png
- figures/figS01_expanded_effect_space_full_range_ATeam_vs_morphology_dose_labels_key.svg
- figures/figS01_expanded_effect_space_full_range_ATeam_vs_morphology_no_lines_dose_labels.png
- figures/figS01_expanded_effect_space_full_range_ATeam_vs_morphology_no_lines_dose_labels.svg
- figures/figS01_expanded_effect_space_full_range_ATeam_vs_morphology.png
- figures/figS01_expanded_effect_space_full_range_ATeam_vs_morphology.svg
- figures/figS02_Compound_017_full_vs_high_range_effect_space.png
- figures/figS02_Compound_017_full_vs_high_range_effect_space.svg
- figures/figS03_expanded_window_slope_space_full_vs_high.png
- figures/figS03_expanded_window_slope_space_full_vs_high.svg
- figures/figS04_expanded_key_window_dose_curves_by_plate.png
- figures/figS04_expanded_key_window_dose_curves_by_plate.svg
- figures/figS05_expanded_effect_space_ATeam_vs_thickness_entropy.png
- figures/figS05_expanded_effect_space_ATeam_vs_thickness_entropy.svg
- figures/figS06_expanded_heterogeneity_effect_space.png
- figures/figS06_expanded_heterogeneity_effect_space.svg
- figures/figS07_expanded_window_QC_gate_matrix.png
- figures/figS07_expanded_window_QC_gate_matrix.svg
- figures/figS08_expanded_QC_relaxation_ladder.png
- figures/figS08_expanded_QC_relaxation_ladder.svg
- README.md

## Deviations from the requested compound/window set
- Compound_009 / Compound_002 / Compound_016: full-range window ONLY (no high window defined), per the refined consolidated spec.
- 5 compounds excluded from the main consolidated set (legacy reference only).
- Compound_017 full range effectively spans its observed doses (missing {0.09} in the analysis-eligible set).

## Missing-dose warnings
- Compound_017: missing {0.09} (reported, not silently dropped). All other consolidated compounds have the full 9-dose grid.

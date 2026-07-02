# Expanded Analysis - Provenance

Reproducibility is anchored by the CONTENT HASHES below (input MD5 + pipeline-script MD5). This file is
DETERMINISTIC: no git-HEAD SHA or timestamp is pinned (both are volatile and would make the committed
copy stale - HEAD at generation time is always the parent of the commit that contains this file). To
reproduce/verify: check out the code whose script hashes match, run `exp_run_all.R` on the hashed inputs.
- Feature profile: `v2_clean_cells_winsorized_mean_variance_entropy`

## Input file MD5 hashes
- MetaData/chronic_v2.csv: `cd577c015d1fcf31feb02aa6f0cb6388`
- MetaData/chronic_v2_objects.csv: `e85035c927f994a20d998e991be98d71`
- MetaData/chronic_v2_categories.csv: `c511ae67f18dec4d824852485c282d5e`

## Pipeline script MD5 hashes (content-addressed code provenance)
- scripts/blinded_named_window/_exp_common.R: `925131390d13841643449f0a3006081f`
- scripts/blinded_named_window/exp_01_manifest_and_availability.R: `72ccb291bcfc7fccf714feb8927ef96d`
- scripts/blinded_named_window/exp_02_effect_space.R: `8b5a7cf0a17dc612acf33bdda26570fd`
- scripts/blinded_named_window/exp_03_models.R: `57106332fa4da5367a8386620e522040`
- scripts/blinded_named_window/exp_04_figures.R: `d9f7baeb881a82d4cea6bf9a33d50399`
- scripts/blinded_named_window/exp_05_qc_figures.R: `849d20a21c0affdd947bdaff1461e01c`
- scripts/blinded_named_window/exp_06_internal_report_verify.R: `929f0139dbfe3d996a24183ee58a1ab9`
- scripts/blinded_named_window/exp_07_build_update_v2.R: `89515c50a3ee51aa6a7d9248e85c2150`
- scripts/blinded_named_window/exp_08_relaxation_and_dotplots.R: `84baa9ecc5ca78ec580b8f5509c3e2e0`
- scripts/blinded_named_window/exp_09_endpoint_families.R: `422aa9999d195f73b9bf3b1b20b31038`
- scripts/blinded_named_window/exp_run_all.R: `1b66aa643440c54e33e19c0a8ea29c82`

## Generated public file inventory (deterministic; provenance + FINAL_CHECKS meta-files excluded)
- ENDPOINT_FAMILY_COMPARISON_SUMMARY.md
- EXPANDED_Compound_017_INTERPRETATION.md
- expanded_compound_dose_availability.csv
- expanded_compound_name_resolution.csv
- expanded_effect_space_ATeam_vs_entropy_vs_DMSO_standardized.csv
- expanded_effect_space_ATeam_vs_fiber_length_vs_DMSO_standardized.csv
- expanded_effect_space_ATeam_vs_thickness_entropy_vs_DMSO_standardized.csv
- expanded_effect_space_cell_to_cell_spread_vs_DMSO_standardized.csv
- expanded_effect_space_Compound_017_full_vs_high_summary.csv
- expanded_effect_space_distance_to_common_line.csv
- expanded_effect_space_level_vs_DMSO_standardized.csv
- expanded_effect_space_model_summary_fiber_length.csv
- expanded_effect_space_model_summary_thickness_entropy.csv
- expanded_effect_space_model_summary.csv
- expanded_effect_space_ratio_summary.csv
- expanded_effect_space_window_slope_summary.csv
- expanded_endpoint_family_comparison_summary.csv
- expanded_limiting_gate_summary.csv
- expanded_moderate_relaxation_defensibility.csv
- expanded_QC_relaxation_definitions.csv
- expanded_QC_relaxation_ladder_fiber_length.csv
- expanded_QC_relaxation_ladder_thickness_entropy.csv
- expanded_QC_relaxation_ladder.csv
- expanded_qc_relaxation_thresholds.csv
- expanded_window_local_slopes_and_gates_fiber_length.csv
- expanded_window_local_slopes_and_gates_thickness_entropy.csv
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
- figures/figS09_evidence_level_dotplot_by_relaxation.png
- figures/figS09_evidence_level_dotplot_by_relaxation.svg
- figures/figS10_gate_evidence_dotplot.png
- figures/figS10_gate_evidence_dotplot.svg
- figures/figS11_limiting_gate_dotplot.png
- figures/figS11_limiting_gate_dotplot.svg
- figures/figS12_expanded_effect_space_ATeam_vs_fiber_length.png
- figures/figS12_expanded_effect_space_ATeam_vs_fiber_length.svg
- figures/figS13_expanded_window_slope_space_ATeam_vs_fiber_length.png
- figures/figS13_expanded_window_slope_space_ATeam_vs_fiber_length.svg
- figures/figS14_QC_gate_matrix_ATeam_vs_fiber_length.png
- figures/figS14_QC_gate_matrix_ATeam_vs_fiber_length.svg
- figures/figS15_QC_relaxation_ladder_ATeam_vs_fiber_length.png
- figures/figS15_QC_relaxation_ladder_ATeam_vs_fiber_length.svg
- figures/figS16_expanded_effect_space_ATeam_vs_thickness_entropy.png
- figures/figS16_expanded_effect_space_ATeam_vs_thickness_entropy.svg
- figures/figS17_expanded_window_slope_space_ATeam_vs_thickness_entropy.png
- figures/figS17_expanded_window_slope_space_ATeam_vs_thickness_entropy.svg
- figures/figS18_QC_gate_matrix_ATeam_vs_thickness_entropy.png
- figures/figS18_QC_gate_matrix_ATeam_vs_thickness_entropy.svg
- figures/figS19_QC_relaxation_ladder_ATeam_vs_thickness_entropy.png
- figures/figS19_QC_relaxation_ladder_ATeam_vs_thickness_entropy.svg
- INTRAMITO_THICKNESS_COLUMN_DISCOVERY.md
- MODERATE_RELAXATION_DEFENSIBILITY.md
- QC_RELAXATION_AND_ENDPOINT_EXTENSION_QA.md
- QC_RELAXATION_EXPLANATION.md
- README.md

## Deviations from the requested compound/window set
- Compound_009 / Compound_002 / Compound_016: full-range window ONLY (no high window defined), per the refined consolidated spec.
- 5 compounds excluded from the main consolidated set (legacy reference only).
- Compound_017 full range effectively spans its observed doses (missing {0.09} in the analysis-eligible set).

## Missing-dose warnings
- Compound_017: missing {0.09} (reported, not silently dropped). All other consolidated compounds have the full 9-dose grid.

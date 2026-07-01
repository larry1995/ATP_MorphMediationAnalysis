# Expanded Compound/Window Analysis (v2 clean-cells) - README

Methods/sensitivity extension that CONSOLIDATES the compound/window set for the ATeam-morphology
co-response (effect-space / slope-space) diagnostics on the latest v2 clean-cell data. It is additive:
it never overwrites the strict named-window package or any frozen prior deliverable.

## Scientific posture (direction-neutral)
- A = ATeam reporter signal (a mathematical quantity, NEVER given an ATP up/down interpretation).
- M = mitochondrial morphology / structural-texture endpoint.
- These are DESCRIPTIVE co-response and proportional-local-coupling diagnostics. They do NOT establish
  drug->ATeam->morphology or drug->morphology->ATeam mediation, causal direction, or mechanism. Hypothesis-generating only.

## Inputs (exact files)
- `MetaData/chronic_v2.csv` (per-well), `MetaData/chronic_v2_objects.csv` (per-cell), `MetaData/chronic_v2_categories.csv` (decode index).
- Well-level summary: `../well_summary_v2_clean_cells.rds` (built by the strict v2 pipeline; not from /mnt/data).
- Input MD5 hashes + git SHA: see `EXPANDED_ANALYSIS_PROVENANCE.md`.

## Single source of truth (`expanded_window_manifest.csv`)
- 7 consolidated compounds, 13 windows. Every downstream table and figure filters from this manifest.
- Compounds (blinded): Compound_017, Compound_018, Compound_015, Compound_011, Compound_009, Compound_002, Compound_016.
- Windows: Compound_002 full; Compound_009 full; Compound_011 full + high(3-10); Compound_015 full + low(0.15-1) + high(1-3); Compound_016 full; Compound_017 full + high(3-10); Compound_018 full + low(0.3-1) + high(1.5-10).
- Compounds dropped from the prior expanded set are legacy reference only; real names live in the internal package.

## Feature definitions (v2 clean-cells profile: Winsorized mean / variance / entropy)
- A_level = Winsorized mean P1-P99 of pixel values in ATeam Subcellular (per cell), aggregated to well level.
- M_ecc_level = Winsorized mean P1-P99 of eccentricity in Morph Subcellular.
- cell-to-cell spread = variance of the per-well single-cell distribution of A_level / M_ecc_level (differences BETWEEN cells in a well).
- within-cell variance = variance of pixel/eccentricity values INSIDE each cell (spatial), then averaged to well level.
- Entropy endpoint = Winsorized mean P1-P99 of the normalized-share entropy of intramitochondrial thickness (mean form ONLY; entropy median/MAD are never used as a primary endpoint or in a primary figure).

## Standardization (plate-matched vs DMSO)
- For endpoint E and plate p: ref_p = mean over that plate's DMSO main-vehicle wells; sd_p = SD over those DMSO wells.
- Per treated well: raw effect = E_well - ref_p; standardized effect = (E_well - ref_p) / sd_p.
- a_sd = mean standardized ATeam effect over the window x dose wells; ecc_sd = same for eccentricity; entropy_sd likewise.
- This matches the strict v2 effect-space standardization exactly (see `../effect_space_level_vs_vehicle_standardized_v2.csv`).

## Diagnostic models
- (A) common through-origin descriptive slope: ecc_sd ~ 0 + a_sd (the dashed line).
- (B) free-intercept association: ecc_sd ~ a_sd.
- (C) compound/window-specific through-origin slopes (ecc_sd ~ 0 + a_sd within each window).
- (D) Pearson + Spearman across dose points.
- (E) morphology/ATeam effect ratio spread, only where |a_sd| >= 0.5 (safe denominator).
- Local dose-response slopes b_A, b_M and the strict QC gates use well-level lm(E ~ log10(dose) + plate).

## Required compounds Compound_017 and Compound_016 analyzability
- Compound_017: full-range analyzable = TRUE (available doses 0.15;0.30;0.50;1.00;1.50;3.00;5.00;10.00; 0.09 uM absent -> reported, not silently dropped); 3-10 uM high-range analyzable = TRUE. BOTH ran.
- Compound_016: full-range analyzable = TRUE. Added at full dose range and ran successfully.

## How to read the dashed common line
- The dashed line is a DESCRIPTIVE common through-origin fit across compounds. Proximity to it is a diagnostic for a
  shared proportional relationship - it is NOT evidence of mediation, causal direction, or mechanism.
- Here the shared line is weak (slope -0.249, centered R2 -0.37; it shifts to -0.714 when Compound_017 is excluded): no single strong shared proportional line.

## Recommended figures / blinding / non-causal statement
- Recommended main-text figures and the full/high interpretation rules are in `EXPANDED_WORK_REPORT.md`.
- This folder is PUBLIC and name-free (blinded ids). Real compound names appear ONLY in the gitignored
  `internal_unblinded_review_package/expanded_compound_window_analysis/` copies, as labels that never change any
  threshold, window, gate, or conclusion.
- Nothing here establishes causal mediation or direction; the strongest reportable claim is proportional LOCAL
  coupling (Evidence Level 4) within a window, which is descriptive and hypothesis-generating, not mechanistic.

# v2 Clean-Cells Rebuild — Work Report

Descriptive, blinded single-cell ATeam(A) × morphology(M) **co-response** analysis rebuilt on the v2
clean-cell input freeze with Winsorized-mean / variance / entropy endpoints. This is **not** causal
mediation; the ATeam reporter-signal sign is a mathematical property only. The v1 deliverable is
frozen and untouched.

## 1. Input & provenance
- Source of truth: `/opt/GitHub/ATP_MorphMediationAnalysis/MetaData/` (no `/mnt/data` paths in code).
- Files used (underscore names; the spec's space-separated names do not exist on disk):
  `chronic_v2.csv` (720 well rows), `chronic_v2_objects.csv` (492,731 object/cell rows),
  `chronic_v2_categories.csv` (218 condition rows). sha256 in `INPUT_FILE_HASHES.txt`.
- Git SHA at run time: `f961b3e86c87043e6eb2803037ba54a95ccc69ef` (working tree dirty).
- v2 has 492,731 cells vs v1's 538,455 — consistent with cleaner cell definitions; 720 wells / 3
  plates / 218 conditions unchanged. Full detail: `V2_INPUT_PROVENANCE.md`.

## 2. Column mapping
- All 12 required v2 endpoint source columns found **verbatim** in `chronic_v2_objects.csv`
  (Winsorized-mean level + Variance dispersion for ATeam pixels, eccentricity, fiber length,
  ln(area), and intramitochondrial-thickness normalized-share-entropy; plus `Each of eccentricity in
  Cells`, `Each of area in Cells`).
- Entropy primary = Winsorized mean; entropy **median/MAD excluded** from every primary endpoint,
  table, and figure (hard guard `assert_no_entropy_median_mad`; verified in `V2_FINAL_CHECKS.md`).

## 3. Join / integrity
- Objects joined to well metadata by `row_id`; `row_id` unique in the well file (1:1); no row
  multiplication; composite `(well_id, object_id)` unique across all 492,731 rows.
- v2 `row_id → (plate, condition, compound-on-axis, dose)` was **verified to match v1's assignment
  for all 720 wells** before reusing v1's blinded manifest, so `Compound_NN`/`Plate_NN` labels are
  identical to v1 (comparison validity).
- Feature QC: missing/non-finite per feature ≤ 20 / 492,731 (negligible); all variance features
  non-negative; A_level within the 2.9 reporter ceiling (0.006% of cells at ceiling → **0
  saturation-accum-flagged wells**); entropy compressed in [0.915, 1.0] per cell.

## 4. Strict v2 result (primary = ATeam × eccentricity, Winsorized-mean level)
- All **10/10** named windows represented; **no missing doses** vs the v1 grid.
- Evidence levels: **L4 = 0, L3 = 2** (Window_002, Window_003), L2 = 7, L1 = 1, L0 = 0.
- **Reportable slope ratios (primary family): 0.** No window reaches proportional local coupling.
- Coupling classes (central family): 4 × coordinated_opposite_direction_ratio_withheld,
  2 × coordinated_same_direction_ratio_withheld, 3 × M_dominant, 1 × A_dominant.
- Entropy endpoint (new, secondary): nominal entropy dose slope in 8/10 windows; A×entropy joint
  co-response in 5/10; **1 window (Window_002) passes all strict gates → `proportional_same_direction`
  on the entropy axis** — small-magnitude, exploratory, NOT elevated to the primary ladder
  (see `V2_RESULT_CHANGE_SUMMARY.md`).
- Heterogeneity: cell-to-cell variance responds to dose in A = 7, eccentricity = 9, entropy = 7
  windows; heterogeneity-without-mean-shift in A = 1, eccentricity = 1, entropy = 2.
- Within-well single-cell association (a benchmark, not coupling): median Spearman ≈ 0.08 (A–ecc) and
  ≈ −0.03 (A–entropy); 8/10 windows "no within-well association" for A–ecc, 10/10 for A–entropy —
  i.e. near-zero cell-by-cell coupling, as expected.

## 5. Comparison to v1
- **Strict primary conclusion: UNCHANGED.** v1 and v2 both give 0 windows at L4 and 0 reportable
  primary slope ratios; the same two windows (Window_002, Window_003) are L3 in both.
- Per-window evidence level: 9/10 unchanged; Window_001 drops L2 → L1 under the Winsorized-mean level.
- The two coordinated-co-response windows are **robust** to the median→Winsorized-mean/variance
  feature change and cleaner cells. Full per-window × endpoint-family detail:
  `v2_vs_v1_conclusion_comparison.csv`; narrative: `V2_RESULT_CHANGE_SUMMARY.md`.

## 6. Figures
12 figures, each PNG (300 dpi) + SVG (svglite): fig01–fig06, fig02b, fig03b, fig04b, figS01–figS03.
Readable typography, wrapped left-aligned captions, no clipping, no causal / ATP-production-depletion
wording. Captions: `figures/FIGURE_CAPTIONS.md`.

## 7. Blinding
- Public v2 outputs are name-free (surrogate `well_id`, blinded `Compound_NN` / `Window_NNN` /
  `Plate_NN`); a deny-scan runs before every public write and a final sweep found **0 real-name /
  structural tokens across 35 public text files**.
- Real compound/window names appear ONLY as label columns in
  `internal_unblinded_review_package/` (gitignored); a label-invariance assertion confirms real
  names never altered any data column.
- The v1 frozen deliverable is untouched (a firewall blocks any v2 write into it).

## 8. Reproduce
```
Rscript scripts/blinded_named_window/v2_run_all.R            # honors --root= / ATPMM_ROOT
```
Stages: `v2_01_build_cell_table` → `v2_02_build_well_summary` → `v2_03_named_window_analysis` →
`v2_04_heterogeneity` → `v2_05_figures` → `v2_06_compare_to_v1` → `v2_07_internal_unblinded` →
`v2_08_verify`. Config: `_feature_config_v2_clean_cells.R`; shared machinery: `_v2_common.R`.

## Interpretation (final)
Using the cleaner v2 cell definitions from MetaData and Winsorized-mean / Variance endpoint choices,
the analysis updates the ATeam reporter–morphology and ATeam reporter–intramitochondrial-thickness-
entropy co-response assessment. The strict result remains descriptive and non-causal. Co-response,
nonproportionality, and heterogeneity changes can inform mechanism-of-action hypotheses, but they do
not establish causal direction or mediation. Level 5 (causal mediation / direction) is not assignable
from this replicated cross-sectional dose-response design.

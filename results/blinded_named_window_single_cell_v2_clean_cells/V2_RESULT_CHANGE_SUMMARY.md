# v2 Clean-Cells vs v1: Result Change Summary

Feature profile `v2_clean_cells_winsorized_mean_variance_entropy`. v1 = frozen median/MAD deliverable; v2 = Winsorized-mean/variance + entropy on cleaner cells.
This compares descriptive, blinded co-response conclusions. Neither version establishes causal mediation or direction.

## Headline
- **Strict primary conclusion: UNCHANGED.** v1 and v2 both reach **0 windows at Level 4** (proportional local coupling) and **0 reportable slope ratios**.
- **Level-3 (coordinated dose-associated co-response) windows:** v1 = {Window_002, Window_003}; v2 = {Window_002, Window_003}.
- **Evidence-level movement across the 10 windows:** 9 unchanged, 0 up, 1 down.
- **Slope ratios that became reportable under v2:** 1.
- **New entropy endpoint:** 5 window(s) show an ATeam x intramitochondrial-thickness-entropy joint dose co-response candidate (an axis v1 did not measure).

## Per-window evidence level
| Window | Compound | v1 level | v2 level | change |
|---|---|---|---|---|
| Window_001 | Compound_018 | 2 | 1 | -1 |
| Window_002 | Compound_018 | 3 | 3 | = |
| Window_003 | Compound_015 | 3 | 3 | = |
| Window_004 | Compound_015 | 2 | 2 | = |
| Window_005 | Compound_009 | 2 | 2 | = |
| Window_006 | Compound_011 | 2 | 2 | = |
| Window_007 | Compound_014 | 2 | 2 | = |
| Window_008 | Compound_022 | 2 | 2 | = |
| Window_009 | Compound_022 | 2 | 2 | = |
| Window_010 | Compound_012 | 2 | 2 | = |

## Interpretation
The two coordinated-co-response windows (Window_002, Window_003) are robust to the median->Winsorized-mean/variance change and cleaner cells, and remain L3 with the slope ratio withheld by the QC gates. No window crosses into proportional local coupling (L4) in either version, so the **strict descriptive conclusion is unchanged**: coordinated dose-associated co-response for a small number of windows, and no evidence rising to replicated proportional coupling or to causal mediation/direction.

The Winsorized-mean level and variance endpoints move individual slope magnitudes (see `v2_vs_v1_conclusion_comparison.csv`, `figS02`), and the new intramitochondrial-thickness-entropy endpoint adds a texture axis with several co-response candidates, but these inform mechanism-of-action hypotheses only; they do not establish causal direction or mediation, and the ATeam reporter-signal sign is never given a biological up/down (ATP made or depleted) interpretation.

## Intramitochondrial-thickness entropy endpoint (new in v2 - EXPLORATORY, secondary)
The entropy endpoint is highly **compressed** (well-level Winsorized mean ~0.981-0.992), so it is a low-noise texture axis: a nominal entropy dose slope (|t|>=2) is present in **8 of 10** windows.
On the ATeam x entropy axis, **5 of 10** windows show a joint A+entropy dose co-response, and the strict gates are all met (bounded Fieller, denominator strength, one-slope adequacy, plate consistency, leave-one-plate stability, retention, saturation) for **Window_002**, flagged `proportional_same_direction`.
**Caveat (read carefully):** the entropy *magnitude* change is minuscule in absolute terms (the entropy slope is ~0.002 per log10 dose against a full well-level range of ~0.011), so the entropy proportional-coupling flag is a **small-magnitude, low-noise, hypothesis-generating** signal. It is a SECONDARY/exploratory endpoint and is deliberately **NOT** elevated to the primary eccentricity evidence ladder (the same window remains L3 on the primary eccentricity axis, slope ratio withheld). It remains descriptive co-response, not causation, mediation, or direction.

Likely change drivers per window x family are in `likely_change_driver` (values: cleaner_cell_definition, winsorized_mean_feature_choice, variance_feature_choice, entropy_endpoint_new, none_stable_across_feature_change).

# Expanded per-compound effect-space interpretation (focus compound: Compound_017)

Interpretation of every compound shown in the expanded graphs (figS01-figS08), read directly from the
effect-space / model / gate / ladder / distance CSVs (data-driven, never hand-typed). Descriptive co-response
only: ATeam = reporter signal (a mathematical quantity, never given an ATP up/down interpretation). Positions
and slopes are effect-space diagnostics, NOT proportional coupling, causation, mediation, or direction.

## Common line (context for every compound)
- Common through-origin (dashed) line slope **-0.249**. The PROPORTIONAL (through-origin) fit is weak: centered R2=-0.37 (worse than the mean); the raw Pearson r=-0.56 is only moderate and is NOT proportional - so there is no strong shared proportional line. Note: `through_origin_r2_uncentered` in the model CSV is R's no-intercept R^2, inflated by distance from the origin - NOT a goodness-of-fit.
- Excluding Compound_017 the slope shifts to **-0.714** (a -0.466 leverage change): its A-dominant, near-flat trajectory partly defines the shallow line.
- Windows reaching Level 4 under STRICT gates: **0** {none}; only under relaxation: **6** {Compound_011_full, Compound_011_high, Compound_015_full, Compound_015_low, Compound_018_full, Compound_018_high}.
- Strong-responder tier uses QC-passing leverage (max|a_sd|>=10 on retention-passing doses): {Compound_011, Compound_017, Compound_018}. The boundary is a close call (Compound_011 sits near 10.7); note figS01 plots ALL doses, including retention-failing ones.

## Focus compound: Compound_017
- Full-range slope **0.036**; 3-10 uM slope **0.042**. Strong ATeam decrease (largest |a_sd|, up to ~60, retention-passing) with a WEAK eccentricity response (|t|<2 full range; slightly stronger in the 3-10 uM sub-range).
- Among the QC-passing strong movers it is close to (not the closest to) the dashed line (strong-tier rank 2 of 3; overall rank 5/7), and it has by far the largest leverage - so its closeness is a high-leverage effect, not proportional coupling.

**Verdict.** 
Compound_017 sits CLOSE to the common through-origin line; reproducing the V1 observation - though it is NOT uniquely closest: among the QC-passing strong movers (max|a_sd|>=10 on retention-passing doses) Compound_011 is marginally closer. That proximity is driven by (i) a WEAK morphology response - eccentricity dose-slope is small and not significant on the full range (|t|<2), slightly stronger in the 3-10 uM sub-range - and (ii) HIGH LEVERAGE: Compound_017 has BY FAR the largest standardized ATeam effect (|a_sd| up to ~60, retention-passing), so its near-flat trajectory partly DEFINES the shallow common line. It is therefore A-dominant / near-threshold, not a confirmed proportional-coupling compound: under strict gates it stays at Level 1 (full and 3-10 uM) and never reaches Level 4 even under unsafe relaxation. This remains descriptive co-response, not proportional coupling, causation, mediation, or direction.

## All compounds shown in the graphs (ordered by ATeam leverage)
### Compound_017  — windows: full + high(3-10)
- full-range effect-space slope **0.036** (centered R2=0.37, Pearson r=0.65, free-slope p=0.08); 3-10 uM slope **0.042**.
- Reporter leverage max|a_sd| = **61.5** (all doses) / **60.2** (QC-passing); morphology max|ecc_sd| = **3.6**; mean distance to common line = **7.54**. STRONG reporter responder (QC-passing |a_sd|>=10).
- Strict evidence level **L1** (full window); reaches proportional local coupling (Level 4) under strict gates: **no** (first ladder level reaching L4: never).
- Character: **ATeam-dominant (large reporter shift, limited eccentricity change)**. Descriptive co-response only; not proportional coupling, mediation, or direction.

### Compound_015  — windows: full + low(0.15-1) + high(1-3)
- full-range effect-space slope **-0.748** (centered R2=-0.32, Pearson r=-0.63, free-slope p=0.07); 1-3 uM slope **-0.730**; 0.15-1 uM slope **2.893**.
- Reporter leverage max|a_sd| = **35.4** (all doses) / **5.9** (QC-passing); morphology max|ecc_sd| = **32.6**; mean distance to common line = **13.44**. weak/near-origin on QC-passing doses. (all-dose leverage rests on retention-failing doses; on QC-passing doses it is 5.9, BELOW the >=10 strong tier)
- Strict evidence level **L1** (full window); max across this compound's windows: L3; reaches proportional local coupling (Level 4) under strict gates: **no** (first ladder level reaching L4: unsafe).
- Character: **morphology-dominant (large eccentricity shift, smaller reporter shift)**. Descriptive co-response only; not proportional coupling, mediation, or direction.

### Compound_018  — windows: full + low(0.3-1) + high(1.5-10)
- full-range effect-space slope **-1.134** (centered R2=-4.03, Pearson r=-0.91, free-slope p=0.00); 1.5-10 uM slope **-0.969**; 0.3-1 uM slope **-2.536**.
- Reporter leverage max|a_sd| = **27.7** (all doses) / **27.7** (QC-passing); morphology max|ecc_sd| = **22.7**; mean distance to common line = **13.92**. STRONG reporter responder (QC-passing |a_sd|>=10).
- Strict evidence level **L3** (full window); reaches proportional local coupling (Level 4) under strict gates: **no** (first ladder level reaching L4: moderate).
- Character: **strong on BOTH axes (large reporter and eccentricity shift)**. Descriptive co-response only; not proportional coupling, mediation, or direction.

### Compound_011  — windows: full + high(3-10)
- full-range effect-space slope **0.970** (centered R2=0.74, Pearson r=0.87, free-slope p=0.00); 3-10 uM slope **1.036**.
- Reporter leverage max|a_sd| = **9.7** (all doses) / **10.7** (QC-passing); morphology max|ecc_sd| = **14.0**; mean distance to common line = **3.59**. STRONG reporter responder (QC-passing |a_sd|>=10).
- Strict evidence level **L1** (full window); reaches proportional local coupling (Level 4) under strict gates: **no** (first ladder level reaching L4: moderate).
- Character: **strong on BOTH axes (large reporter and eccentricity shift)**. Descriptive co-response only; not proportional coupling, mediation, or direction.

### Compound_002  — windows: full
- full-range effect-space slope **1.061** (centered R2=-0.02, Pearson r=0.30, free-slope p=0.44).
- Reporter leverage max|a_sd| = **4.4** (all doses) / **4.5** (QC-passing); morphology max|ecc_sd| = **5.3**; mean distance to common line = **4.64**. weak/near-origin on QC-passing doses.
- Strict evidence level **L1** (full window); reaches proportional local coupling (Level 4) under strict gates: **no** (first ladder level reaching L4: never).
- Character: **weak responder near vehicle (small shift on both axes)**. Descriptive co-response only; not proportional coupling, mediation, or direction.

### Compound_009  — windows: full
- full-range effect-space slope **1.208** (centered R2=-0.02, Pearson r=0.13, free-slope p=0.75).
- Reporter leverage max|a_sd| = **3.9** (all doses) / **3.9** (QC-passing); morphology max|ecc_sd| = **6.9**; mean distance to common line = **4.64**. weak/near-origin on QC-passing doses.
- Strict evidence level **L1** (full window); reaches proportional local coupling (Level 4) under strict gates: **no** (first ladder level reaching L4: never).
- Character: **weak responder near vehicle (small shift on both axes)**. Descriptive co-response only; not proportional coupling, mediation, or direction.

### Compound_016  — windows: full
- full-range effect-space slope **0.552** (centered R2=0.04, Pearson r=0.54, free-slope p=0.13).
- Reporter leverage max|a_sd| = **1.6** (all doses) / **1.6** (QC-passing); morphology max|ecc_sd| = **2.2**; mean distance to common line = **1.00**. weak/near-origin on QC-passing doses.
- Strict evidence level **L1** (full window); reaches proportional local coupling (Level 4) under strict gates: **no** (first ladder level reaching L4: never).
- Character: **weak responder near vehicle (small shift on both axes)**. Descriptive co-response only; not proportional coupling, mediation, or direction.

## What changed: through-origin R2 (previous UNCENTERED vs current CENTERED)
The reported through-origin R2 was changed from R's UNCENTERED no-intercept R2 (inflated by distance from the
origin - NOT a goodness-of-fit) to the honest MEAN-CENTERED R2 (variance explained vs the mean; negative = the
through-origin line fits worse than a flat mean). Slopes are UNCHANGED; the old value is retained in the model
CSV as `through_origin_r2_uncentered`. Rows ordered by current centered R2.

| Compound | Previous R2 (uncentered) | Current R2 (centered) | Pearson r | Free-slope p |
|---|---|---|---|---|
| Compound_011 | 0.81 | 0.74 | 0.87 | 0.003 |
| Compound_017 | 0.52 | 0.37 | 0.65 | 0.083 |
| Compound_016 | 0.14 | 0.04 | 0.54 | 0.133 |
| Compound_002 | 0.90 | -0.02 | 0.30 | 0.440 |
| Compound_009 | 0.78 | -0.02 | 0.13 | 0.747 |
| Compound_015 | 0.54 | -0.32 | -0.63 | 0.072 |
| Compound_018 | 0.76 | -4.03 | -0.91 | 0.001 |
| Common line (all 7) | 0.13 | -0.37 | -0.56 | 0.000 |

- Pearson r = raw linear correlation (independent of the through-origin constraint); free-slope p = slope significance when an intercept is allowed.
- Biggest inflation: Compound_018 (uncentered 0.76 -> centered -4.03). Strongest correlation that is NOT proportional: Compound_018 (Pearson r=-0.91 but centered R2=-4.03 - a real linear relationship that does not pass through the origin).
- Takeaway: the centered values confirm NO strong shared proportional line, consistent with the strict-gate result (no window reaches Level 4).

## Reading guide
- 'ATeam-dominant' = large standardized reporter shift with limited eccentricity change (near-vertical/horizontal trajectory).
- 'morphology-dominant' = large eccentricity shift with smaller reporter shift.
- Distance to the common line and Level-4 status come from `expanded_effect_space_distance_to_common_line.csv`,
  `expanded_window_local_slopes_and_gates.csv`, and `expanded_QC_relaxation_ladder.csv`.
- Nothing here asserts ATP up/down, mechanism, mediation, or causal direction.

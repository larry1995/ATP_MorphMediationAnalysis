# Expanded Compound/Window Analysis - Work Report

Methods/sensitivity extension consolidating the compound/window set for the coupling-style graphing on the
latest v2 clean-cell data. Does not overwrite the strict named-window package. Descriptive co-response only;
ATeam = reporter signal (never given an ATP up/down interpretation); no causal mediation or direction.

## Inputs
- MetaData files: `chronic_v2.csv`, `chronic_v2_objects.csv`, `chronic_v2_categories.csv` (see strict `INPUT_FILE_HASHES.txt`).
- Single source of truth: `expanded_window_manifest.csv` (7 consolidated compounds, 13 windows).

## Dose availability
- Compound_017: 8 doses available, missing {0.09}; full-range valid=TRUE, high(3-10) valid=TRUE.
- Compound_016: 9 doses, missing {NA}; full valid=TRUE.
- Compound_018, Compound_015, Compound_011, Compound_009, Compound_002: 9 doses each; full ranges valid.
- Compound_017 and Compound_016 present; the run FAILS LOUD if either is missing (they are not).

## Runs
- Compound_017 full AND 3-10 both ran successfully. Compound_016 full ran successfully.

## Effect-space diagnostics
- Common through-origin slope (all consolidated full-range): **-0.2486**. Proportional (through-origin) fit is weak: centered R2=-0.37 (worse than the mean); raw Pearson r=-0.56 is moderate but NOT proportional - no strong shared proportional line. (`through_origin_r2_uncentered` in the CSV is R's inflated no-intercept R^2, NOT a goodness-of-fit.)
- Compound_017 full slope: **0.0359**; 3-10 slope: **0.0421** (both flat).
- Is Compound_017 close to the dashed line? Strong tier is defined on QC-passing leverage (max|a_sd|>=10 on retention-passing doses): {Compound_011, Compound_017, Compound_018}. Compound_017 is close but NOT the closest (Compound_011 is) (strong-tier rank 2 of 3; overall rank 5/7). It has by far the largest leverage and a weak morphology response, so it partly defines the shallow line via leverage (see `expanded_effect_space_distance_to_common_line.csv`).
- Note: Compound_015's all-dose leverage (35.4) collapses to 5.9 on QC-passing doses (its high doses fail the 0.60 retention gate), so it is NOT counted in the strong tier despite its large excursion in figS01.
- Compound_017: strong ATeam decrease with a weak eccentricity response (A-dominant / near-threshold); morphology is slightly stronger in 3-10 uM than full range.

## Strict-gate outcomes across expanded windows
- Windows reaching **Level 4 under STRICT gates: 0** {none}.
- Windows reaching Level 4 **only under sensitivity relaxation: 6** {Compound_011_full, Compound_011_high, Compound_015_full, Compound_015_low, Compound_018_full, Compound_018_high}.
- Compound_017 (full and high): never reaches Level 4, even under unsafe relaxation (see `expanded_QC_relaxation_ladder.csv`).

## QC relaxation ladder - what it is and how to read it
The relaxation ladder (figS08 / `expanded_QC_relaxation_ladder.csv`) is a ROBUSTNESS PROBE, not a basis for a
stronger claim. It re-scores each window's highest evidence level under progressively WEAKER QC gates to show
how much QC one would have to give up before a window reaches Level 4 (proportional local coupling). A window
that reaches L4 ONLY under moderate/unsafe relaxation is evidence the coupling is NOT supported at strict QC -
reaching it there requires accepting low-retention wells, weaker ATeam slope-ratio denominators, and DROPPING
the adequacy tests (one-slope, plate-consistency, leave-one-plate-out) that separate real proportional coupling
from single-plate artifacts and curved responses. The REPORTED conclusion uses the STRICT gates only; using a
relaxed level to assert Level 4 would be QC-gaming and is explicitly avoided.

Level definitions (single source of truth = `expanded_QC_relaxation_definitions.csv`):

| relaxation | retention_min | ATeam denom \|t\| min | required adequacy checks | multi-regime allowed |
|---|---|---|---|---|
| strict (reported) | 0.60 | 3.2 | one_slope; plate; lopo; fieller; sat | FALSE |
| mild | 0.50 | 2.5 | one_slope; plate; fieller; sat | FALSE |
| moderate | 0.40 | 2.0 | fieller; sat | TRUE |
| large | 0.30 | 2.0 | fieller | TRUE |
| unsafe | 0.00 | 1.5 | fieller | TRUE |

- Under STRICT gates: **0** window(s) reach Level 4. Only under relaxation: **6** {Compound_011_full, Compound_011_high, Compound_015_full, Compound_015_low, Compound_018_full, Compound_018_high}.
- Takeaway: a window lighting up only at moderate/unsafe is a sensitivity artifact - it does NOT upgrade the conclusion.

## Warnings
- Compound_017 is an 8-dose compound (0.09 uM absent); full-range window effectively spans 0.15-10 uM (reported, not silently dropped).
- Low retention at top doses in several windows caps the strict ladder (see QC gate matrix figS07).
- The common through-origin PROPORTIONAL fit is weak (centered R2=-0.37, worse than the mean; raw Pearson r=-0.56, moderate but not proportional): compound responses are heterogeneous, not a single shared proportional line.

## QC relaxation and evidence-level dot plots
- Evidence levels are GATE-BASED, not p-value cutoffs. figS09 = evidence level by relaxation; figS10 = component
  gate evidence (statistical gates sized by |t|, non-probability gates fixed - no invented p-values); figS11 = the
  first gate blocking strict Level 4 per window. Tables: `expanded_qc_relaxation_thresholds.csv`,
  `expanded_moderate_relaxation_defensibility.csv`, `expanded_limiting_gate_summary.csv`.
- Moderate relaxation DROPS core adequacy gates (one-slope, plate, leave-one-plate, single-regime) -> moderate
  Level 4 is FRAGILE sensitivity only, not a defensible primary result. See `QC_RELAXATION_EXPLANATION.md` +
  `MODERATE_RELAXATION_DEFENSIBILITY.md`.

## Endpoint-family extension: fiber length and intramitochondrial thickness / entropy
- Mirrors the eccentricity effect-space / slope-space / gate-matrix / relaxation-ladder on the same manifest and
  strict gates for fiber length (figS12-figS15) and thickness ENTROPY (figS16-figS19; a true thickness-LEVEL
  endpoint does not exist - Case B, see `INTRAMITO_THICKNESS_COLUMN_DISCOVERY.md`). Entropy median/MAD excluded.
- Fiber length: no window reaches strict Level 4 (matches the accepted eccentricity result).
- Thickness ENTROPY: strict Level 4 at Compound_018_high (an ENDPOINT-SPECIFIC descriptive co-response result,
  separate from and NOT changing the accepted eccentricity result of 0). See `ENDPOINT_FAMILY_COMPARISON_SUMMARY.md`.

## Figures (PNG + SVG; blinded public + real-name internal)
- figS00 inclusion map; figS01 full-range effect-space; figS02 Compound_017 full-vs-high zoom; figS03 full-vs-high slope-space;
  figS04 dose curves by plate; figS05 entropy effect-space; figS06 heterogeneity effect-space; figS07 QC gate matrix; figS08 QC relaxation ladder.
- figS01 trajectory lines are DOSE-ORDERED (explicit segment table joining ascending concentration within each
  compound-window; a hard line-order audit fails the build otherwise - they are NOT reordered by x/y or label).
- figS01 variants: `_dose_labels_all` (every dose labelled), `_dose_labels_key` (Compound_017 + main spread movers),
  `_no_lines_dose_labels` (points + dose labels, no trajectory). Lines are ascending-dose guides, not fitted curves.
- Per-compound interpretation for ALL compounds shown: `EXPANDED_Compound_017_INTERPRETATION.md` (blinded public);
  a real-name-labelled copy lives in the gitignored internal package.

## Proposed main-paper set
- Main text: figS00, figS01, figS02, figS03, figS05 (entropy) or figS06 (heterogeneity), figS07.
- Supplement: figS04 dose curves, figS08 relaxation ladder, and remaining sensitivity/faceted plots.

## Interpretation
Compound_017 sits CLOSE to the common through-origin line; reproducing the V1 observation - though it is NOT uniquely closest: among the QC-passing strong movers (max|a_sd|>=10 on retention-passing doses) Compound_011 is marginally closer. That proximity is driven by (i) a WEAK morphology response - eccentricity dose-slope is small and not significant on the full range (|t|<2), slightly stronger in the 3-10 uM sub-range - and (ii) HIGH LEVERAGE: Compound_017 has BY FAR the largest standardized ATeam effect (|a_sd| up to ~60, retention-passing), so its near-flat trajectory partly DEFINES the shallow common line. It is therefore A-dominant / near-threshold, not a confirmed proportional-coupling compound: under strict gates it stays at Level 1 (full and 3-10 uM) and never reaches Level 4 even under unsafe relaxation. This remains descriptive co-response, not proportional coupling, causation, mediation, or direction.

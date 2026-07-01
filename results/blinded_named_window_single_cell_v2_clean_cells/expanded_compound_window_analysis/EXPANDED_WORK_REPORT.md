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
- Common through-origin slope (all consolidated full-range): **-0.2486** (R2=0.13 - weak; no strong shared line).
- Compound_017 full slope: **0.0359**; 3-10 slope: **0.0421** (both flat).
- Is Compound_017 close to the dashed line? Among STRONG responders (|a_sd|>=10) it is the **CLOSEST** (rank 1 of the strong movers; overall rank 5/7) - closer than Compound_018 / Compound_015. Its morphology response is weak and its ATeam leverage is largest, so it partly defines the shallow line (see `expanded_effect_space_distance_to_common_line.csv`).
- Compound_017: strong ATeam decrease with a weak eccentricity response (A-dominant / near-threshold); morphology is slightly stronger in 3-10 uM than full range.

## Strict-gate outcomes across expanded windows
- Windows reaching **Level 4 under STRICT gates: 0** {none}.
- Windows reaching Level 4 **only under sensitivity relaxation: 6** {Compound_011_full, Compound_011_high, Compound_015_full, Compound_015_low, Compound_018_full, Compound_018_high}.
- Compound_017 (full and high): never reaches Level 4, even under unsafe relaxation (see `expanded_QC_relaxation_ladder.csv`).

## Warnings
- Compound_017 is an 8-dose compound (0.09 uM absent); full-range window effectively spans 0.15-10 uM (reported, not silently dropped).
- Low retention at top doses in several windows caps the strict ladder (see QC gate matrix figS07).
- The common through-origin fit is weak (R2 ~ 0.13): compound responses are heterogeneous, not a single shared proportional line.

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
Compound_017 sits CLOSE to the common through-origin line among the strong-responding compounds (it is the closest of the strong movers, nearer than Compound_018 or Compound_015), which reproduces the V1 observation. But that proximity is driven by (i) a WEAK morphology response - eccentricity dose-slope is small and not significant on the full range (|t|<2), though ln(area) is weakly significant and the 3-10 uM eccentricity slope approaches significance - and (ii) HIGH LEVERAGE: Compound_017 has by far the largest standardized ATeam effect (|a_sd| up to ~60), so its near-flat trajectory partly DEFINES the shallow common line. It is therefore A-dominant / near-threshold, not a confirmed proportional-coupling compound: under strict gates it stays at Level 1 (full and 3-10) and never reaches Level 4 even under unsafe relaxation. Range-dependent: the morphology response is slightly stronger in 3-10 uM than full range. This remains descriptive co-response, not proportional coupling, causation, mediation, or direction.

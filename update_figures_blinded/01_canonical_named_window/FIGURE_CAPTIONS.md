# Figure captions — blinded named-window deliverable

## fig_ATeam_vs_morphology_local_slopes

One point per requested blinded named window. x-axis = local morphology (M) dose-response slope (bM); y-axis = local ATeam (A) dose-response slope (bA), both from the well-level `level_to_level` fit (A_level_median vs M_level_median). Error bars are +/-1 SE. Point colour = highest allowed conclusion class; point shape = whether the A and M slopes have the same or opposite mathematical sign; open symbols = the local slope ratio is WITHHELD by the QC gates (no window is reportable in this analysis once multi-regime and retention gates are enforced; a filled symbol would mark a reportable ratio). The grey diamond is the Compound_021 frozen carry-forward (original-gate, narrow window) shown for reference only.

Colour classes follow the requested palette (`proportional_local_coupling`, `coordinated_co_response`, `single_endpoint_response`, `indeterminate_or_QC_fragile`). In this deliverable only two classes are populated: two windows are `coordinated_co_response` (Level 3, ratio withheld) and the remaining eight fall in `indeterminate_or_QC_fragile` — these are windows capped at Level 2 simple-association, mostly by failed retention QC. No window reached `proportional_local_coupling` (Level 4).

**This plot summarizes descriptive replicated dose-response co-response. It does not establish causal mediation or direction.** Wells/plates are the experimental units; single cells contribute within-well distribution summaries only.

**"Level 5 (causal mediation / direction) is not assignable in this dataset"** means: the *kind* of data collected — a replicated cross-sectional dose-response screen — is **not suitable for establishing causal mediation or direction** (reading **B**). It does **not** mean that no causal mediation was found (reading A). The data neither establishes nor refutes mediation; the highest supported conclusion is descriptive co-response (and, only where all QC gates pass, approximately proportional local coupling - a level that NO named window in this deliverable reaches).

## fig_compound_window_conclusion_heatmap

One row per requested blinded window; columns = morphology response, ATeam response, heterogeneity-at-transition, within-well A-M coupling, slope-ratio reportability, and highest allowed conclusion. Same interpretation caveats as above: descriptive co-response only; Level 5 (causal mediation/direction) is not assignable because the dataset design cannot identify it, not because mediation was tested and found absent.

## fig_named_window_ATeam_x_morphology_y_slope_space

Slope-space analogue with **x = local ATeam reporter slope (bA), y = local morphology slope (bM)**. One point per requested blinded named window; Compound_021 (grey diamond) is a direct-question frozen carry-forward shown for reference only and is NOT counted in the 10-window denominator. Colour = highest allowed conclusion; shape = same vs opposite mathematical slope sign; open symbol = slope ratio withheld, filled = reportable (none reportable here). The two Level-3 windows are labelled.

Caption: "Blinded named-window slope-space summary. This plot summarizes descriptive replicated dose-response co-movement between ATeam reporter signal and morphology. It does not establish causal mediation or direction."

## fig_Level3_windows_dose_response_by_plate

The two Level-3 windows only. Rows = endpoint (ATeam reporter A_level median; morphology M_level median); columns = blinded window/compound. x = dose (log scale); points = wells; lines = plates. Raw well-median endpoint values are shown (panels have independent y-scales).

Caption: "These windows show coordinated dose-associated co-response, not proportional local coupling, because Level 4 gates were not met."

## fig_single_cell_heterogeneity_value_add

Windows whose `single_cell_added_value_class` indicates heterogeneity-reveals-transition. Cell-to-cell heterogeneity (per-well q90-q10 spread of A_level and of M_level) by dose and plate; points are plate-specific wells; cells are NOT pooled as treatment replicates.

Caption: "Single-cell data add value by revealing dose-modulated distributional heterogeneity. This is distinct from within-well cell-by-cell A-M coupling and does not identify causal mediation."

## fig_named_window_QC_retention_and_withhold_reasons

Rows = requested blinded windows; columns = retention QC, one-slope adequacy, denominator strength, Fieller bounded, multi-regime OK, ratio reportable. Each cell marks pass/fail (green = pass, red = fail). Explains why no named window reaches Level 4 proportional coupling under the stricter named-window gates: 'Ratio reportable' is FALSE for every window because at least one upstream gate fails.

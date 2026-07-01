# Blinded Named-Window Single-Cell Summary - v2 CLEAN CELLS

Feature profile `v2_clean_cells_winsorized_mean_variance_entropy`; seed `20260624`. Built from the v2 clean-cell input freeze (see `V2_INPUT_PROVENANCE.md`).
This is a public, blinded, DESCRIPTIVE co-response analysis - NOT causal mediation. It reuses the v1 blinded IDs so
`Compound_NN` labels are comparable to v1, but every threshold, window, gate, and classification is unchanged.

## Endpoint change vs v1
v1 used per-cell MEDIAN for level and MAD for dispersion. v2 uses per-cell **Winsorized mean P1-P99** for level, well-level
**variance** for dispersion, and adds an **intramitochondrial-thickness normalized-share-entropy** endpoint (Winsorized
mean primary; logit as bounded sensitivity). The ATeam reporter signal sign is treated as a mathematical property only.

## Conclusion ladder (Levels 0-4)
- **L0** no usable response - **L1** single-endpoint response - **L2** simple association / single-cell distributional signal
- **L3** coordinated dose-associated co-response (slope ratio withheld by QC gates)
- **L4** proportional local coupling (slope ratio reportable, ALL gates pass, not multi-regime, retention OK)
- **Level 5 (causal mediation / direction) is NOT assignable** in this replicated cross-sectional dose-response design.
  For every row, `causation_supported`, `mediation_supported`, `direction_identified` are literally FALSE.

**Evidence-level result (v2):** 0 window(s) reach L4, 3 reach L3, 0 reportable slope ratio(s), 6 window(s) with an entropy co-response candidate.

| Window | Compound | Regime (blinded) | Doses Used | Ratio Reportable | Evidence Level | Highest Allowed Conclusion |
|---|---|---|---|---|---|---|
| Window_001 | Compound_018 | low_range | 0.3;0.5;1.0 | no | 1 | single_endpoint_response |
| Window_002 | Compound_018 | high_range | 1.5;3.0;5.0;10.0 | no | 3 | coordinated_dose_associated_co_response |
| Window_003 | Compound_018 | full_range | 0.09;0.15;0.30;0.50;1.00;1.50;3.00;5.00;10.00 | no | 3 | coordinated_dose_associated_co_response |
| Window_004 | Compound_015 | low_range | 0.15;0.30;0.50;1.00 | no | 3 | coordinated_dose_associated_co_response |
| Window_005 | Compound_015 | mid_range | 1.0;1.5;3.0 | no | 2 | simple_association |
| Window_006 | Compound_015 | full_range | 0.09;0.15;0.30;0.50;1.00;1.50;3.00;5.00;10.00 | no | 2 | simple_association |
| Window_007 | Compound_011 | high3_range | 3;5;10 | no | 2 | simple_association |
| Window_008 | Compound_011 | full_range | 0.09;0.15;0.30;0.50;1.00;1.50;3.00;5.00;10.00 | no | 2 | simple_association |
| Window_009 | Compound_009 | full_range | 0.09;0.15;0.30;0.50;1.00;1.50;3.00;5.00;10.00 | no | 2 | simple_association |
| Window_010 | Compound_017 | full_range | 0.15;0.30;0.50;1.00;1.50;3.00;5.00;10.00 | no | 2 | simple_association |
| Window_011 | Compound_017 | high3_range | 3;5;10 | no | 2 | simple_association |
| Window_012 | Compound_016 | full_range | 0.09;0.15;0.30;0.50;1.00;1.50;3.00;5.00;10.00 | no | 1 | single_endpoint_response |
| Window_013 | Compound_002 | full_range | 0.09;0.15;0.30;0.50;1.00;1.50;3.00;5.00;10.00 | no | 2 | simple_association |

## Interpretation boundary
Co-response, nonproportionality, and heterogeneity changes can inform mechanism-of-action hypotheses, but they do not
establish causal direction or mediation, and the ATeam reporter-signal sign is never given a biological up/down (ATP made or depleted) interpretation.

# Top-Dose Mediation Screen Summary

> ⚠️ **SUPERSEDED (2026-06-18).** This document reports the deprecated `scripts/02`/`03`
> pipeline (lmer 20,000-draw mediation + a well bootstrap with ±11 to ±40 SD intervals).
> It is **retained for provenance only — do NOT cite these numbers.** The 3-well-per-condition
> design yields **no calibrated mediation estimate**; the lmer CIs are fake precision and the
> bootstrap intervals are degenerate 3-cluster artifacts. The current analysis is
> `scripts/04_dose_resolved_coupling.R` → `results/SUMMARY.md` (v2), which demotes the
> "ATP-variance → morph-variance" signal to a weak, non-identifiable coupling and flags the
> FCCP+Oligomycin "ATP rise" as a likely measurement artifact. The companion output CSVs were
> renamed `DEPRECATED_*` on 2026-06-18.

Generated from:

- `scripts/01_build_analysis_table.R`
- `scripts/02_mediation_dmso_vs_topdose.R`

Inputs:

- Control: `DMSO_10`, `position_category` 3, 59,190 cells across 66 wells.
- Top-dose treatments: `MIC-100_10` (15), `Doxazosin mesylate_10` (34),
  `COH-SR4_10` (178), `FCCP - 10_10+Oligomycin A - 2_2` (201).
- Each top-dose treatment has 3 wells, one per plate.

Model:

- Binary treatment contrast: DMSO_10 vs one top-dose treatment.
- Cell-level heterogeneity screen: mixed models with plate fixed effects and `(1|well_id)`;
  indirect effect is product of paths `a*b`, with mediator/outcome z-scored within each
  contrast and 20,000 parametric draws for uncertainty.
- Well-level treatment-carrier analysis: per-well means, plate fixed effects, and 2,000
  nonparametric bootstrap resamples of wells within the control and drug arms.
- Directions tested separately: `T -> ATP -> Morph` and `T -> Morph -> ATP`.

Important interpretation limits:

- The experiment is a single endpoint snapshot, so direction is assumed, not identified.
- Treatment is assigned at well level. Cell-level N helps estimate within-condition
  ATP-morph association, but the treatment path has only 3 treatment wells.
- High-dose wells contain surviving cells, so survivorship/selection can create
  non-causal ATP-morph associations.

## Cell-Level Heterogeneity Screen

Morphology metric: `morph_var_ecc`.

| Drug | ATP metric | Direction | Indirect | 95% lo | 95% hi | Approx. mediated fraction |
|---|---|---:|---:|---:|---:|---:|
| COH-SR4 | atp_median | ATP -> Morph | 0.0844 | 0.0522 | 0.1162 | 0.067 |
| COH-SR4 | atp_median | Morph -> ATP | 0.0242 | 0.0150 | 0.0335 | 0.007 |
| COH-SR4 | atp_var | ATP -> Morph | 0.2659 | 0.2437 | 0.2888 | 0.210 |
| COH-SR4 | atp_var | Morph -> ATP | 0.1321 | 0.1188 | 0.1459 | 0.056 |
| Doxazosin | atp_median | ATP -> Morph | -0.0057 | -0.0097 | -0.0023 | -0.029 |
| Doxazosin | atp_median | Morph -> ATP | 0.0044 | 0.0023 | 0.0070 | -0.017 |
| Doxazosin | atp_var | ATP -> Morph | 0.0318 | 0.0228 | 0.0412 | 0.163 |
| Doxazosin | atp_var | Morph -> ATP | 0.0224 | 0.0135 | 0.0315 | 0.081 |
| FCCP_Oligo | atp_median | ATP -> Morph | 0.0541 | 0.0269 | 0.0818 | 0.048 |
| FCCP_Oligo | atp_median | Morph -> ATP | 0.0176 | 0.0092 | 0.0264 | 0.005 |
| FCCP_Oligo | atp_var | ATP -> Morph | 0.2029 | 0.1856 | 0.2210 | 0.178 |
| FCCP_Oligo | atp_var | Morph -> ATP | 0.1258 | 0.1124 | 0.1398 | 0.070 |
| MIC-100 | atp_median | ATP -> Morph | -0.1630 | -0.2235 | -0.1031 | -0.727 |
| MIC-100 | atp_median | Morph -> ATP | 0.0031 | 0.0016 | 0.0049 | -0.001 |
| MIC-100 | atp_var | ATP -> Morph | -0.0199 | -0.0301 | -0.0098 | -0.089 |
| MIC-100 | atp_var | Morph -> ATP | 0.0259 | 0.0159 | 0.0358 | -0.150 |

## Well-Level Bootstrap

These rows use well means and resample wells, so intervals reflect the experimental-unit
replication. Values are in control-well-SD units and can be large because DMSO_10 well means
are very tight.

Unadjusted bootstrap, morphology metric: `morph_var_ecc`.

| Drug | ATP metric | Direction | Indirect | 95% lo | 95% hi | Approx. mediated fraction |
|---|---|---:|---:|---:|---:|---:|
| COH-SR4 | atp_median | ATP -> Morph | -11.16 | -23.22 | -3.55 | -0.57 |
| COH-SR4 | atp_median | Morph -> ATP | -6.82 | -12.27 | -2.58 | -0.19 |
| COH-SR4 | atp_var | ATP -> Morph | 11.41 | 0.70 | 25.60 | 0.58 |
| COH-SR4 | atp_var | Morph -> ATP | 10.82 | 0.80 | 18.92 | 0.25 |
| Doxazosin | atp_median | ATP -> Morph | 0.74 | 0.23 | 1.68 | 0.25 |
| Doxazosin | atp_median | Morph -> ATP | -1.06 | -1.67 | -0.50 | 0.49 |
| Doxazosin | atp_var | ATP -> Morph | 1.19 | 0.06 | 2.53 | 0.40 |
| Doxazosin | atp_var | Morph -> ATP | 0.86 | 0.01 | 1.69 | 0.20 |
| FCCP_Oligo | atp_median | ATP -> Morph | -11.84 | -17.99 | -5.32 | -0.68 |
| FCCP_Oligo | atp_median | Morph -> ATP | -11.89 | -16.17 | -4.27 | -0.38 |
| FCCP_Oligo | atp_var | ATP -> Morph | 9.06 | 0.73 | 16.38 | 0.52 |
| FCCP_Oligo | atp_var | Morph -> ATP | 4.74 | 0.35 | 8.87 | 0.16 |
| MIC-100 | atp_median | ATP -> Morph | 15.36 | 3.10 | 39.83 | 4.38 |
| MIC-100 | atp_median | Morph -> ATP | -0.78 | -1.94 | -0.21 | 0.01 |
| MIC-100 | atp_var | ATP -> Morph | -0.99 | -1.99 | 0.20 | -0.28 |
| MIC-100 | atp_var | Morph -> ATP | 1.50 | 0.19 | 2.85 | -0.58 |

Cell-area/cell-eccentricity sensitivity rows are in
`results/mediation_bootstrap_results.csv`. The strongest ATP-variance signals for COH-SR4
and FCCP+Oligomycin remain positive after this adjustment.

## Practical Read

- `ATP variance -> morph variance` is the most coherent initial signal for COH-SR4 and
  FCCP+Oligomycin: it is positive in both the cell-level screen and the well-level bootstrap.
- ATP median is less stable across levels. COH-SR4 and FCCP+Oligomycin are positive in the
  cell-level screen but negative in the well-level bootstrap, which is exactly why the
  cell-level heterogeneity signal should not be treated as the treatment-mediated effect.
- MIC-100 strongly lowers ATP median and modestly increases morph variance at the well level;
  mediated fractions for MIC-100 are unstable because the direct/total decomposition is near
  a sign change.
- Doxazosin has smaller treatment effects than COH-SR4/FCCP/MIC-100; treat its mediation
  rows as lower-priority.
- These results support mediation as a hypothesis-generating screen, but they do not
  identify causal direction without temporal or perturbational evidence.

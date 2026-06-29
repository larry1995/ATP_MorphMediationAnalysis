# Blinded A x M Dose-Response Analysis — Summary

All identifiers are anonymized (Compound_NN, Condition_NN, Plate_NN, SolventRegime_NN, well W####). Results are
stated as mathematical relationships only. No compound identities and no biological-mechanism or causal
interpretation appear in this document.

## 1. Objectives

Characterize, per anonymized compound, how a normalized ATeam readout (A) and a morphology readout (M) co-vary
across a categorical dose axis, using the well as the experimental unit. Nominate local dose-transition windows,
test whether cell-to-cell heterogeneity changes at those transitions, estimate the within-well A-M association,
and, where prespecified mathematical criteria are met, report a local proportional co-response (slope ratio).
Outputs are descriptive nominations, not calibrated hypothesis tests.

## 2. Data validation results

- Cells: 538,455; wells: 720; plates: 3; conditions: 218.
- Wells passing retention (>= 0.60): 637 / 720. Wells passing cell-count (>= 50): 718 / 720.
- Dose-axis-eligible wells: 642. Coherent transition windows nominated: 3 (across 2 distinct compound x regime series).

## 3. Methods (prespecified, locked)

- Unit of analysis: the well (one well per dose per plate; three plates). Cell-level n is never used as treatment-level precision.
- Dose stays categorical; the full per-plate landscape is saved before any window selection. Dose-regime boundaries
  are enforced solely by partitioning on the anonymized solvent regime (never by clipping dose values).
- Transition nomination (descriptive): standardized change >= 1.0, plate concordance over >= 2 plates, retention >= 0.60,
  and separation (prominence >= 0.5 vs stable flanks <= 1.0). Primary stability threshold STABLE_EPS = 1.0.
- Heterogeneity: within-well across-cell spread on a variance-stabilized scale (logit for the bounded morphology
  feature, log for positive features), with an explicit mean-variance-dependence control; reported per plate.
- Within-well A-M association: per-well Pearson and Spearman, an area-adjusted partial correlation, and a
  within-well-centered pooled estimate; summarized by median and range across the three plates.
- Local slope ratio bM/bA: well-level A ~ log10(dose) + plate and M ~ log10(dose) + plate; reported only when ALL
  prespecified criteria hold (denominator |t_bA| >= 3.2, finite Fieller interval, residuals, plate consistency,
  leave-one-plate-out stability, retention, local linear adequacy). No expected-sign or wrong-sign criterion is applied.

## 4. Compound-specific mathematical results

### Compound_021 (SolventRegime_02, window doses by rank {2,3,4})
- Slope ratio bM/bA = -0.49, Fieller 95% [-0.85, -0.38] (REPORTED: all criteria met). bA = 0.36 (t = 4.45); bM = -0.18 (t = -8.23).
- A increases and M decreases across the window (opposite mathematical directions); the ratio is negative and bounded.

### Compound_004 (SolventRegime_02, window doses by rank {4,5,6})
- Slope ratio WITHHELD (criteria not met): bA = 0.04 (t = 0.66, below the |t| >= 3.2 denominator gate); bM = -0.13 (t = -5.96).
- M responds while A is non-responsive; the ratio is mathematically unstable (denominator near zero) and is not reported.

### Within-well A-M association (all nominations)
- The within-well per-well r(A,M) distribution is near zero (descriptive); the pooled within-well-centered r at the
  Compound_021 transition region = 0.04. The association is weak and is not a headline result.

### Heterogeneity at the transitions
- Nominated-feature spread-pattern labels: Compound_004/M_level = uniform_shift (mv-robust: FALSE); Compound_021/A_level = skew_change (mv-robust: FALSE); Compound_021/M_level = broadening (mv-robust: FALSE).

## 5. Uncertainty and QC limitations

- Three wells per dose (one per plate): treatment-level precision is the median and range across three plates, never a
  cell-level bootstrap interval. All nominations are descriptive (df-limited), with no family-wise/FDR control.
- Survivorship: low-retention wells are flagged and excluded from verdicts; cell counts fall with dose in some series.
- Window-choice sensitivity: the Compound_021 co-response is robust to the primary checks (n_agree 6/7 applicable axes,
  primary_all_agree = TRUE) but its slope RATIO sign is sensitive to shifting the local window into the low-dose region
  where the denominator approaches zero (an artifact of bA -> 0, surfaced in the sensitivity table).
- Compound_004 M-dominant conclusion is robust across all sensitivity axes (n_agree 8/8, primary_all_agree = TRUE).

## 6. Response-pattern classifications

- Compound_021 (SolventRegime_02): coordinated, opposite mathematical directions.
- Compound_004 (SolventRegime_02): M-dominant.
- Labels are mathematical-direction / dose-axis descriptors only; they are not mechanisms or causal arrows.

## 7. Candidates for follow-up

- Compound_021 local window: a strong, plate-robust, opposite-direction proportional co-response with a finite Fieller
  interval — the highest-confidence mathematical candidate for targeted replication at additional well-level replication.
- Compound_004 local window: a robust M-dominant pattern (morphology responds, ATeam does not) — a candidate for
  confirming the single-feature response with a strengthened ATeam denominator.

## Figure index

- fig01_categorical_dose_response.png  (source: 04_categorical_dose_landscape.csv)
- fig02_retention_cellcount_qc.png  (source: 03_well_survival_flags.csv)
- fig03_heterogeneity_by_dose.png  (source: 06_heterogeneity_window_metrics.csv)
- fig04_transition_window_distributions.png  (source: 06_heterogeneity_ecdf_deciles.csv)
- fig05_within_well_association.png  (source: 07_coupling_by_region.csv)
- fig06_local_slope_ratio.png  (source: 08_slope_ratio_wellfits.csv;08_slope_ratio_estimates.csv)
- fig07_response_pattern_matrix.png  (source: 09_response_pattern_classification.csv;10_sensitivity_summary.csv)

---
Generated by the blinded analysis pipeline (scripts 00-12) from the frozen blinded result tables; reproducible from an
empty results directory. No private key or source metadata was read in producing this report.

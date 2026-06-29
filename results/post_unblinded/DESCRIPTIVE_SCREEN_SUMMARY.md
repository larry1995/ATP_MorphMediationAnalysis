# Descriptive ATeam(A) x Morphology(M) Screen — Conclusions

Companion to the frozen blinded discovery (`results/blinded/BLINDED_SUMMARY.md`, untouched). This is the
descriptive screen of EVERY compound (not the strict 2-window nomination), plus the user-requested named windows.
Unit = the well; slopes are well-level `feature_mean ~ log10(dose) + plate`. A dose-level slope is a TREND, not
within-cell coupling and not a proportional ratio.

## Bottom line

- **Within-cell A-M coupling is ~0 across the whole screen**: median |Pearson r| = 0.026 over 47 (compound x regime)
  series; 2/47 series have |r| > 0.1. No compound shows a real cell-level A-M relationship.
- **A defensible proportional slope ratio (bM/bA) survives the honest gates for essentially no compound**: of 47
  series, 44 are WITHHELD, 2 insufficient, and only 1 is 'reported' (Compound_013, ratio 0.03, Fieller [-0.13,0.17] — spans ~0, i.e. no co-response).
- What is real is a **dose-level directional trend** (which channel moves up/down over a window). Nothing stronger is supportable.

## Honest slope-ratio gates (applied uniformly)

bM/bA is REPORTED only if ALL hold: denominator |t_bA| >= 3.2; Fieller interval bounded; BOTH channels monotone
(linear-vs-dose-factor lack-of-fit p >= 0.05); denominator survives leave-one-well-out (min |t_bA| >= 3.2); retention >= 0.60.
Otherwise WITHHELD — the slopes exist but the ratio is not a well-defined quantity (this is exactly why the frozen
discovery's C021/TW-37 ratio, reported under weaker gates, is withheld here).

## Your named compounds (results/post_unblinded/named_window_conclusions.csv)

| Compound | Window (uM) | A (ATeam) | M (morph) | joint | bM/bA | ratio | cell r | crosses 0.3/0.5 |
|---|---|---|---|---|---|---|---|---|
| FCCP+Oligo | low 0.30-1 | flat | up | M_only | -2.08 | withheld | -0.007 | no |
| FCCP+Oligo | high 1.50-10 | up | down, non-monotone | opposite_direction | -0.15 | withheld | -0.001 | no |
| COH-SR4 | low 0.15-1 | down | down | same_direction | 1.04 | withheld | 0.046 | YES |
| COH-SR4 | high 1.00-3 | up, non-monotone | flat, non-monotone | A_only | -0.09 | withheld | 0.129 | no |
| dihydrorotenone | full 0.09-10 | flat | down | M_only | -7.97 | withheld | 0.023 | YES |
| AMPK_Activator_2 | high 3.00-10 | down | down | same_direction | 1.06 | withheld | 0.054 | no |
| Visomitin | mid 0.50-3 | up, non-monotone | down | opposite_direction | -0.12 | withheld | -0.091 | no |
| Chelerythrine | high 1.00-5 | up (weak), non-monotone | down, non-monotone | opposite_direction | -0.57 | withheld | -0.004 | no |
| CIL56 | mid 0.50-3 | up, non-monotone | down | opposite_direction | -0.65 | withheld | 0.020 | no |

Every named window is WITHHELD for the proportional ratio, and cell-level coupling is ~0 in all of them. (Note: the old
SUMMARY.md called some ratios 'reportable', e.g. AMPK; the honest lack-of-fit / leave-one-well-out gates withhold them.)
Windows flagged 'crosses 0.3/0.5' span the DMSO co-solvent regime boundary (a low window straddling the two regimes).

## Whole-screen pattern (blinded; results/blinded/all_compound_conclusions.csv)

Joint dose-level patterns across 47 (compound x regime) series: no_dose_response=20, opposite_direction=9, M_only=8, same_direction=7, A_only=3.
Opposite-direction (A up / M down or vice versa) is COMMON, not special, and is almost always non-monotone in A.

## Provenance / separation

- Blinded screen: `scripts/blinded/screen_all_compound_conclusions.R` -> `results/blinded/all_compound_conclusions.csv`.
- Named windows: `scripts/post_unblinded/named_window_analysis.R` (user name->Compound_NN map from the decode key) ->
  `results/post_unblinded/named_window_conclusions.csv`.
- The frozen blinded discovery (`results/blinded/BLINDED_FREEZE.sha256`, 52 artifacts) is unchanged by this descriptive work.

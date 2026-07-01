# QC relaxation - what it does and how to read it

The QC relaxation ladder is a SENSITIVITY layer, not an analysis redesign. The STRICT gates are the primary,
conservative, authoritative result; mild/moderate/large/unsafe are sensitivity only. Relaxation re-scores each
window's highest supported conclusion (L0-L4) under progressively weaker gates, to show how much QC one would
have to give up before a window reaches Level 4 (proportional local coupling). Direction-neutral, descriptive.
ATeam is a reporter signal (never given an ATP up/down interpretation).

## Plain language
- **strict = the primary conservative result.** This is what we report and defend.
- **mild / moderate / large / unsafe = sensitivity.** They are NOT new primary analyses.
- **moderate can identify near-threshold candidates** (windows that just miss strict Level 4 on technical gates).
- **large- or unsafe-only Level 4 should not be treated as robust** - it appears only after gutting QC.
- **A moderate Level 4 that follows a strict Level 3 is more defensible** (near-threshold) **than a moderate**
  **Level 4 that follows a strict Level 1** (fragile - the endpoints barely respond at strict QC).

## What each level relaxes (per gate)
See `expanded_qc_relaxation_thresholds.csv` (blinded) / `qc_relaxation_thresholds_UNBLINDED.csv` for the full
per-gate rules. Summary of what MODERATE changes vs strict:
- retention: strict [min retention >= 0.60] -> moderate [min retention >= 0.40]
- denominator_strength: strict [|t_A| >= 3.2] -> moderate [|t_A| >= 2.0]
- one_slope_adequacy: strict [required] -> moderate [not required]
- plate_consistency: strict [required] -> moderate [not required]
- leave_one_plate_ok: strict [required] -> moderate [not required]
- single_regime: strict [single-regime required] -> moderate [multi-regime allowed]
- Unchanged at moderate: Fieller-bounded and saturation/floor stay required; both endpoint responses still need |t|>=2.

## Result under each level
- Under STRICT gates, **0** window(s) reach Level 4 (the authoritative result).
- The per-window level at strict/mild/moderate/large/unsafe is in `expanded_QC_relaxation_ladder.csv` and figS08/figS09.

## Evidence levels are gate-based, not a probability cutoff
Evidence Level 4 is NOT determined by a single probability cutoff; it is a gate-based classification requiring
endpoint response, denominator strength, one-slope adequacy, plate consistency, bounded ratio uncertainty,
retention, and absence of saturation/floor problems.

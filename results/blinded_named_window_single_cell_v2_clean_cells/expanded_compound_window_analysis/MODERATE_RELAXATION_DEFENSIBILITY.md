# Moderate relaxation - is it defensible?

One row per compound/window; see `expanded_moderate_relaxation_defensibility.csv` /
`moderate_relaxation_defensibility_UNBLINDED.csv`. Direction-neutral, descriptive; ATeam = reporter signal.

## What moderate relaxation does to each gate (prerequisite for the defensibility claim)
**Verdict: Moderate relaxation DROPS one or more core gates (one-slope adequacy, plate consistency, leave-one-plate stability, single-regime (single solvent/baseline regime)) and should therefore be treated as FRAGILE sensitivity only.**
- Gates DROPPED entirely at moderate: one-slope adequacy, plate consistency, leave-one-plate stability, single-regime (single solvent/baseline regime). Gates threshold-relaxed: retention and denominator strength.
- Full per-gate classification: `QC_RELAXATION_EXPLANATION.md`.

## Conclusion
Because moderate relaxation DROPS core structural adequacy gates (above), moderate Level 4 is FRAGILE sensitivity - it is defensible ONLY as a candidate-prioritization layer, NOT as a defensible primary result. It is most credible when it follows a strict Level 3 (near-threshold, failing only a technical gate) and least credible from a strict Level 1 base.
In all cases it must NOT replace the strict primary result, and moderate-only Level 4 calls are sensitivity-only
candidates, not confirmed proportional local coupling.

Evidence Level 4 is not determined by a single probability cutoff; it is a gate-based classification requiring
endpoint response, denominator strength, one-slope adequacy, plate consistency, bounded ratio uncertainty,
retention, and absence of saturation/floor problems.

## Defensibility classes (counts)
- strict_Level4: **0** (expected 0 under the accepted result)
- near_threshold_candidate (strict L3 -> moderate L4): **3** - the MOST defensible sensitivity candidates.
- fragile_candidate (strict L1/L2 -> moderate L4): **2** - weak; treat with caution.
- large_or_unsafe_only: **1** - QC-limited, not robust.
- no_Level4_even_relaxed: **7**.

## Per-window verdicts (moderate Level 4 candidates first)
- **Compound_015** [near_threshold_candidate]: Strict Level 3 (co-response) that reaches Level 4 only under moderate relaxation - a NEAR-THRESHOLD candidate for proportional local coupling. Sensitivity-only candidate; NOT confirmed proportional local coupling. Strict gates remain authoritative.
- **Compound_018** [near_threshold_candidate]: Strict Level 3 (co-response) that reaches Level 4 only under moderate relaxation - a NEAR-THRESHOLD candidate for proportional local coupling. Sensitivity-only candidate; NOT confirmed proportional local coupling. Strict gates remain authoritative.
- **Compound_018** [near_threshold_candidate]: Strict Level 3 (co-response) that reaches Level 4 only under moderate relaxation - a NEAR-THRESHOLD candidate for proportional local coupling. Sensitivity-only candidate; NOT confirmed proportional local coupling. Strict gates remain authoritative.
- **Compound_011** [fragile_candidate]: Only reaches Level 4 under moderate relaxation from a strict Level 1 base - a FRAGILE candidate; endpoints barely respond at strict QC. Sensitivity-only candidate; NOT confirmed proportional local coupling. Strict gates remain authoritative.
- **Compound_011** [fragile_candidate]: Only reaches Level 4 under moderate relaxation from a strict Level 1 base - a FRAGILE candidate; endpoints barely respond at strict QC. Sensitivity-only candidate; NOT confirmed proportional local coupling. Strict gates remain authoritative.

Strict gates remain the authoritative primary result; relaxation is sensitivity / candidate prioritization only.

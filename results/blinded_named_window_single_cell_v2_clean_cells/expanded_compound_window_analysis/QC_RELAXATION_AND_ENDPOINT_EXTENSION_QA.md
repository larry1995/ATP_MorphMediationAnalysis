# QC relaxation + endpoint-family extension - final QA

Direction-neutral, descriptive; ATeam = reporter signal (never given an ATP up/down interpretation).
Not an analysis redesign: manifest (7 compounds / 13 windows), strict gates, relaxation thresholds and the
accepted eccentricity result are unchanged.

## Checks
- Exact relaxation thresholds extracted from the code (RELAX in exp_05/_exp_common) into
  `expanded_qc_relaxation_thresholds.csv` + `expanded_QC_relaxation_definitions.csv` (single source of truth). Yes.
- Is moderate defensible? Moderate DROPS core adequacy gates (one-slope, plate, leave-one-plate, single-regime);
  it is FRAGILE sensitivity only - defensible for candidate prioritization, most credible after a strict Level 3,
  never as a primary result. See `QC_RELAXATION_EXPLANATION.md` (per-gate table) + `MODERATE_RELAXATION_DEFENSIBILITY.md`.
- Windows reaching Level 4 by level (eccentricity): strict L4=0 {}; moderate-only L4=5 {Compound_011_full,Compound_011_high,Compound_015_low,Compound_018_full,Compound_018_high}.
- Windows reaching Level 4 by level (fiber length): strict L4=0 {}; moderate-only L4=6 {Compound_011_full,Compound_011_high,Compound_015_low,Compound_017_high,Compound_018_full,Compound_018_high}.
- Windows reaching Level 4 by level (thickness entropy): strict L4=1 {Compound_018_high}; moderate-only L4=4 {Compound_011_full,Compound_011_high,Compound_015_low,Compound_018_full}.
- Do evidence-level plots misuse p-values as Level probabilities? NO. figS09 plots gate-based evidence levels;
  figS10 states 'evidence levels are gate-based, not a p-value' and shows component gates only.
- Do dot plots distinguish p-value gates from non-p-value gates? YES (figS10: statistical gates sized by |t|,
  retention scaled, non-probability structural gates fixed-size and labelled; no invented p-values).
- Fiber length endpoint found + analyzed? YES (M_fiber_length_level_well_winsor_mean).
- True intramitochondrial-thickness LEVEL endpoint found? NO (Case B). Thickness ENTROPY used instead. See INTRAMITO_THICKNESS_COLUMN_DISCOVERY.md.
- Entropy median / MAD excluded from endpoints? YES (rule-enforced; only Winsorized-mean entropy level used).
- Any endpoint family changes the strict Level 4 count? YES - thickness entropy shows strict Level 4 at {Compound_018_high} (endpoint-specific;
  the accepted eccentricity result is unchanged at 0). Fiber length: 0 strict Level 4 (matches eccentricity).
- Public/shareable tree name-free? Enforced by exp_06 leak scan (results/...expanded_compound_window_analysis is blinded).
- update_v2 gitignored? Enforced by exp_07 (refuses to build unless update_v2/ is gitignored; real names only there).

## Remaining warnings
- Thickness family is ENTROPY, not a true thickness level (no such column exists).
- Moderate/large/unsafe Level 4 are sensitivity-only and must not be reported as confirmed proportional local coupling.

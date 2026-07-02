# Endpoint-family comparison - eccentricity vs fiber length vs intramitochondrial thickness entropy

Rows = compound/window x endpoint family; see `expanded_endpoint_family_comparison_summary.csv` /
`endpoint_family_comparison_summary_UNBLINDED.csv`. Direction-neutral, descriptive; ATeam = reporter signal
(never given an ATP up/down interpretation). Strict gates + accepted eccentricity result unchanged.

## Endpoint families analyzed
- eccentricity (M_ecc_level) - the ACCEPTED primary morphology endpoint.
- fiber length (M_fiber_length_level).
- intramitochondrial thickness ENTROPY (M_thickness_entropy_level). A true thickness-LEVEL endpoint does not
  exist in the objects table (Case B) - see `INTRAMITO_THICKNESS_COLUMN_DISCOVERY.md`.

## Plain-language answers
- Does FIBER LENGTH reveal a stronger co-response than eccentricity? **No** - fiber length reaches strict Level 4 in 0 window(s) {} vs 0 for eccentricity.
- Does THICKNESS ENTROPY reveal a stronger co-response than eccentricity? **YES (endpoint-specific)** - thickness entropy reaches strict Level 4 in 1 window(s) {Compound_018_high} vs 0 for eccentricity.
- Do any endpoint families reach strict Level 4? eccentricity: 0; fiber length: 0; thickness entropy: 1 {Compound_018_high}.
- Are moderate-only Level 4 candidates consistent across endpoint families? Moderate-only windows - eccentricity: {Compound_011_full, Compound_011_high, Compound_015_low, Compound_018_full, Compound_018_high}; fiber length: {Compound_011_full, Compound_011_high, Compound_015_low, Compound_017_high, Compound_018_full, Compound_018_high}; thickness entropy: {Compound_011_full, Compound_011_high, Compound_015_low, Compound_018_full}. Overlap of STRICT-Level-3 (near-threshold) candidates is a robust signal; overlap of strict-Level-1 candidates (e.g. Compound_011) is FRAGILE sensitivity only.
- Is Compound_017 ATeam-reporter-dominant under STRICT gates across endpoint families? **YES** - it stays at strict Level 1 (A-dominant under strict gates) for eccentricity=TRUE, fiber length=TRUE, thickness entropy=TRUE.
  Note: under RELAXATION Compound_017 does show an endpoint response for {fiber_length/Compound_017_high(mod L4)} - a fragile, sensitivity-only signal from a strict Level 1 base, NOT a strict result.

## Important - endpoint-specific separation
- The thickness-entropy strict Level 4 at {Compound_018_high} is an ENDPOINT-EXTENSION-SPECIFIC result for the ATeam-vs-thickness-entropy family.
  It does NOT change the accepted v2 ECCENTRICITY result (no window reaches strict Level 4) and is not a claim of
  causal direction, mediation or mechanism - it is descriptive proportional local co-response for that endpoint.
- Cross-check: the accepted eccentricity gates table independently carries the same entropy slope-ratio (entropy_ratio_reportable).

# Intramitochondrial thickness - endpoint column discovery

Searched `MetaData/chronic_v2_objects.csv` for Intramitochondrial-Thickness / thickness / entropy /
Winsorized-mean columns. Entropy median and entropy MAD are excluded from endpoints by rule.

## Thickness-related columns present in the objects table
- `Mean of Segments measuring Normalized share entropy (of pixel intensities) of pixel values in Intramitochondrial Thickness Intracellular`
- `Variance of Segments measuring Normalized share entropy (of pixel intensities) of pixel values in Intramitochondrial Thickness Intracellular`
- Median variant of the intramitochondrial-thickness normalized-share-entropy endpoint  [EXCLUDED endpoint - entropy median not used]
- MAD variant of the intramitochondrial-thickness normalized-share-entropy endpoint  [EXCLUDED endpoint - entropy MAD not used]
- `Winsorized mean P1-P99 of Segments measuring Normalized share entropy (of pixel intensities) of pixel values in Intramitochondrial Thickness Intracellular`

## Decision
- A TRUE intramitochondrial-thickness LEVEL column (Winsorized-mean of thickness, not entropy): **NOT FOUND**.
- Only the thickness-ENTROPY endpoint exists as a Winsorized-mean level, so this is **Case B**.
- Selected primary endpoint: `M_thickness_entropy_level_well_winsor_mean` (Winsorized mean P1-P99 of normalized-share-entropy of pixel
  intensities in Intramitochondrial Thickness Intracellular). This is a thickness-ENTROPY endpoint,
  NOT a true thickness-level endpoint.
- Entropy median / MAD: NOT used (excluded by the entropy rule).
- Unavailable requested column: a raw intramitochondrial-thickness LEVEL (no such Winsorized-mean column exists).

Note: figS05 already shows the ATeam vs thickness-entropy EFFECT-SPACE; this extension adds the matching
slope-space, QC gate matrix and relaxation ladder (figS16-figS19) for endpoint-family consistency.

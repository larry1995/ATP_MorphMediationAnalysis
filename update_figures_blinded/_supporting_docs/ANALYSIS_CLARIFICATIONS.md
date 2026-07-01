# Analysis Clarifications — Blinded Named-Window Single-Cell Sensitivity Layer

This note defines the terms used across the sensitivity-and-presentation
extension. It is descriptive only. It does not change the primary strict-gate
result, which remains authoritative:

- all 10 named windows represented;
- evidence levels limited to Level 2 / Level 3;
- no named window reaches Level 4 proportional local coupling under strict gates;
- Level 5 causal mediation / direction is not assignable by dataset design;
- `causation_supported = FALSE`, `mediation_supported = FALSE`,
  `direction_identified = FALSE`.

---

## 1. Heterogeneity transition

A **heterogeneity transition** is a concentration-dependent change in the
**cell-to-cell spread or distribution shape** of a parameter — **not** a change
in the mean signal.

Examples:
- the mean stays flat but the distribution widens;
- the q90−q10 spread increases with dose;
- MAD or IQR increases with dose;
- morphology spread peaks at a transition dose;
- ATeam reporter spread changes independently of morphology spread.

A heterogeneity transition can apply **independently** to:
- ATeam heterogeneity (spread of the ATeam reporter across cells in a well);
- morphology heterogeneity (spread of eccentricity across cells in a well).

A heterogeneity transition is **not** described as a mean change. A figure or
table that reports a heterogeneity transition must show a spread/distribution
metric (MAD, IQR, q90−q10, or logit-scale spread for bounded morphology), and
must show the mean/median separately so the reader can confirm the mean is not
doing the work.

## 2. Slope ratio

A **slope ratio** summarizes how the **ATeam dose-response slope (bA)** and the
**morphology dose-response slope (bM)** change together across a specified local
concentration window. It is computed from a shared-design fit of A and M against
log10(dose) with plate adjustment, and the ratio uncertainty is expressed as a
**Fieller interval** (not a naive ratio-of-estimates standard error).

**Proportional coupling** (Level 4) requires **all** of:
- a **reportable** slope ratio (denominator slope strong enough that the ratio is
  defined, with a **bounded** Fieller interval);
- adequate **local one-slope behavior** (no strong curvature / lack-of-fit across
  the window for either endpoint);
- **plate consistency** (slope sign agrees across plates);
- **QC pass** (retention and saturation/floor QC), and the window must not be a
  multi-regime / regime-crossing window.

If any of these fails, the slope ratio is **withheld** and the window cannot be
Level 4.

## 3. Correlation vs co-response vs proportional coupling vs causal mediation

These are four distinct, increasingly strong statements. They are not
interchangeable.

| Term | Meaning | Strongest claim it licenses |
|------|---------|------------------------------|
| **Correlation** | A and M vary together across cells or across wells. | Association only. |
| **Coordinated co-response** | A and M **both** change with dose in the same window. | Level 3 — coordinated dose-associated co-response. |
| **Proportional coupling** | A and M change with dose with a **stable, reportable slope ratio** (bounded Fieller, gates pass). | Level 4 — proportional local coupling. |
| **Causal mediation** | A change *causes* the M change (or vice versa), with identified direction. | **Not assignable from this dataset.** |

In this deliverable: some windows reach **coordinated co-response** (Level 3); no
window reaches **proportional coupling** (Level 4) under strict gates; **causal
mediation** is not assignable.

## 4. Level 5 meaning

**"Level 5 (causal mediation / direction) not assignable"** means this
cross-sectional, replicated dose-response dataset is **not the right kind of data**
to establish causal mediation or direction. It does **not** mean a valid causal
mediation test was run and returned a null.

Concretely, the design cannot identify mediation direction because dose moves both
A and M, A and M are measured on the same fixed cells at one time, and there is no
intervention that moves only A or only M. So the question "does the ATeam change
drive the morphology change, or the reverse?" is **not identifiable here**,
regardless of how strong the co-response is. This is reading **(B)** — "the kind
of data is not suitable for finding causal mediation" — and **not** reading (A) —
"mediation was tested and found absent."

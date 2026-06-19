# ATP × Morphology — Dose-Resolved Coupling Screen (v2 results)

**Analysis:** `scripts/04_dose_resolved_coupling.R` (implements `docs/analysis_plan.md` v2).
**Seed:** 20260618. **Supersedes** the v1 outputs from scripts 02/03 (kept for provenance but
**not valid** — lmer fake precision / degenerate 3-well bootstrap / wrong FCCP control).

## Honest posture (read first)
Every drug/transition condition has **3 wells (1/plate)**, so **no calibrated treatment
p-value is obtainable** — this is a candidate-**nominating** screen. Bootstrap CIs are emitted
**only** for the 66-well DMSO_10 control; every 3-well quantity is reported as **3 per-plate
values + range**. Direction (ATP→Morph vs Morph→ATP) is **not identifiable** from a
cross-sectional snapshot; ATP and morphology are treated as a **coupling** that may equally
reflect a common mitochondrial-state driver (Δψm). `prop_mediated` is not reportable here.

## Key findings

**1. Cell-to-cell heterogeneity peaks at the dose-response transition (your hypothesis — confirmed).**
- **COH-SR4** eccentricity: mean 0.844→0.694 (steepest 1→1.5 µM); cell-to-cell **CV 0.040 → 0.066**
  (peaks at the transition, ~doubling). Two regimes are cleanly separated: **≤1 µM = morphology**
  (ecc −2.2 SD, ATP ~flat) and **>1 µM = ATP** (atp_median +4.5 SD, plate-consistent). This is the
  "different mechanism below/above 1 µM" you predicted.
- **FCCP+Oligo** eccentricity: CV minimal (0.049) on the 1–1.5 µM plateau, rises to 0.059 (3 µM)
  and 0.063 (10 µM). Heterogeneity elevated at the transition/top, as read from your SVG.

**2. The meaningful cell-level coupling is heterogeneity↔heterogeneity, and it is weak.**
- In well-powered control: partial r(atp_var_resid, morph_var_ecc | plate) = **0.116** [boot CI tight],
  vs only **0.020** for ATP *level* × morph heterogeneity. So dispersion couples to dispersion,
  level barely couples to morphology.
- At the **3-well transition points** the coupling cannot be pinned down (per-plate r ranges up to
  0.30, i.e. larger than the estimate). Coupling-at-the-transition is a **nomination only**.

**3. Treatment effects (per-plate, baseline-cell-SD standardized) — plate-consistent leads:**
| Contrast | ATP (median) | morphology | read |
|---|---|---|---|
| MIC-100 (DMSO→10) | **−7.6 SD** | ecc −0.4 | massive ATP depletion |
| COH-SR4 ≤1 µM (DMSO→1) | ~0 | **ecc −2.2 SD** | morphology regime |
| COH-SR4 >1 µM (1→3) | **+4.5 SD** | ecc −1.9 | ATP-surge regime |
| FCCP 0.09→10 | +2.0 SD | ecc −0.7 | uncoupler effect (on oligo bkgd) |
| FCCP 0.09→0.3 | ~0 (inconsistent) | ~0 | subtle low transition |
| Doxazosin (DMSO→10) | ~0 | ecc −0.5 | near-null (screen control) |

**4. Mediation direction is not identifiable.** Both orderings give same-order indirect estimates
for the co-moving drugs; with a cross-sectional snapshot and a plausible common Δψm driver, we
**refuse to nominate an arrow** and report the symmetric coupling (finding 2) instead.

## Limitations (stated, not fixable here)
- **3-well treatment replication** caps all treatment inference (sign-test floor p = 0.25).
- **Direction non-identifiable**; **common-cause** (mito-state) not excludable.
- **Survivor/collider:** top doses are survivors (survival proxy falls to ~1–3% of control); the
  within-cell coupling at low-survival points (FCCP/COH/MIC tops) is collider-exposed. cell_area/ecc
  "adjustment" is a possible-collider sensitivity, **not** a confounding bound.
- **FRET ATeam** is uncalibrated/saturating (ceiling ~2.96); ATP is a monotone proxy, not absolute.
- **Unmeasured imaging confounders** (field XY, focus, local density, cell-cycle) absent from columns.

## Outputs
- `heterogeneity_landscape.csv` — per-dose mean (trend) + cell-to-cell SD/CV + survival + saturation.
- `treatment_effect_screen.csv` — per-plate standardized drug-vs-baseline diffs + consistency.
- `coupling_results.csv` — per-condition partial_r + per-plate values + directional slopes (CI only for DMSO).
- `mediation_nominations.csv` — between-well a/b/indirect/direct, both directions (point + 3-plate range).

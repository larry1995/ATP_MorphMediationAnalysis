# Morphology-Anchored Structure–Function Proof-of-Principle — Manager Summary

_Generated 2026-06-26 15:44:17. Seed 20260625. SEPARATE post-unblinded targeted analysis (NOT the blinded primary discovery pipeline)._

## Posture (read first)

- **A** = mitochondrial ATeam FRET-ratio reporter (`A_level` = median pixel value). **M** = mitochondrial morphology (`M_level` = median eccentricity).
- Direction is **anchored by the predeclared external intervention class** (morphology anchors), **not inferred from regression**.
- The ATeam reporter **sign is never given a biological meaning** (an increase or decrease in the reporter is not interpreted as any ATP-level or energetic quantity). A positive `bA/bM` ratio means same mathematical slope sign only; a negative ratio means opposite mathematical slope sign only.
- Treatment is assigned at the **well** level. In this dataset there is **one well per dose per plate**; the **3 plates are the only treatment-level replication** (no within-plate replicate wells).
- This screen can address **co-response nomination**, **mediation-like attenuation (descriptive)**, and **no-replicate screening usefulness** — it CANNOT establish **definitive causal mediation**.

## The two manager questions

### Q1. How badly does a mediation-like structure–function analysis need replicate wells?

A **definitive, replicated mediation** result needs replicate wells (and more): with one well per dose per plate, the adjusted model `A ~ log10(dose) + M + plate` is estimable across the 3 plates but rests on ~4–5 residual degrees of freedom, dose and morphology are near-collinear inside a 3-dose window, and there is no within-plate replication to separate treatment-level signal from well noise. So **for a confirmatory mediation estimate, replicate wells are required** — the attenuation numbers here are reported strictly as *descriptive attenuation after adding morphology*, never as a proportion mediated.

### Q2. In screening mode, can three concentrations WITHOUT replicate wells nominate coupling candidates?

**Empirically, in this panel: no credible nomination emerged (0 of 3 evaluable anchors reached a QC-clean, recoverable structure–function nomination).** The single-plate pseudo-screens emulate exactly the manager's scenario (one well at each of three concentrations on one plate). The single apparent coupling (anchor A02) is a survivorship artifact (see disclosure below) and is correctly held at Level 1 (ATeam at a lower dose than morphology, not morphology-anchored). **In principle the method CAN nominate from three unreplicated concentrations, but only under stringent conditions** — the morphology response and ATeam reporter response must be large, locally coherent, QC-clean (viable retention), and recoverable across plate-only pseudo-screens — and no anchor in this panel met all of them.

## Answers to the eight required questions

1. **Evaluable predeclared morphology anchors:** 3.
2. **Showed a robust morphology dose response:** 2 anchors (≥1 selected M-centered window with a large, plate-sign-concordant local M change). Note: anchor(s) A01 cross the M effect floor only at top doses where retention falls to ~0.47–0.69 — a **modest, partly-toxic** response, not a clean one.
3. **Of those, showed ATeam co-response in the SAME-OR-LATER local window (morphology-first / morphology-coincident):** **0.** Separately, 1 window(s) show an ATeam response that MOVES BUT AT A LOWER DOSE THAN MORPHOLOGY (anchor A02, retention ~0.28–0.35, classified ATeam-at-lower-dose → NOT morphology-anchored, a QC-weak survivorship artifact). **QC-clean credible morphology-anchored co-responses: 0.**
4. **Had a reportable ATeam-per-morphology local slope ratio (`bA/bM`, |tM|>3.2, bounded Fieller, QC-clean):** 0 anchors (0 windows).
5. **Showed descriptive attenuation of the ATeam dose response after adding morphology (interpretable, ≥0.2):** **0 of the SELECTED morphology-response windows** (among selected windows attenuation is negative/collinear-fragile or not interpretable; with only 3 doses log-dose and M are near-collinear). Note 4 NON-selected primary window(s) show attenuation ≥0.2, but those windows have NO real morphology response, so that shift is dose–M collinearity, not morphology carrying the dose effect.
6. **Recovered by ≥2 of 3 single-plate pseudo-screens (count-based; coupling full-class only):** 1 window(s). The only such window is the anchor-A02 survivorship-artifact window (Level 1, ATeam-at-lower-dose); **credible (Level ≥3) recoveries: 0.**
7. **Conclusion on three concentrations without replicate wells:** see boxed statement below.
8. **Conclusion on mediation:** see boxed statement below.

## Required conclusions (verbatim)

> Replicate wells are needed for a definitive replicated mediation result. However, in screening mode, three concentrations can nominate structure–function co-response candidates when the morphology response and ATeam reporter response are large, locally coherent, QC-clean, and recoverable across plate-only pseudo-screens.

> Without replicate wells, the result should be called a descriptive co-response nomination, not mediation.

> In the current morphology-anchor proof-of-principle analysis, direction is anchored by the predeclared intervention class, not inferred from regression alone.

## Separation of what this screen can and cannot claim

| Claim type | Addressable here? | Status in this run |
|---|---|---|
| Co-response nomination | **Yes** | 1 window(s) co-respond, but 1 is a QC-weak survivorship artifact; **0 QC-clean credible** |
| Mediation-like attenuation (descriptive) | **Yes (descriptive only)** | 0 SELECTED morphology-response window(s) ≥0.2; 4 non-selected window(s) ≥0.2 are log-dose–M collinearity, not signal |
| No-replicate screening usefulness | **Yes** | 1 window(s) recovered ≥2/3, all QC-weak; **0 credible (Level ≥3)** |
| Definitive causal mediation | **No** | Requires follow-up replication, time ordering, selective morphology perturbation/rescue, and orthogonal functional readouts |

Highest structure–function evidence level reached among primary morphology anchors: **Level 1** (Level 5 is reserved and never assigned from this cross-sectional screen).

## Caveats and disclosures (read before interpreting any table)

- **Survivorship artifact.** The one apparent ATeam co-response in the whole panel — A02 (window A02_SR02_w3, full-data class coordinated_same_direction, min retention 0.28) — coincides with retention collapsing to ~0.28–0.35 (massive chronic-toxicity cell death). In this collapsing-retention window the ATeam reporter value shifts markedly and its within-cell dispersion roughly doubles — a survivorship/selection (QC) signature, treated as an artifact and **not** interpreted biologically. It is classified ATeam-at-lower-dose (the ATeam change is at a lower dose than morphology, i.e. NOT morphology-anchored) and held at Level 1; it must **not** be read as structure–function coupling. The recovery table's `coordinated_same_direction` row for anchor A02 is this artifact.
- **The responding morphology anchors are modest and partly toxic.** The only window(s) crossing the M effect floor for anchor(s) A01 sit at top doses with min retention ~0.47; the absolute eccentricity change is small (~0.85→0.79). Anchor(s) A03 show no M response above the effect floor at all — they behave like a flat control here.
- **Descriptive attenuation ≠ mediation signal here.** With only three local doses, log10(dose) and M are near-collinear, so the adjusted-model dose-coefficient shift is dominated by collinearity. In the selected morphology-response windows attenuation is negative/collinear-fragile or not interpretable. Reported strictly as *descriptive attenuation after adding morphology*, never as a proportion mediated.
- **Single morphology metric.** M is `M_level` = median eccentricity only (the prescribed primary metric). Its sensitivity as a fission/fusion readout is unvalidated in this assay; a 'no morphology response' call (e.g. anchor(s) A03 here) could partly reflect metric insensitivity. A confirmatory follow-up should corroborate with orthogonal morphology features (fragment count, form factor, branch length).
- **Dose-ordering is a coarse heuristic and yielded no clean signal.** No QC-clean morphology-first or morphology-coincident co-response was reached; the only window where both M and ATeam moved (anchor A02) was classified ATeam-at-lower-dose (not morphology-anchored) and is QC-weak/toxic. Over only two adjacent intervals of a 3-point series, dose-ordering should be read as a coarse heuristic.

## Per-window classification (primary morphology anchors)

| anchor | window | co-response class | level |
|---|---|---|---|
| A01 | A01_SR02_w4 | morphology_response_no_ATeam_coresponse | L1 |
| A02 | A02_SR02_w1 | morphology_response_no_ATeam_coresponse | L1 |
| A02 | A02_SR02_w3 | ATeam_at_lower_dose_not_morphology_anchored | L1 |
| A01 | A01_SR01_w1 | window_not_selected_for_primary | L0 |
| A01 | A01_SR02_w1 | window_not_selected_for_primary | L0 |
| A01 | A01_SR02_w2 | window_not_selected_for_primary | L0 |
| A01 | A01_SR02_w3 | window_not_selected_for_primary | L0 |
| A02 | A02_SR01_w1 | window_not_selected_for_primary | L0 |
| A02 | A02_SR02_w2 | window_not_selected_for_primary | L0 |
| A02 | A02_SR02_w4 | window_not_selected_for_primary | L0 |
| A03 | A03_SR01_w1 | window_not_selected_for_primary | L0 |
| A03 | A03_SR02_w1 | window_not_selected_for_primary | L0 |
| A03 | A03_SR02_w2 | window_not_selected_for_primary | L0 |
| A03 | A03_SR02_w3 | window_not_selected_for_primary | L0 |
| A03 | A03_SR02_w4 | window_not_selected_for_primary | L0 |

## Contrast / sensitivity panel (class-discrimination check)

The predeclared contrast panel (function anchors + neutral controls; 20 windows) is reported separately and is NOT part of the primary morphology-anchor analysis. Discrimination is **partial**: 2 of 3 morphology anchors cross the M effect floor (in partly-toxic regimes) while the function anchors and neutral controls stay flat (all Level 0) — but morphology anchor(s) A03 behave like a flat control, so morphology anchors are not cleanly separated from controls.

| anchor | class | window | co-response class | level |
|---|---|---|---|---|
| A04 | function_anchor | A04_SR01_w1 | window_not_selected_for_primary | L0 |
| A04 | function_anchor | A04_SR02_w1 | window_not_selected_for_primary | L0 |
| A04 | function_anchor | A04_SR02_w2 | window_not_selected_for_primary | L0 |
| A04 | function_anchor | A04_SR02_w3 | window_not_selected_for_primary | L0 |
| A04 | function_anchor | A04_SR02_w4 | window_not_selected_for_primary | L0 |
| A05 | function_anchor | A05_SR01_w1 | window_not_selected_for_primary | L0 |
| A05 | function_anchor | A05_SR02_w1 | window_not_selected_for_primary | L0 |
| A05 | function_anchor | A05_SR02_w2 | window_not_selected_for_primary | L0 |
| A05 | function_anchor | A05_SR02_w3 | window_not_selected_for_primary | L0 |
| A05 | function_anchor | A05_SR02_w4 | window_not_selected_for_primary | L0 |
| A06 | neutral_or_negative_control | A06_SR01_w1 | window_not_selected_for_primary | L0 |
| A06 | neutral_or_negative_control | A06_SR02_w1 | window_not_selected_for_primary | L0 |
| A06 | neutral_or_negative_control | A06_SR02_w2 | window_not_selected_for_primary | L0 |
| A06 | neutral_or_negative_control | A06_SR02_w3 | window_not_selected_for_primary | L0 |
| A06 | neutral_or_negative_control | A06_SR02_w4 | window_not_selected_for_primary | L0 |
| A07 | neutral_or_negative_control | A07_SR01_w1 | window_not_selected_for_primary | L0 |
| A07 | neutral_or_negative_control | A07_SR02_w1 | window_not_selected_for_primary | L0 |
| A07 | neutral_or_negative_control | A07_SR02_w2 | window_not_selected_for_primary | L0 |
| A07 | neutral_or_negative_control | A07_SR02_w3 | window_not_selected_for_primary | L0 |
| A07 | neutral_or_negative_control | A07_SR02_w4 | window_not_selected_for_primary | L0 |

## Output index

`anchor_panel_qc.csv` · `morph_anchor_dose_landscape.csv` · `morph_anchor_transition_windows.csv` · `morph_anchor_local_slope_ratios.csv` · `morph_anchor_mediation_like_attenuation.csv` · `morph_anchor_single_plate_pseudoscreen.csv` · `morph_anchor_no_replicate_recovery_summary.csv` · `morph_anchor_within_well_cell_association.csv` · `morph_anchor_within_well_summary.csv` · `morph_anchor_structure_function_classification.csv` · `figures/` (7) · `RUN_LOG.txt` · `sessionInfo.txt` · `output_hashes.csv`.


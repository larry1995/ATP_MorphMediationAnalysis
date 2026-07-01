# ATeam–morphology analysis glossary (v2 — expanded compound/window extension)

One-sentence definitions for the statistical, QC, feature, and interpretation terms used in the **v2 clean-cells** ATeam–morphology dose-response analysis and its **expanded compound/window methods-sensitivity extension** (effect-space / slope-space diagnostics).

Throughout, **A** = ATeam reporter signal (a mitochondrial-function proxy and, in the standardized diagnostics, a mathematical quantity — never given an ATP up/down interpretation) and **M** = a mitochondrial morphology or structural-texture endpoint. This analysis is **direction-neutral**: it asks whether the ATeam reporter signal and morphology *co-respond* across dose and whether their local dose-response slopes support *proportional local coupling*. It does **not** establish drug → ATeam → morphology mediation, drug → morphology → ATeam mediation, causal direction, or mechanism. All results are descriptive, cross-sectional, replicated dose-response, and hypothesis-generating.

This v2 glossary supersedes nothing: the original `ATeam_morphology_analysis_glossary.md` still applies to the strict named-window package. This file adds the v2 feature-profile and effect-space/slope-space vocabulary and the consolidated expanded-set terminology.

## Scientific-framing vocabulary (preferred terms)

| Term | One-sentence definition |
|---|---|
| ATeam reporter signal | The A endpoint treated as a fluorescence-based readout/proxy and a mathematical quantity, never given a directional ATP interpretation (never described as ATP rising or falling). |
| ATeam–morphology co-response | ATeam reporter signal and a morphology endpoint both changing over the same defined dose window, without any implied direction or cause. |
| Effect-space diagnostic | A figure/analysis placing each compound × dose at its standardized ATeam effect (x) and standardized morphology or entropy effect (y) versus DMSO. |
| Slope-space diagnostic | A figure/analysis placing each compound × window at its local ATeam dose-slope (x) and local morphology dose-slope (y). |
| Proportional local coupling | Within a specified dose window, ATeam reporter signal and morphology change together at a stable, reportable slope ratio that passes all strict QC gates (Evidence Level 4) — descriptive, not causal. |
| Nonproportional response | Both endpoints respond, but their relationship is curved, range-dependent, multi-regime, or not well summarized by a single slope ratio. |
| QC-limited | A window whose conclusion is capped by quality-control gates (e.g. low retention, weak denominator, saturation) rather than by biology. |
| Hypothesis-generating | A result that can guide follow-up experiments but is not sufficient to prove a mechanism, direction, or mediation. |
| Range-dependent proportionality | Apparent alignment with the common proportional line that holds over one dose range but not another (e.g. full range vs a high sub-range), and therefore not robust local coupling. |

## Core interpretation ladder

The evidence ladder is identical in spirit to v1; the central family now runs on the Winsorized-mean level endpoints.

| Term | One-sentence definition |
|---|---|
| Association | Two measurements vary together somewhere in the data, without requiring a dose-ordered response or implying that one causes the other. |
| Co-response | ATeam reporter signal and morphology both change over the same defined dose window. |
| Coordinated dose-associated co-response | Both endpoints change with dose in a reproducible, coordinated way over a defined window (Evidence Level 3). |
| Proportional local coupling | Within a window, the two endpoints move at a stable, reportable slope ratio passing all QC gates (Evidence Level 4). |
| Local | The interpretation applies only to the specified dose range analyzed, not necessarily to the full dose-response curve. |
| Coupling | Reproducible quantitative co-movement between ATeam reporter signal and morphology, not proof that one causes the other. |
| Causal mediation | A causal claim that one measured variable explains how treatment affects another, which this cross-sectional dose-response design cannot establish. |
| Evidence Level 0 | No usable response or insufficient QC support to make any claim. |
| Evidence Level 1 | Only one of the two endpoints shows a usable response (single-endpoint / A-dominant or M-dominant). |
| Evidence Level 2 | Association, single-endpoint response, or a distributional signal, but not coordinated dose-response. |
| Evidence Level 3 | ATeam reporter signal and morphology show coordinated, dose-associated co-response. |
| Evidence Level 4 | The window supports replicated proportional local coupling with a stable, reportable slope ratio. |
| Evidence Level 5 | Causal mediation or direction — **never assignable** from this cross-sectional screen. |
| A-dominant / M-dominant | Only the ATeam endpoint (A-dominant) or only the morphology endpoint (M-dominant) shows a usable dose response in the window. |
| Nonproportional / decoupled / indeterminate | Both respond but not proportionally; only one responds; or the window is too QC-limited to classify. |

## Effect-space and standardization terms

| Term | One-sentence definition |
|---|---|
| Effect vs DMSO | An endpoint's change measured relative to the plate-matched DMSO vehicle control. |
| Plate-matched DMSO reference | The mean of the same plate's DMSO main-vehicle wells, used as the per-plate baseline for standardization. |
| Standardized effect | A vehicle-referenced effect divided by the plate's DMSO standard deviation, so different endpoints become comparable. |
| a_sd | Standardized ATeam reporter effect vs DMSO: mean over the window × dose wells of (A_level_well − ref_p) / sd_p. |
| ecc_sd | Standardized eccentricity effect vs DMSO, computed the same way as a_sd. |
| entropy_sd | Standardized intramitochondrial-thickness entropy effect vs DMSO (Winsorized-mean entropy only). |
| Common through-origin line (dashed line) | A single shared slope fitted as ecc_sd ~ 0 + a_sd across compounds; a **descriptive** proportionality diagnostic, not evidence of mediation or direction. |
| Free-intercept association | The line ecc_sd ~ a_sd allowed its own baseline offset (intercept). |
| Compound/window-specific slope | A through-origin slope fitted separately within one compound × window. |
| Distance to the common line | The mean absolute residual of a compound's points from the dashed line; small distance = close to the shared proportional line. |
| Leverage | How strongly one compound's points influence the shared line, driven by a large standardized effect (large \|a_sd\|); a high-leverage near-flat trajectory can flatten/define the common line. |
| Ratio spread | The dispersion of the morphology/ATeam effect ratio across dose points, reported only where \|a_sd\| passes a safe-denominator threshold. |
| Safe-denominator threshold | The minimum \|a_sd\| (0.5) required before an effect-space ratio ecc_sd/a_sd is computed, to avoid dividing by a near-zero denominator. |

## Slope-space and dose-response terms

| Term | One-sentence definition |
|---|---|
| Dose window | A defined range of doses over which a relationship is estimated and interpreted. |
| Full dose range | A window spanning all available non-DMSO doses for a compound (read from the data, not assumed). |
| Low / high range | A window restricted to lower or upper concentrations (e.g. high range = doses from 3 to 10 µM inclusive). |
| Local slope | A dose-response slope estimated only within the specified window, via well-level lm(endpoint ~ log10(dose) + plate). |
| ATeam slope, b_A | The local dose-response slope of the ATeam reporter signal within a window. |
| Morphology slope, b_M | The local dose-response slope of the morphology endpoint within a window. |
| Slope ratio | b_M / b_A (morphology change per unit ATeam change), summarizing local co-movement; reported only when strict gates pass. |
| Reportable slope ratio | A slope ratio stable and well-bounded enough to pass every QC gate and be reported (shown filled in slope-space). |
| Withheld slope ratio | A slope ratio not reported because one or more QC gates failed (shown open in slope-space). |
| Through-origin slope | A slope from a line forced through zero, assuming no baseline offset. |
| Slope heterogeneity | Variation in the fitted slope across compounds, windows, or plates. |

## Single-cell and heterogeneity terms

| Term | One-sentence definition |
|---|---|
| Cell | One segmented cell, the smallest measured unit but **not** an independent treatment replicate. |
| Well | One treated culture well, the level at which summaries and replication are defined. |
| Plate | One physical assay plate, used as a replicate and batch unit (three plates here). |
| Biological treatment unit | The well (or plate), since cells within a well share one treatment and are not independent. |
| Well-level summary | A single value per well (e.g. a Winsorized mean or a variance) computed from its cells. |
| Cell-to-cell heterogeneity | Differences **between** cells within the same well (e.g. the variance of a per-cell feature across cells in a well). |
| Within-cell heterogeneity | Spatial variation **inside** an individual cell (e.g. the variance of pixel/eccentricity values within one cell), averaged to well level. |
| Cell-to-cell spread endpoint | The between-cell variance of A_level or M_ecc_level within a well, standardized vs the plate-matched DMSO spread. |
| Heterogeneity effect-space | An effect-space diagnostic on spread endpoints, showing that distributional (spread) changes can occur beyond mean shifts. |
| Mean shift vs spread response | A dose-dependent change in an endpoint's center (mean shift) versus a change in its dispersion (spread response). |
| Retention / survival | The fraction of the expected cell population remaining present, segmented, and usable after treatment and image QC. |
| Survivor bias | Distortion arising because only cells surviving treatment and QC are measured (a concern at low-retention high doses). |

> **Do not conflate** cell-to-cell heterogeneity (between cells in a well) with within-cell heterogeneity (inside one cell) in any figure title or caption.

## Feature and endpoint terms (v2 clean-cells profile)

| Term | One-sentence definition |
|---|---|
| v2 Winsorized-mean / variance / entropy profile | The v2 endpoint set based on per-cell Winsorized means (levels), variances (dispersion), and a thickness-entropy texture endpoint. |
| Winsorized mean P1–P99 | A mean computed after capping values below the 1st and above the 99th percentile to limit outliers. |
| A_level | The ATeam level endpoint: Winsorized mean P1–P99 of pixel values in ATeam Subcellular. |
| M_ecc_level | The morphology level endpoint: Winsorized mean P1–P99 of eccentricity in Morph Subcellular. |
| Eccentricity | A bounded (0–1) shape feature describing how elongated versus round an object is. |
| Within-cell variance endpoint | Variance of a per-cell feature computed inside each cell (e.g. A within-cell variance, eccentricity within-cell variance). |
| Intramitochondrial thickness entropy | A structural-texture endpoint: the normalized-share entropy of intramitochondrial thickness. |
| Entropy endpoint (primary form) | The **Winsorized mean P1–P99** of the thickness entropy — the only entropy summary used as a primary endpoint or in a primary figure. |
| Entropy median / MAD (excluded) | Median or median-absolute-deviation summaries of the entropy feature — **never** used as a primary endpoint, primary conclusion, or primary figure (hard rule). |
| Logit transform | A transformation mapping bounded (0,1) values onto an unbounded scale for a bounded-sensitivity check (e.g. entropy_logit). |
| Endpoint family | A grouping of related endpoints analyzed together (level, cell-to-cell spread, within-cell variance, entropy). |

## QC and gate terms

| Term | One-sentence definition |
|---|---|
| QC gate | A pass/fail rule a window must satisfy for a given conclusion to be reportable. |
| Strict gates | The primary, conservative QC rules (retention ≥ 0.60, denominator \|t\| ≥ 3.2, one-slope adequacy, plate consistency, leave-one-plate stability, Fieller bounded, saturation/floor absent). |
| Denominator strength | How strong and stable the ATeam dose-slope is, since it anchors the slope-ratio denominator (gate: \|t_A\| ≥ 3.2). |
| One-slope adequacy | Whether a single straight slope adequately fits the window (lack-of-fit test) rather than a curved or multi-regime pattern. |
| Single-regime vs multi-regime | Whether the window stays within one solvent regime / baseline (single-regime) or crosses regimes (multi-regime, which blocks Level 4). |
| Plate consistency | Whether the effect reproduces across plates, requiring slope-sign agreement in at least two of three plates. |
| Leave-one-plate stability | Whether the slope keeps its sign and significance when any single plate is dropped (fragility fails the gate). |
| Saturation / floor behavior | Cells piling up at the reporter's ceiling or floor, which distorts the measured slope and fails the gate if accumulation exceeds the flag. |
| Fieller boundedness | Whether the slope-ratio confidence interval is finite rather than unbounded (a structural blocker for a reportable ratio). |
| Ratio reportability | Whether a slope ratio passes every strict gate and can therefore be reported. |
| QC gate matrix | A grid (figS07) showing, per window, which gates pass/fail and the resulting evidence level. |

## Sensitivity and relaxation terms

| Term | One-sentence definition |
|---|---|
| Relaxation ladder | The ordered sequence of QC settings from strict → mild → moderate → large → unsafe used for sensitivity testing. |
| Mild / moderate / large / unsafe relaxation | Progressively looser QC settings (lower retention/denominator thresholds, dropped gates); "unsafe" turns off all relaxable gates, leaving only structural blockers. |
| QC relaxation ladder figure | figS08: per window, the highest supported conclusion at each relaxation level, with a star at the first level (if any) reaching Level 4. |
| Robust vs fragile vs unsafe-only | A conclusion that holds at strict settings (robust), appears only when QC is loosened (fragile), or appears only at the most permissive setting (unsafe-only, not trustworthy). |
| Gate proximity | How close a window is to passing a gate it currently fails (near-threshold candidates). |

## Statistical model terms

| Term | One-sentence definition |
|---|---|
| Well-level regression | lm(endpoint ~ log10(dose) + plate) fitted on well summaries, the basis for local slopes and gates. |
| Shared-design (SUR) covariance | The covariance of the ATeam and morphology dose-slopes from their common plate-adjusted design, used to build the Fieller interval. |
| Fieller interval | A confidence-interval method for a ratio of two estimates that can be unbounded when the denominator is weak. |
| Pearson correlation | A correlation measuring the strength of a straight-line relationship between two variables. |
| Spearman correlation | A rank-based correlation measuring monotonic co-movement, robust to outliers. |
| t-statistic | An estimate divided by its standard error, indicating how strong a trend is relative to noise. |
| Lack-of-fit test | A test of whether a straight-line model misses systematic curvature (drives one-slope adequacy). |

## Analysis-output terms (expanded extension)

| Term | One-sentence definition |
|---|---|
| Master window manifest | `expanded_window_manifest.csv`, the single source of truth (7 compounds, 13 windows) from which every expanded table and figure filters. |
| Name-resolution audit | A record mapping each requested compound spelling variant to its raw label and blinded id, so no requested compound is silently dropped. |
| Dose-availability audit | A per-compound × dose record of wells, cells, plates, retention, and full/high-range analyzability, read from the actual data. |
| Inclusion map | figS00: which compounds and dose windows entered the consolidated set and why. |
| Full-range effect-space | figS01: the cross-compound effect-space diagnostic with the common dashed line. |
| Full-vs-high zoom | figS02: whether a compound's alignment with the dashed line persists in its high (3–10 µM) sub-range (a range-dependence test). |
| Window slope-space | figS03: local ATeam vs morphology dose-slopes per window, open = ratio withheld, filled = reportable. |
| Dose curves by plate | figS04: per-plate endpoint-vs-dose curves for key windows, to check reproducibility across plates rather than aggregation artifacts. |
| Entropy effect-space | figS05: ATeam effect vs thickness-entropy effect (Winsorized-mean entropy only). |
| Heterogeneity effect-space | figS06: cell-to-cell spread effect-space, distinguishing between-cell from within-cell heterogeneity. |
| Distance-to-common-line table | A ranking of full-range compounds by mean residual to the dashed line and by leverage. |
| Public / name-free output | A shareable output using blinded identifiers instead of real compound names. |
| Internal unblinded output | A gitignored internal-only output that prints real compound names as labels only, never changing thresholds, windows, gates, or conclusions. |

## Interpretation rules recorded for the expanded set

- The **dashed common line** is a descriptive proportionality diagnostic, not evidence of mediation, direction, or mechanism.
- A compound whose alignment with the dashed line holds on the full range but **not** on its high sub-range is showing **range-dependent proportionality**, not robust local coupling.
- **Proximity to the dashed line among strong responders** must be read together with **leverage**: a high-leverage, near-flat, single-endpoint (A-dominant) trajectory can define the shallow line without indicating proportional coupling.
- A window reaching Level 4 only under moderate/large/unsafe relaxation is **not** a robust proportional-coupling result.
- **Evidence Level 5 (causal mediation/direction) is never assignable** from this cross-sectional screen.

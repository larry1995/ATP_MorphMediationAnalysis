# ATeam–morphology analysis glossary

One-sentence definitions for statistical, QC, and interpretation terms used in the ATeam–morphology dose-response analysis.

Throughout, **A** = ATeam reporter signal (a mitochondrial-function proxy, not a direct ATP measurement) and **M** = mitochondrial morphology. All conclusions are descriptive, replicated, cross-sectional dose-response; no causal direction or mediation is claimed.

## Core interpretation ladder

| Term | One-sentence definition |
|---|---|
| Association | Two measurements vary together somewhere in the data, without requiring a dose-ordered response or implying that one causes the other. |
| Co-response | ATeam reporter signal and morphology both change over the same defined dose window. |
| Coordinated dose-associated co-response | Both ATeam reporter signal and morphology change with dose in a reproducible, coordinated way over a defined window (Evidence Level 3). |
| Proportional local coupling | Within a specified dose window, ATeam reporter signal and morphology change together at a stable, reportable slope ratio that passes all QC gates (Evidence Level 4). |
| Local | The interpretation applies only to the specified dose range analyzed, not necessarily to the full dose-response curve. |
| Coupling | Reproducible quantitative co-movement between ATeam reporter signal and morphology, not proof that one causes the other. |
| Causal mediation | A causal claim that one measured variable explains how treatment affects another, which this cross-sectional dose-response design cannot establish. |
| Evidence Level 0 | No usable response or insufficient QC support to make any claim. |
| Evidence Level 1 | Only one of the two endpoints shows a usable response. |
| Evidence Level 2 | There is association, single-endpoint response, or a distributional signal, but not coordinated dose-response. |
| Evidence Level 3 | ATeam reporter signal and morphology show coordinated, dose-associated co-response. |
| Evidence Level 4 | The window supports replicated proportional local coupling with a stable, reportable slope ratio. |
| Evidence Level 5 | Causal mediation or direction, which is not assignable from this dataset. |
| Coupling class | A label describing the shape and interpretability of the ATeam–morphology relationship, such as nonproportional, decoupled, or indeterminate. |
| Nonproportional response | Both endpoints respond, but their relationship is curved, multi-regime, unstable, or not well summarized by a single slope ratio. |
| Decoupled response | Only one endpoint responds clearly, or ATeam reporter signal and morphology respond in different dose regimes. |
| Indeterminate | The data are too QC-limited, weak, inconsistent, or unstable to support a stronger classification. |
| Hypothesis-generating | A result that can guide follow-up experiments but is not sufficient to prove a mechanism. |

## Dose-response and coupling terms

| Term | One-sentence definition |
|---|---|
| Dose window | A defined range of doses over which a relationship is estimated and interpreted. |
| Named window | A pre-specified dose window chosen for a particular compound to be analyzed and reported. |
| Full dose range | A window spanning all available doses for a compound. |
| High dose range | A window restricted to the upper concentrations, such as the top few doses. |
| Dose-response slope | How much an endpoint changes per unit change in (log) dose. |
| Local slope | A dose-response slope estimated only within the specified window, not across the whole curve. |
| ATeam slope, bA | The dose-response slope of the ATeam reporter signal within a window. |
| Morphology slope, bM | The dose-response slope of the morphology endpoint within a window. |
| Slope ratio | The ATeam slope divided by the morphology slope, summarizing how the two endpoints co-move. |
| Reportable slope ratio | A slope ratio stable and well-bounded enough to pass QC and be reported. |
| Withheld slope ratio | A slope ratio not reported because one or more QC gates failed. |
| Through-origin slope | A slope from a line forced through zero, assuming no baseline offset. |
| Free-intercept slope | A slope from a line allowed its own baseline offset (intercept). |
| Slope-space plot | A figure placing each window at its (ATeam slope, morphology slope) coordinates. |
| Effect-space plot | A figure placing each condition by its standardized effect on each endpoint versus vehicle. |
| Standardized effect | An effect size rescaled (for example by variability) so different endpoints become comparable. |
| Effect vs DMSO | An endpoint's change measured relative to the vehicle (DMSO) control. |
| DMSO baseline | The vehicle-control reference level against which treatment effects are measured. |
| Plate-matched baseline | A vehicle baseline computed within the same plate to remove plate-to-plate differences. |
| Common slope | A single shared slope fitted across multiple compounds or windows. |
| Drug-specific or window-specific slope | A slope fitted separately for each compound or each window. |
| Slope heterogeneity | Variation in the fitted slope across compounds, windows, or plates. |
| Ratio spread | The dispersion of slope ratios across conditions, such as the high-versus-low quantile range. |

## Single-cell and heterogeneity terms

| Term | One-sentence definition |
|---|---|
| Cell | One segmented cell, the smallest measured unit but not an independent treatment replicate. |
| Well | One treated culture well, the level at which summaries and replication are defined. |
| Plate | One physical assay plate of many wells, used as a replicate and batch unit. |
| Biological treatment unit | The well (or plate), since cells within a well share one treatment and are not independent. |
| Cell subsample | A subset of cells drawn from a well for computation or summarization. |
| Well-level summary | A single value per well, such as a median or spread, computed from its cells. |
| Plate replicate | A repeat of a condition on a different plate, used to assess reproducibility. |
| Within-well association | Whether cells with higher ATeam reporter signal also differ in morphology inside the same well. |
| Median Spearman | The typical (median) within-well Spearman correlation summarized across wells. |
| Interquartile range, IQR | The spread between the 25th and 75th percentiles of a distribution. |
| Median absolute deviation, MAD | A robust spread measure equal to the median distance of values from their median. |
| q90–q10 spread | The distance between the 90th and 10th percentiles, capturing broad distributional width. |
| Variance | The average squared deviation from the mean, a non-robust measure of spread. |
| Cell-to-cell heterogeneity | Differences between cells within the same well. |
| Within-cell heterogeneity | Spatial variation inside an individual cell. |
| Heterogeneity transition | A concentration-dependent change in cell-to-cell spread or distribution shape, not necessarily a change in the mean. |
| Distributional transition | A dose-dependent change in the shape of a distribution beyond its mean. |
| Mean shift | A change in the average value of an endpoint with dose. |
| Location response | A dose-dependent change in the center (mean or median) of an endpoint. |
| Spread response | A dose-dependent change in the dispersion (spread) of an endpoint. |
| Survivor bias | Distortion arising because only cells surviving treatment and QC are measured. |
| Edge effect | Systematic differences in outer plate wells caused by evaporation or position rather than biology. |
| Segmentation filtering | Removing poorly segmented or artifactual objects before analysis. |

## QC and gate terms

| Term | One-sentence definition |
|---|---|
| Retention / survival | The fraction of the expected cell population that remains present, segmented, and usable after treatment and image-analysis QC. |
| QC gate | A pass/fail rule a window must satisfy for a given conclusion to be reportable. |
| Strict gates | The primary, conservative QC rules used to decide which conclusions are reportable. |
| Gate proximity | How close a window is to passing a gate it currently fails. |
| Near-threshold | A window that just barely fails a strict gate and would pass under modest relaxation. |
| Denominator strength | How strong and stable the morphology slope is, since it anchors the slope ratio's denominator. |
| Weak denominator | A morphology slope too near zero or too noisy to give a stable slope ratio. |
| One-slope adequacy | Whether a single straight slope adequately fits the window rather than a curved or multi-regime pattern. |
| Single-regime behavior | The endpoint changes in one consistent direction and manner across the window. |
| Multi-regime behavior | The endpoint's dose-response changes character across the window, for example rising then falling. |
| Plate consistency | Whether the effect reproduces across plates, here requiring agreement in at least two of three plates. |
| Saturation / floor behavior | Cells piling up at the reporter's maximum or minimum, which distorts the measured slope. |
| Fieller boundedness | Whether the slope ratio's confidence interval is finite rather than unbounded. |
| Ratio reportability | Whether a slope ratio passes every gate and can therefore be reported. |
| Retention QC | The specific gate checking that enough cells and wells were retained after filtering. |

## Sensitivity-analysis terms

| Term | One-sentence definition |
|---|---|
| Mild relaxation | A secondary setting that loosens only the retention and denominator-strength gates slightly. |
| Moderate relaxation | A secondary sensitivity setting that modestly loosens pre-specified QC rules to identify near-threshold candidates without replacing the strict primary result. |
| Large relaxation | A more permissive secondary setting that additionally drops plate consistency and further loosens gates. |
| Unsafe relaxation | The most permissive setting that turns off all relaxable gates, leaving only structural blockers. |
| Relaxation ladder | The ordered sequence of QC settings from strict to unsafe used for sensitivity testing. |
| Sensitivity analysis | Re-running conclusions under varied QC settings to see how robust or fragile they are. |
| Robust result | A conclusion that holds at the strict setting and does not depend on relaxing QC. |
| Fragile result | A conclusion that appears only when QC is loosened and disappears under strict rules. |
| Unsafe-only result | A conclusion that appears only at the most permissive setting and is therefore not trustworthy. |

> **Interpretation rule:** moderate relaxation is a secondary sensitivity layer for identifying near-threshold candidates, not the authoritative primary result unless explicitly justified and pre-specified.

## Statistical model terms

| Term | One-sentence definition |
|---|---|
| Correlation | A numerical summary of how two variables vary together, without showing whether either variable caused the other. |
| Pearson correlation | A correlation measuring the strength of a straight-line relationship between two variables. |
| Spearman correlation | A rank-based correlation measuring whether two variables move together monotonically, robust to outliers. |
| t-statistic | An estimate divided by its standard error, indicating how strong a trend is relative to noise. |
| Standard error | The estimated uncertainty (standard deviation) of a fitted quantity such as a slope. |
| Lack-of-fit test | A test of whether a straight-line model misses systematic curvature in the data. |
| Fieller interval | A confidence-interval method for a ratio of two estimates that can be unbounded when the denominator is weak. |

## Feature and endpoint terms

| Term | One-sentence definition |
|---|---|
| ATeam reporter signal | A fluorescence-based readout used as a proxy for mitochondrial function, not a direct ATP measurement. |
| Morphology endpoint | A quantitative measure of mitochondrial shape or texture serving as the "M" readout. |
| Mitochondrial morphology | The structural appearance of mitochondria, summarized by shape or texture features. |
| Eccentricity | A shape feature describing how elongated versus round an object is, ranging from 0 to 1. |
| Intramitochondrial thickness entropy | A texture feature summarizing variability of mitochondrial thickness within a cell. |
| Structural-texture entropy endpoint | A morphology endpoint based on the disorder or complexity of mitochondrial texture. |
| Winsorized mean P1–P99 | A mean computed after capping values below the 1st and above the 99th percentile to limit outliers. |
| Mean | The arithmetic average of a set of values. |
| Median | The middle value of a distribution, robust to outliers. |
| Variance endpoint | An endpoint summarizing dispersion using the variance of a per-cell feature. |
| Within-cell variance endpoint | An endpoint summarizing intracellular spatial variability using variance inside each cell. |
| Entropy mean | The average of an entropy texture feature across cells. |
| Entropy median | The median of an entropy texture feature across cells, not used as a primary entropy endpoint. |
| Entropy MAD | The median absolute deviation of an entropy feature across cells, not used as a primary entropy endpoint. |
| Logit transform | A transformation mapping bounded values in (0,1) onto an unbounded scale for modeling. |
| Bounded endpoint | An endpoint confined to a fixed range such as 0 to 1, which may need a logit transform. |
| Endpoint family | A grouping of related endpoints analyzed together, such as level, spread, or within-cell. |
| Primary endpoint | The main endpoint used for the authoritative conclusion. |
| Secondary endpoint | A supporting endpoint used for corroboration or sensitivity rather than the primary claim. |
| Feature profile | The specific set of features and summaries used to define endpoints in a given analysis version. |
| v1 median/MAD feature profile | The first version's endpoint set based on per-cell medians and MAD spreads. |
| v2 Winsorized mean / variance feature profile | The second version's endpoint set based on Winsorized means and variances. |

## Analysis-output terms

| Term | One-sentence definition |
|---|---|
| Conclusion heatmap | A per-window grid showing responses, QC pass/fail, and the highest allowed conclusion. |
| Slope-space figure | The main figure plotting each window by its ATeam and morphology slopes. |
| Dose-response curves by plate | Per-plate line plots of an endpoint versus dose within a window. |
| Heterogeneity-transition figure | A figure showing dose-dependent changes in cell-to-cell spread versus the mean. |
| Within-well Spearman figure | A figure summarizing within-well single-cell ATeam–morphology correlations across windows. |
| QC gate matrix | A grid showing which QC gates each window passes or fails. |
| QC relaxation ladder | A figure showing the highest supported conclusion per window across relaxation settings. |
| Inclusion map | A record of which windows entered the named-window screen and why. |
| Effect-space diagnostic | A figure comparing standardized effects on each endpoint versus vehicle. |
| Cross-drug exclusion-restriction diagnostic | A cross-compound check of whether ATeam effects predict morphology effects, used as a descriptive falsification test. |
| Public / name-free output | A shareable output using blinded identifiers instead of real compound names. |
| Internal unblinded output | An internal-only output that prints real compound names for the team. |
| Canonical blinded output | The authoritative, version-controlled results carrying blinded identifiers. |
| Blinding key | The restricted decode table mapping blinded identifiers to real compound names. |
| Unblinded label | A real compound or window name shown in place of a blinded identifier. |
| Frozen result | A finalized result treated as read-only so downstream reuse cannot alter it. |
| Additive table | A supplementary output added alongside canonical results without modifying them. |

## Strict versus relaxation thresholds

Values are read directly from the code; strict = relaxation level 0, moderate = relaxation level 2 on the five-step ladder (strict → mild → moderate → large → unsafe).

| Gate or parameter | Strict setting | Moderate-relaxation setting | What changed | Source file / code location |
|---|---:|---:|---|---|
| Retention / survival threshold | ≥ 0.60 of expected cells/wells retained | ≥ 0.40 retained | Numeric (0.60 → 0.40) | `scripts/blinded_named_window/sensitivity/s04_structured_qc_sensitivity.R` L75 (`retention_threshold`); strict constant `RETENTION_MIN` in `scripts/blinded_named_window/_config.R` L63 |
| Denominator strength threshold | morphology dose-trend \|t\| ≥ 3.2 | \|t\| ≥ 2.0 | Numeric (3.2 → 2.0) | `s04_structured_qc_sensitivity.R` L76 (`denominator_gate`); strict constant `DENOM_GATE_T` in `_config.R` L63 |
| One-slope adequacy | strict lack-of-fit test at α = 0.05 | relaxed lack-of-fit test at α = 0.01 | Logical + numeric (strict → relaxed; α 0.05 → 0.01) | `s04_structured_qc_sensitivity.R` L77 (`one_slope_rule`) and L50 (`ALPHA_RELAXED <- 0.01`); strict `ALPHA` in `_config.R` L63 |
| Single-regime / multi-regime rule | multi-regime windows blocked as a structural property | unchanged (not a relaxable dial) | Unchanged (regime is not one of the five relaxable gates) | `s04_structured_qc_sensitivity.R` L81–82 (`gate_cols` excludes regime); `single_regime_l` derived at L110–166 |
| Plate consistency rule | agreement across ≥ 2 of 3 plates (`two_thirds`) | `two_thirds` | Unchanged | `s04_structured_qc_sensitivity.R` L78 (`plate_consistency_rule`) |
| Saturation / floor rule | reporter ceiling/floor accumulation flag must be absent (`primary`) | relaxed: maximum ceiling/floor fraction < 0.5 | Logical (must-be-absent → allow < 50%) | `s04_structured_qc_sensitivity.R` L79 (`saturation_floor_rule`); label meaning in generated `results/blinded_named_window_single_cell/sensitivity/relaxation_level_definitions.csv` |
| Fieller boundedness rule | ratio confidence interval must be finite; never converted from unbounded to finite | unchanged (structural, never relaxed) | Unchanged (structural blocker) | `s04_structured_qc_sensitivity.R` L99–113 (`fieller_unbounded` token); `s03_make_sensitivity_figures.R` QC caption |
| Ratio reportability rule | reportable only if every gate passes | same rule; more windows qualify because upstream gates loosened | Unchanged rule; outcome differs | `s04_structured_qc_sensitivity.R` L115 and L195 (`reportable_l` / `ratio_reportable`) |

**From strict to moderate, four of the six relaxable dials move:** retention (0.60 → 0.40), denominator strength (\|t\| 3.2 → 2.0), one-slope adequacy (strict → relaxed, α 0.05 → 0.01), and saturation/floor (flag-absent → < 50% saturated); plate consistency and Fieller boundedness are unchanged, and multi-regime status is a structural blocker outside the relaxation ladder.

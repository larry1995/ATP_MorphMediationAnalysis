# Cross-drug exclusion-restriction diagnostic (single-cell, blinded)

ATeam reporter signal (A) vs morphology (M, per-cell median eccentricity).

## Purpose (read this first)

This is a **methods / sensitivity diagnostic**. It asks a single descriptive
question:

> Are the dose responses of several different drug/instrument perturbations
> consistent with **one common, through-origin proportional relationship**
> between the standardized ATeam reporter effect and the standardized
> morphology effect?

It is **descriptive and hypothesis-generating only**. It does **NOT** establish
causal mediation, a mechanism, or a direction between ATeam reporter signal and
morphology. The phrase "through-origin slope" denotes a descriptive proportionality
coefficient, not a structural/causal effect. See "How to interpret" below.

This layer is a blinded single-cell **re-computation** of the post-unblinded
provenance analysis `scripts/post_unblinded/07_crossdrug_iv_overid.R`; that
original script, its table, and its figure are left **unchanged**. See
`CROSS_DRUG_ER_PROVENANCE.md`.

## Input files

| Input | Role |
|---|---|
| `results/blinded/02_cell_table.rds` | Frozen blinded single-cell table (538,455 cells). Per-cell `A_level` (ATeam reporter signal), `M_level` (per-cell median eccentricity = morphology), `dose_uM`, `plate_id`, `well_id`, blind compound/condition ids, `analysis_role`. |
| `.atpmm_private/keys/01_unblinding_key_compounds.csv` | HIDDEN decode key. Used **only** to attach real names as labels to the **internal** copies; never read for any public output. |
| `cross_drug_ER_points_BLINDED.csv` / `..._unblinded.csv` | One row per drug/instrument x dose: `a_sd`, `ecc_sd`, `retention_surv`, `include_primary_ER_plot`, sign-consistency flags. |
| `cross_drug_ER_points_platelevel_{BLINDED,unblinded}.csv` | Per-plate `a_sd_plate` / `ecc_sd_plate` (before plate averaging). |
| `cross_drug_ER_model_summary.csv` | Slopes, F-tests, Pearson, Spearman. |
| `cross_drug_ER_filter_sensitivity_summary.csv` | Slope across retention x dose-ceiling grid. |
| `cross_drug_ER_ratio_summary.csv` | Descriptive morph/ATeam ratio spread. |
| `cross_drug_ER_leave_one_drug_out.csv` | Jackknife of the common slope over instruments. |

Figures are produced by `scripts/blinded_named_window/sensitivity/s08_cross_drug_ER_figures.R`.

## The 4-instrument set

**Found.** The four instruments of the original analysis are present in the frozen
blinded table and enter the diagnostic as the generic labels **Instrument_A,
Instrument_B, Instrument_C, Instrument_D** (blinded compound ids `Compound_002`,
`Compound_008`, `Compound_009`, `Compound_017`). Their mechanism / perturbation class
is withheld here to preserve blinding; real names appear only in the gitignored
internal copies.

## Exact filters

- **Primary window (legacy):** `retention_surv >= 0.60` AND `dose_uM <= 3`.
  -> **n = 26 points** across **4 instruments** (`include_primary_ER_plot == TRUE`).
- Single-agent conditions only (co-treatment conditions excluded upstream).
- `a_sd`, `ecc_sd` finite.
- **Filter-sensitivity grid:** retention floors `{0.5, 0.6, 0.7}` x dose ceilings
  `{<=1, <=3, full range}` (n = 12-34 per cell). The `retention>=0.6, dose<=3` cell
  is the legacy primary (n = 26).
- **Safe-denominator ratio gate (figure E only):** `|a_sd| >= 0.1` (23 usable
  dose-level ratios).

## Exact standardization formula

Plate-matched standardized effect vs the main **vehicle** baseline
(blinded condition `Condition_014`), identical in construction to the original
`07_crossdrug_iv_overid.R`:

For each `plate x drug x dose`:
```
p_A   = mean(A_level)  over cells of that condition on that plate
p_M   = mean(M_level)  over cells of that condition on that plate
b_A   = mean(A_level)  over VEHICLE cells on that plate        # vehicle plate location
b_M   = mean(M_level)  over VEHICLE cells on that plate
sd_A  = SD(A_level)    over the pooled VEHICLE cells           # vehicle cell-level SD
sd_M  = SD(M_level)    over the pooled VEHICLE cells

a_sd_plate   = (p_A - b_A) / sd_A
ecc_sd_plate = (p_M - b_M) / sd_M
```
Then aggregate across plates (plate differencing removes the plate/timestamp
confound):
```
a_sd   = mean(a_sd_plate)    over plates
ecc_sd = mean(ecc_sd_plate)  over plates
```
Retention / survival:
```
retention_surv = mean over plates of
                 (cells-per-well at the condition / cells-per-well at vehicle)
```
So `a_sd` / `ecc_sd` are in **pooled-vehicle-SD units**. (Standardization was
reproduced from the original exactly; it was not silently changed.)

## Model formulas and weights

All fits use the 26 primary points. **p-values are descriptive** (points are
clustered in 4 instruments, not iid).

| Key (in `model_summary`) | Formula | Result |
|---|---|---|
| `A_through_origin_unweighted` (**primary**) | `lm(ecc_sd ~ 0 + a_sd)` | slope = **0.071**, p = 0.284, R^2 = 0.046 |
| `A_through_origin_WLS_retention` | same, `weights = retention_surv` | slope = 0.054, p = 0.354 |
| `B_free_intercept` | `lm(ecc_sd ~ a_sd)` | intercept = -0.298 (p = 4.6e-04), slope = -0.072 |
| `C_slope_heterogeneity_through_origin` (**headline heterogeneity**) | 4 drug-specific through-origin slopes vs 1 common | **F(3,22) = 38.22, p = 6.7e-09** |
| `C_legacy_overid_slope_homogeneity` | `anova(ecc_sd~drug+a_sd, ecc_sd~drug+a_sd:drug)` | F(3,18) = 2.56, p = 0.087 (provenance cross-check) |
| `C_legacy_intercept_heterogeneity` | `anova(ecc_sd~a_sd, ecc_sd~drug+a_sd)` | F(3,21) = 11.99, p = 8.7e-05 |
| `D_pearson` | `cor(a_sd, ecc_sd)` | r = **-0.230** |
| `D_spearman` | Spearman | rho = **0.214** |

**Weights:** the primary common slope is **unweighted**; a `retention_surv`-weighted
WLS variant is reported alongside for transparency (it does not change the
conclusion).

**Descriptive ratio spread:** q90/q10 of `|ecc_sd| / |a_sd|` across usable
dose levels with a safe denominator (`|a_sd| >= 0.1`) = **91x** (median ratio 1.09).
This is descriptive only and is never treated as reportable proportional coupling.

## Figures (PNG + SVG, 300 dpi)

Public (blinded, this directory) and internal (real-name labels):
`internal_unblinded_review_package/cross_drug_exclusion_restriction/`.

| File stem | Content |
|---|---|
| `figS_cross_drug_ER_ATeam_to_morphology` | **MAIN.** a_sd vs ecc_sd; colour = instrument; size = retention; dashed common through-origin slope; dose-ordered trajectories. |
| `figS_cross_drug_ER_ATeam_to_morphology_dose_labels` | MAIN + ggrepel dose (uM) labels. |
| `figS_cross_drug_ER_faceted_by_drug` | One panel per instrument, shared axes, common dashed slope in every panel. |
| `figS_cross_drug_ER_filter_sensitivity_grid` | 3 retention x 3 dose-ceiling small multiples; per-panel slope + n. |
| `figS_cross_drug_ER_leave_one_drug_out` | Common slope all-instruments vs excluding each once (+/- 1.96 SE). |
| `figS_cross_drug_ER_ratio_spread` | Descriptive morph/ATeam ratio by instrument/dose (log scale, safe denominators). |
| `figS_named_window_ER_analogue_ATeam_to_morphology` | Bridge: 10 named-window local slopes (bA vs bM), open points, two Level-3 windows labelled. |
| `figS_cross_drug_ER_endpoint_family_small_multiples` | Level / cell-to-cell / (secondary) within-cell endpoint families, kept on separate panels. |

## How to interpret

- If the instruments shared **one** upstream proportional ATeam-morphology
  relationship, all points would fall near **one through-origin line with a
  stable slope**.
- The fitted common slope (0.071) is **near-flat and unstable**: the
  leave-one-drug-out fit jumps to ~1.30 when Instrument_D is removed, and the
  through-origin **slope-heterogeneity F is large (38.22, p = 6.7e-09)**.
- Instrument_D moves the ATeam reporter enormously (a_sd down to ~ -4.3) with
  near-zero morphology change, while Instrument_A/C move morphology strongly over
  a narrow ATeam range. These **heterogeneous, drug-specific trajectories argue
  against a single common proportional coupling relationship**.

## What this is NOT

- **NOT** evidence for causal mediation.
- **NOT** evidence for a direction (neither an A-to-M nor an M-to-A ordering).
- **NOT** a mechanism. The ATeam reporter is a saturating, pH-sensitive signal;
  these are standardized reporter effects, not a readout of ATP being made or used up.
- p-values are **descriptive** (4 instrument clusters, not iid).

The diagnostic can only describe whether the instruments are *mutually consistent*
with one proportional relationship. Here they are not.

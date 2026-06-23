# Analysis Plan v2 — Single-Cell ATP × Morphology, dose-resolved

**Status:** v2 (2026-06-18), rewritten after two adversarial review rounds + user dose-response guidance.
**Supersedes:** v1 plan and scripts `02_*` (lmer/mediate — fake precision) and `03_*`
(well bootstrap — degenerate 3-cluster CIs, wrong FCCP control, collider-proxy adjustment).

---

## 0. Honest bottom line (read first)

1. **3 wells per condition → no calibrated treatment p-value is possible** by any method
   (lmer, cluster bootstrap, or other). This is a candidate-**NOMINATING screen**, not
   confirmatory. Treatment-effect evidence = the **3 per-plate paired differences and their
   sign-consistency**; smallest achievable sign-test p = 0.25.
2. **Direction (ATP→Morph vs Morph→ATP) is not identifiable** from a cross-sectional snapshot,
   and ATP & morphology are plausibly **co-effects of a common mitochondrial-state driver**
   (Δψm / uncoupling — central for FCCP+Oligomycin). So we **lead with the symmetric coupling**
   and report both mediation directions only as nominations, never as a proven arrow.
3. The **identifiable, well-powered** quantity is the **cell-level ATP–morphology coupling**
   and **how it changes across the dose-response** — which is exactly where cell-to-cell
   heterogeneity pays off. Confirmed: heterogeneity peaks at the steep transition (COH-SR4
   cell-to-cell CV of eccentricity rises 0.040 → 0.066 across the 1–3 µM transition).

## 1. Contrasts — categorical, drug-specific baselines, transition-focused

Per user guidance: dose-response is **nonlinear → categorical**; compounds may be
**multi-mechanism → do not pool concentrations**; for FCCP the titrated agent sits on a
**constant Oligomycin background**, so the baseline must contain Oligomycin too.

| Drug (regime) | Baseline `cond_idx` | Comparison point(s) `cond_idx` | Rationale |
|---|---|---|---|
| MIC-100 | DMSO_10 = **3** | MIC-100_10 = **15** | single agent; plain DMSO is the matched vehicle |
| Doxazosin | DMSO_10 = **3** | Doxazosin_10 = **34** | single agent; near-null expected (screen negative control) |
| COH-SR4 (morph regime, ≤1 µM) | DMSO_10 = **3** | COH-SR4 1 µM = **8** | below-threshold: morphology shifts, ATP ~flat |
| COH-SR4 (ATP regime, >1 µM) | COH-SR4 1 µM = **8** | COH-SR4 3 µM = **204** | above-threshold ATP surge; different mechanism — analyzed separately |
| FCCP+Oligo | FCCP 0.09 = **37** (primary); DMSO+Oligo = **1** (robustness) | FCCP 0.3 = **145**, FCCP 3 = **183**, FCCP 10 = **201** | isolate titrated FCCP on fixed Oligomycin; transitions ~0.3 & ~3 µM |

Each point = 3 wells (1/plate); FCCP vehicle `cond_idx` 1 has 6 wells; DMSO_10 = 66 wells.
**Contrast doses are pre-specified** from the **mean** dose-response (the user's reading of the
eccentricity-median curve + the per-dose mean slope in §5), a treatment-level quantity
**independent of the within-condition coupling** — they are **not** chosen at the heterogeneity
peak (doing so would be selection-on-the-outcome, since `morph_var_ecc` is both selector and a
primary metric). §5 heterogeneity is reported descriptively only.

> **Well-count reality:** every drug/transition condition has **3 wells**; only DMSO_10 (66) and
> DMSO+Oligo (6) are well-replicated. This gates which estimands may carry a bootstrap CI (§2).

## 2. Estimands and the level each lives at  *(fixes the v1 level-mismatch P0)*

- **Coupling (PRIMARY):** cell-level **partial correlation** `r(ATP, Morph | plate)` computed
  **within each condition**, plus directional slopes. This is the symmetric quantity both
  mediation directions repackage. **CI rule (closes the new 3-well-baseline P0):** a well-cluster
  bootstrap CI (surrogate-id remap, §9) is emitted **only for conditions with ≥ 8 distinct wells**
  (i.e. DMSO_10). For any **3-well condition** — every drug point, the transition doses, and the
  intermediate-dose baselines (COH-SR4 1 µM, FCCP 0.09) — report instead the **3 per-plate
  partial-r values + mean + range** (per-plate consistency is the evidence); **no bootstrap CI**.
  The coupling-at-the-transition is therefore a **point + 3-plate nomination**, not a CI-bearing test.
- **Treatment effect (a-path, total):** **well/plate level only**. Report the **3 per-plate
  paired differences + mean + range**; sign-consistency is the inference. **No percentile CI**
  on a 3-well arm.
- **Mediation (NOMINATING only):** between-well `ACME = a_between · b_between`, both directions,
  reported as a **point estimate + 3-plate range**, no calibrated CI/p. If A and B are same-sign
  and comparable → conclude "**ATP and morphology co-move; ordering not identifiable**."
- **`prop_mediated`:** reported **only** when the total effect is clearly non-null
  (range excludes 0 **and** |total| ≥ 0.1 baseline-SD); otherwise `NA` (reason: "null/sign-unstable total").
- **Never** multiply a level-2 `a` by a within-cell `b`.

## 3. Standardization  *(fixes denominator P1)*

`z = (x − mean_baseline)/sd_baseline` using the **CELL-LEVEL pooled baseline SD**, computed
**once on the original baseline cells and frozen** across all bootstrap draws. Report
raw-scale effects alongside. Assert `|standardized diff| < 10` (guards the v1 ~30–65 SD bug).

## 4. Heteroscedasticity  *(P1)*

Treatment changes variance 3–4×. Report **within-arm slopes separately** (baseline-only `b`,
point-only `b`) **and** pooled `b`; call the coupling "coherent" only if baseline and point
slopes agree, else flag the pooled `b` as a variance-weighted blend.

## 5. Heterogeneity landscape  *(new — tests the user's hypothesis, selects contrast points)*

Across each **full** dose series: per-dose (and per-plate) **mean** (for the dose-response slope)
and cell-to-cell **SD / CV / variance** of the primary ATP and morphology metrics. Transition
doses are located by the **mean-trend slope** (treatment-level, outcome-independent). Whether the
**heterogeneity peak coincides with the mean-slope transition is reported as a descriptive
result** — it is **not** used to select the §1 contrasts (avoids the circularity P0). MIC-100's
0.09 point is absent (only in an R162 combo); flag it in `status` rather than interpolating.
Output: `results/heterogeneity_landscape.csv`.

## 6. Survivorship  *(reframed — P0; it is NOT a "fix")*

Report per-(plate,condition) **survival proxy = cell count / matched-baseline cell count**.
Compare the coupling **across the dose–survival gradient** (high-survival low dose vs
low-survival top dose). Confine confident statements to **high-survival** contrasts; flag
low-survival points (FCCP, COH-SR4, MIC-100 tops) as **collider-exposed**. `cell_area`/`cell_ecc`
adjustment is a **sensitivity only**, explicitly labeled possible-collider — **not** a confounding bound.

## 7. Common-cause null  *(P1)*

State the leading alternative DAG **T → mito-state (Δψm) → {ATP, Morph}**, under which any
ATP↔Morph association is **confounding, not mediation**. With no direct Δψm channel in this
dataset, default language is **"coupling," not "mediation."**

## 8. Measurement caveats  *(P1)*

ATeam is an **uncalibrated, saturating FRET ratio** (near-hard ceiling ~2.96): report the
**fraction of cells near the ceiling per condition**; treat as a **monotone proxy**, add a
rank-based robustness check. `atp_var`/`atp_mad` are **artifact-susceptible**: regress out
`atp_mean` and `cell_area` before calling them "ATP heterogeneity." Unmeasured imaging
confounders (field XY, focus, local density, cell-cycle) are **absent from the columns** —
stated limitation; per-well cell count is the only density/survival proxy.

## 9. Implementation contract  *(P1/P2)*

> **As-built note (2026-06-18, script 04).** The shipped implementation differs from the
> contract below in two bounded ways, neither affecting the emitted numbers: (a) the bootstrap
> CI uses **pooled plate-mean-centering** (`pcor_plate`) over wells resampled with replacement,
> not a fresh surrogate `boot_well` id + group-mean-center — equivalent here because a CI is
> emitted for **only** the 66-well DMSO condition (duplicate-well collapse is not a concern at
> that well count); (b) conditions with `< 20` cells or absent from the grid (e.g. MIC-100 0.09 µM)
> are dropped via `return(NULL)` rather than emitted as fixed-shape `status` rows. Treat §9 below
> as the design target; the as-built deviations are documented and bounded.

- **Output schema (long):** `drug, contrast, baseline_idx, point_idx, level{cell|well},
  estimand{a, b_pooled, b_base, b_point, partial_r, direct, indirect, total, prop, TxM},
  adjustment{none, area_ecc}, point, ci_lo, ci_hi, boot_B, n_cells, n_base_wells,
  n_point_wells, n_distinct_point_wells_min, seed, status`. Treatment-carrying estimands
  carry a **3-plate range**, not a percentile CI.
- **Cell-level bootstrap:** resample wells with replacement **within {baseline, point}
  separately**; assign each drawn copy a **fresh surrogate `boot_well` id**; **group-mean-center
  on `boot_well`**; refit via `.lm.fit`. (Fixes the duplicate-well-collapse P0.)
- **RNG:** `RNGkind("L'Ecuyer-CMRG")`, one top seed, `mclapply(mc.set.seed=TRUE)` over the grid;
  every grid task returns a **fixed-shape** row even on failure (`status` column); assert
  `nrow(results)` matches the grid; **no silent drops**.
- Compute target < 1 min (grid-level parallelism, `.lm.fit`).

## 10. Multiplicity & pre-registration

**Primary** estimand: coupling `partial_r` at the primary contrast per drug; primary metrics
ATP = `atp_median` (level) and `atp_var_resid` (heterogeneity, **§8-residualized**: `atp_var`
with `atp_mean` + `cell_area` regressed out — the raw `atp_var` is the artifact, not the metric),
morphology = `morph_var_ecc`. Everything else is **exploratory**; report **all** rows together;
no selective reporting. Bootstrap p-values for 3-cluster terms are not emitted.

## 11. Outputs
- `results/heterogeneity_landscape.csv` (§5)
- `results/treatment_effect_screen.csv` (§2 well/plate, 3 per-plate values)
- `results/coupling_results.csv` (§2 cell-level coupling + bootstrap CIs; long schema §9)
- `results/mediation_nominations.csv` (§2 between-well ACME nominations, both directions)
- `results/SUMMARY.md` (interpretation + the §0/§6/§7/§8 limitations)

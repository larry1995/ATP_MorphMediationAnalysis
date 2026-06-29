# Quarantined Post-Unblinded Provenance Summary

This file is not part of the active blinded primary pipeline. It is retained for provenance only, is not used for transition selection or response classification, and may contain superseded biological assumptions or terminology.

# ATP × Morphology — Dose-Resolved Coupling Screen (v2 results)

**Analysis:** `scripts/04_dose_resolved_coupling.R` (+ `05_figures.R`); plan `docs/analysis_plan.md` v2.
**Seed:** 20260618. **Supersedes** scripts 02/03 (lmer fake precision / degenerate 3-well bootstrap).
**Numbers below were recomputed from raw and reproduce the regenerated CSVs.** Note the control
coupling is **sensitive to whether the morphology side is mean-corrected** — 0.117 with ATP-side-only
residualization, **0.067 once `morph_var_ecc` is symmetrically mean(+area)-corrected** (Robust result 2);
the earlier "robust to residualization choice" claim held only for the ATP side.

## Bottom line (honest)
The central aim — *use cell-to-cell heterogeneity to resolve ATP↔morphology ordering at the
dose-response transition* — is **inconclusive**. The cell-level coupling is **weak** (control
r ≈ **0.07–0.12** — 0.117 with ATP-side-only correction, **0.067 once the morphology side is
mean-corrected symmetrically**; ≤1.4% shared variance) and, at exactly the 3-well transition doses
where the aim needed it, **un-pinnable** (per-plate r ranges up to 0.30, larger than the estimate).
Direction is not identifiable from a cross-sectional snapshot regardless. **And at ≤0.5% shared variance the
data cannot distinguish a weak shared-mitochondrial-state coupling from ATP and morphology *independently*
tracking dose — so a shared upstream mito-state is the leading hypothesis to test, not a result this screen
establishes.**

What the screen **does** support, plate-robustly:
1. a reproducible **dose-response landscape** (below), and
2. **heterogeneity couples to heterogeneity** (not level-to-morphology) in the well-powered control,
   though weakly.

*Two later analyses (scripts 07–08, 2026-06) add positive evidence the v2 bottom line could not — see the **Update** section directly below: a cross-drug exclusion-restriction test rejects **simple** ATP→morphology, and an added-compound register shows the coupling is **heterogeneous across compounds**, not universal.*

## Update (2026-06): direction tests + added-compound coupling (scripts 07–08)

Both analyses keep the honest posture (single cross-sectional snapshot, no ΔΨm channel).

**A. Cross-drug exclusion-restriction IV — `scripts/07_crossdrug_iv_overid.R` (committed).**
The symmetric partial r cannot orient ATP↔morph and there is no time axis; the one remaining lever on existing data is a cross-drug exclusion restriction — use ETC/energetic-only drugs (MIC-100, Dihydrorotenone, Pyridaben, R162) as ATP-only instruments. If ATP were upstream, an ATP-depleting drug must move morphology and the morph-per-ATP ratio must be constant across instruments.
- **Result: rejects *simple* ATP→morphology**, carried by the assumption-light **MIC-100 negative control** — the strongest, cleanest ATP depleter (ATP **−4.34 SD** within the survivor-clean dose≤3 µM IV window; cf. the v2 table's −7.6 SD over the full 10 µM window under a different standardization) leaves morphology essentially flat (**−0.02 SD**, never |≥|0.3), while the Complex-I drugs move morphology on a near-flat ATP axis.
- Supporting (weaker): through-origin structural slope null (**0.071, p=0.28**; with-intercept −0.072); the *proper* **slope-homogeneity over-identification is only marginal (F=2.56, p=0.087)** — not the conflated intercept+slope test (intercept-heterogeneity p=9×10⁻⁵) that an earlier draft wrongly headlined. 26 instrument×dose points, 4 instruments, survivor-clean (surv≥0.6, dose≤3 µM).
- **Scope:** the exclusion restriction (ETC block touches morphology *only* via ATP) is unverified — Complex-I block also lowers ΔΨm, which fragments mitochondria independently of ATP — so this **rejects simple ATP→morph and nominates a ΔΨm-parallel route**; it does not prove an arrow, and the reverse (morph→ATP) is structurally untestable (no fission/fusion-selective drug, no ATP-clamp). Outputs: `crossdrug_iv_{instrument_doses,instrument_ratios,summary}.csv`, `figures/fig_crossdrug_iv_overid.png`.

**B. "3-point" local-linear dose-coupling of 4 added compounds — `scripts/08_threepoint_doseresponse_coupling.R`.**
A **descriptive** dose-coupling register (these compounds are *not* ATP-only ETC inhibitors, so they are kept OUT of the IV/direction panel). Per compound: well-level (3 wells/concentration, plate FE) standardized slopes vs DMSO of ATP (`bA`) and morphology (`bM`) on **log10-dose**, survivor-clean (surv≥0.6); a slope ratio `bM/bA` (Fieller CI) is reported only when the ATP first stage is strong (|t|>3.2) and not wrong-sign. Estimable survivor-clean windows have 3 concentrations × 3 plates = 9 wells (AMPK, Chelerythrine); Visomitin/CIL56 collapse to 0.5 µM only (3 wells, underpowered).
- **AMPK activator 2 (3/5/10 µM) — the one reportable ratio: `bM/bA = 3.41`, Fieller [2.08, 6.09]** (`bA`=−0.93, t=−6.9; `bM`=−3.16, t=−10.5). ATP depletes *and* morphology moves, proportionally → **coupled**.
- **Chelerythrine** (1/1.5/3 µM): morphology moves (`bM`=−2.14) but ATP first stage weak (t=−2.35) → no ratio.
- **Visomitin / CIL56**: responsive window (0.5–3 µM) is almost entirely in the death cliff (only 0.5 µM survivor-clean) and ATP shows **wrong-sign rises** (suspected pH/ratiometric artifact) → no ratio.
- **Integrated read: ATP↔morphology coupling is *heterogeneous*, not universal.** AMPK activator 2 couples tightly; the strongest ETC depleter (MIC-100, in A) leaves morphology flat. Morphology is therefore **not a simple universal function of ATP** — consistent with a compound-specific / ΔΨm-parallel picture. Still descriptive co-response, not direction. Outputs: `threepoint_doseresponse_{slopes,sensitivity,wellpoints,qc}.csv`, `figures/fig_threepoint_doseresponse.png`.

*Robustness:* the compound→cond_idx→dose map is guarded by a `stopifnot` cross-check against the `categories.csv` PositionName labels (`[check] all 15 ... match`), added after a dose-label swap was found and corrected — so a future mapping drift fails loudly rather than silently flipping a result.

## Robust results

**1. Cross-cell spread of *median* eccentricity rises at the COH-SR4 transition — a real, mean-decoupled increase, but on a non-registered metric (descriptive, plate-robust).**
The rising quantity is the cross-cell spread of `morph_med_ecc` (each cell's median eccentricity). The
**raw CV** rises ~0.042 at 1 µM → ~0.063–0.066 at 1.5–3 µM on **all three plates** (`cv_DST1/2/3`), but
raw CV inflates as the bounded mean falls — so the key test is whether the spread also rises under
**mean-independent** measures. It does: across 1→3 µM the **logit-scale SD rises +27% and the MAD +42%**
(`logit_sd` / `cell_mad` columns) — a **genuine spread increase, not a CV/mean-collapse artifact** (raw CV
overstates the magnitude ~2×). Two honest caveats: (i) this is **not** the pre-registered fragmentation
primary `morph_var_ecc` (whose CV is highest at the lowest dose, ~0.36 at 0.09 µM, drops to ~0.25 around
1–1.5 µM, and is only ~0.29 at 3 µM — no transition peak); and (ii) the survivor-clean core is the
**1→1.5 µM** step (logit-SD +15%, MAD +24%, at flat survival 0.74→0.74), while the 1.5→3 µM increment
coincides with ~65% cell loss (collider-exposed; eccentricity is bounded so raw CV inflates further).
FCCP spread is elevated only at 3 & 10 µM. (Real morphology observation; it does **not** by itself
resolve the ordering aim.)

**2. The strongest cell-level coupling is heterogeneity↔heterogeneity — but it is weak and shrinks ~2× under symmetric correction.**
Control (66-well DMSO) partial r(`atp_var_resid`, `morph_var_ecc` │ plate) = **0.117** [boot CI
0.107–0.125] → **r² ≈ 1.4%**. *But this residualized only the ATP side.* `morph_var_ecc` itself
co-depends on its own median (cor ≈ −0.31), and applying the **same** mean(+area) correction to the
morphology side (`morph_var_ecc_resid`) drops the **fully-symmetric** coupling to **r = 0.067**
[0.058–0.075], **r² ≈ 0.44%** — i.e. roughly two-thirds of the apparent shared variance was
morphology mean-variance leakage, not ATP↔morph coupling. The ATP-side-only result is **not** the
artifact source via *area* (`cor(cell_area, morph_var_ecc) ≈ −0.008`; area-only correction leaves
r ≈ 0.117); the unaddressed confound is `morph_var_ecc`'s own **mean**. The ATP-*level* × morph
pairing is smaller still (r = 0.020, r² 0.04%). **Honest read: the ATP↔morphology coupling is at most
r ≈ 0.07 (≤0.5% shared variance)** in the well-powered control — a weak common-driver signal, not a
strong mediator path. The largest single control coupling is `atp_var_resid × morph_med_ecc` =
**−0.170** (r² 2.9%) — but that is the **maximum of a 64-row exploratory grid** (post-hoc extremum,
not pre-registered) and pairs dispersion with a *level*, not the registered dispersion↔dispersion.

**3. Treatment effects (per-plate, baseline-cell-SD standardized; plate-consistent):**
| Contrast | ATP (median) | morphology | read |
|---|---|---|---|
| MIC-100 (DMSO→10) | **−7.6 SD (≈49% drop)** | ecc −0.4 | strong, correctly-signed ATP depletion |
| COH-SR4 ≤1 µM (DMSO→1) | −0.66 SD (modest ↓) | **ecc −2.2 SD** | morphology-dominant |
| COH-SR4 >1 µM (1→3) | **+4.5 SD** | ecc continues to −4 SD | ATP rises only here |
| FCCP 0.09→10 | +2.0 SD (see caveat) | ecc −0.7 (var inconsistent) | **wrong sign for an uncoupler** — see below |
| Doxazosin (DMSO→10) | ~0 (−0.25 SD) | ecc −0.5 | near-null (screen control) |

(`−7.6 SD` for MIC vs `−2.2 SD` for COH are **not** cross-comparable — each is standardized by its
own metric's control SD; MIC's raw effect is a ~49% ATP drop.)

## Corrections / things NOT to over-read

- **FCCP+Oligomycin "ATP rise" is almost certainly not real ATP.** An uncoupler on a fixed
  ATP-synthase block should *collapse* mitochondrial ATP; a **rise** is the wrong sign. The top
  FCCP point retains ~95% of the Oligomycin-vehicle cells/well and ~67% of the FCCP 0.09 µM
  baseline, so the old DMSO-relative "~32% survival" read was not the right FCCP contrast. A
  **pH-sensitive ATeam ratiometric artifact**, Oligomycin-background selection, and/or survivor
  composition remain more plausible than a treatment-driven ATP increase. MIC-100 depletes in the
  expected direction, confirming the sensor can read depletion. *Among the three, survivor-composition
  is the **least** likely (top-dose FCCP retains ~95% of the Oligo-vehicle); the rising near-ceiling
  fraction points to the **pH/saturation ratiometric** explanation.*
- **The COH-SR4 ">1 µM ATP surge" (+4.5 SD) gets the same scrutiny as FCCP and may also be artifactual.**
  It co-occurs with exactly the signature used to discredit the FCCP rise: heavy survivor selection
  (retention 0.74→0.35 across 1→3 µM) and 2.2× per-cell ATP-SD inflation (0.135→0.302). And if COH-SR4
  acts as a partial uncoupler, the *expected* ATP direction is **down**, not up. So treat the surge as a
  **candidate ratiometric/survivor artifact**, not a confirmed ATP increase, unless an orthogonal
  readout supports it — flagging the FCCP rise while endorsing the COH rise would be an inconsistent
  measurement standard. (The atp_var_resid-based reads at COH 3–10 µM are also nuisance-extrapolated;
  see Limitations.)
- **COH-SR4 is dose-ordered, not two clean mechanisms.** Eccentricity declines first (−2.2 SD by
  1 µM, with a *modest* ATP decrease — not "flat"), and the median-ATP surge appears only >1.5 µM;
  but eccentricity keeps dropping *through* the ATP-surge zone (to ~−4 SD at 3–10 µM), so the two
  transitions **overlap at 1–1.5 µM**. "Morphology precedes ATP" is a **nomination**, not an
  established two-mechanism claim.
- **Direction is non-identifiable.** The two orderings give **wildly different, often opposite-sign**
  indirect estimates (e.g. MIC-100 +1.01 vs −0.09) — itself a signature of non-identification. And
  partial r is symmetric (= √(b_morph·b_atp)), so the slope asymmetry (0.038 vs 0.358) is just the
  **variance ratio**, carrying **no** directional information.
- **`mediation_nominations.csv` is degenerate for the 3-well-baseline contrasts** (COH-SR4 >1 µM,
  FCCP 0.09→X): the well-level model has residual df ≈ 1, so `b_between` there is noise — read those
  rows **only** as a co-movement (ΔATP, Δmorph) direction (`b_resid_df`/`note` columns flag them).
  `prop_mediated` is uniformly NA (no calibrated total at 3 wells).

## Limitations
- **3-well treatment replication** caps all treatment inference (sign-test floor p = 0.25); nominating screen only.
- **Survivor/collider:** retention is now computed against the matched plate/baseline wells, not a
  3-vs-66-well pool. COH-SR4 high doses are low-retention relative to DMSO (~32–36%; COH 1→3 µM
  contrast ~48%); MIC-100 top dose retains ~59%; FCCP top dose retains ~95% relative to
  DMSO+Oligomycin vehicle and ~67% relative to FCCP 0.09 µM. Low-retention contrasts are
  collider-exposed. `cell_area`/`cell_ecc` adjustment is a possible-collider sensitivity, not a
  confounding bound.
- **ATeam** is uncalibrated, **ratiometric and pH-sensitive**, and saturating (ceiling ~2.96, though
  <0.5% of cells are near it here) — treat as a monotone, condition-relative proxy, not absolute ATP.
- **Unmeasured imaging confounders** (field XY, focus, local density, per-cell mito-object count,
  cell-cycle) are absent from the columns. In particular `morph_var_ecc` and `atp_var` both co-depend
  on the (unmeasured) segmented-object count — an additional shared-confounder route into the coupling.
- **`atp_var_resid` is extrapolated outside the well-powered control.** The nuisance fit
  (`atp_var ~ atp_mean + cell_area`) is trained on each family's baseline and predicted onto point
  conditions whose ATP is far outside baseline support — MIC 0.5→10 µM and COH 3→10 µM have **50–99.9%**
  of cells beyond the baseline `atp_mean` 5–95% band (`atp_mean_frac_outside_baseline` /
  `resid_extrapolated` columns). The **headline r (0.067/0.117) is a within-DMSO quantity only**;
  `atp_var_resid` coupling/treatment/dose reads at those point conditions are not interpretable as
  "ATP heterogeneity with mean/size removed."
- **No direct membrane-potential (ΔΨm) channel.** For an uncoupler-on-ATP-synthase-block design, ΔΨm
  (TMRM/JC-1) is the diagnostic readout; without it, "uncoupling," "mito-state," and the common-cause
  DAG `T → ΔΨm → {ATP, Morph}` are **unfalsifiable** here, and pH-sensitive ATeam cannot substitute.
  A TMRM or PercevalHR co-channel is the recommended follow-up.
- **The DMSO bootstrap CI [0.107–0.125] is a precision interval on a cell-level estimate** (numerically
  ≈ a cell bootstrap); it is **not** treatment/well-level uncertainty — well is the experimental unit and
  every drug arm has only 3 wells.

## Outputs
**Script 04 (v2):** `heterogeneity_landscape.csv` · `treatment_effect_screen.csv` · `coupling_results.csv` ·
`coupling_by_dose.csv` · `mediation_nominations.csv` · `figures/` (fig1 dose-response+CV, fig2 coupling-by-dose, fig3 screen).
**Script 07 (cross-drug IV):** `crossdrug_iv_{instrument_doses,instrument_ratios,summary}.csv` · `figures/fig_crossdrug_iv_overid.png`.
**Script 08 (3-point added-compound coupling):** `threepoint_doseresponse_{slopes,sensitivity,wellpoints,qc}.csv` · `figures/fig_threepoint_doseresponse.png`.

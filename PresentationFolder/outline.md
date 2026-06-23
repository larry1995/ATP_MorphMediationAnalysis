# Single-cell ATP × Mitochondrial Morphology — dose-resolved coupling screen
### Lab presentation outline · **ongoing / future project** · H. Cheng, Gerencser Lab · 2026-06-22

Source of record: `results/SUMMARY.md` (post 5-reviewer academic review, Minor-revision applied).
Every number here reproduces from raw via `scripts/04` + `06`. Figures in `Presentation/figures/`.

---

### Slide 1 — Title
**Single-cell ATP × mitochondrial morphology: a dose-resolved coupling screen**
*Ongoing / future project.* Live ATeam (FRET ATP biosensor) + mitochondrial morphology in a
chronic small-molecule screen. What we can — and cannot yet — conclude, and the experiments that close the gap.

### Slide 2 — The question
- Beta-cell mitochondrial dysfunction in T2D couples **ATP** and **mitochondrial morphology** — but which drives which?
- **Premise:** use single-cell heterogeneity in a chronic drug screen to *order* ATP ↔ morphology, strongest where the dose-response is steep.
- Readouts (per cell): **ATeam** ratio = ATP proxy; **morphology** = mitochondrial eccentricity / fiber metrics.

### Slide 3 — Data & design  *(figure: none / schematic)*
- **538,455 cells · 720 wells · 3 plates (DST1/2/3) · 218 conditions** (DMSO + 9-point dose-responses of FCCP+Oligomycin, MIC-100, COH-SR4, Doxazosin, …).
- Cross-sectional snapshot (one frame/cell).
- **The binding constraint: every drug/dose = 3 wells (1/plate).** Only DMSO_10 (66 wells) is well-replicated. This governs everything downstream.

### Slide 4 — How we analyzed it (and what we refused to do)
- **Nominating screen, not confirmatory:** with 3 wells/condition, **no calibrated treatment p-value exists** (sign-test floor p = 0.25). Evidence = 3 per-plate paired differences + sign-consistency.
- **Rejected** on review: lmer + `mediate()` (fake precision — SE collapses to cell count) and a 3-well cluster bootstrap (degenerate). Bootstrap CIs emitted **only** for the 66-well control.
- **Direction non-identifiable** (cross-sectional + plausible common ΔΨm driver) → report symmetric coupling, never an arrow.

### Slide 5 — Robust result 1: the dose-response landscape  *(figure: fig1_doseresponse_cv)*
- **MIC-100 depletes ATP −49% (−7.6 control-SD), correctly signed** — confirms the sensor *can* read ATP loss (sanity check).
- **COH-SR4 is dose-ordered:** eccentricity collapses by ≤1 µM (−2.2 SD); median-ATP changes only >1.5 µM.
- Doxazosin ≈ null (built-in screen control).

### Slide 6 — The heterogeneity rise is real — but on a different metric  *(figure: fig6_metric_substitution)*
- The cross-cell spread of **median eccentricity (shape)** genuinely **rises** across the COH-SR4 1→3 µM transition, and it **survives mean-decoupling** (logit-SD +15%, MAD +24% over 1→1.5 µM; raw CV overstates it) → **not** just a CV/mean-collapse artifact.
- Two honest caveats: it is **not** the pre-registered fragmentation metric `morph_var_ecc` (which shows no transition peak), and the **1.5→3 µM** increment co-occurs with ~65% cell loss (survivor-exposed). The **1→1.5 µM core is survivor-clean** (retention flat ~0.74).

### Slide 7 — Robust result 2: the coupling is weak  *(figure: fig4_coupling_shrinkage)*
- Control ATP-dispersion × morph-dispersion partial r = 0.117 **only corrects the ATP side**; with **symmetric** mean-correction it drops to **r = 0.067 → r² ≈ 0.4%**.
- **Honest read: the ATP↔morphology coupling is at most r ≈ 0.07 — a weak common-driver signal, not a strong mediator path.**
- **At ≤0.5% shared variance, the data cannot separate a weak shared-mitochondrial-state coupling from ATP and morphology *independently* tracking dose** — "related but weak" and "co-driven by dose, not each other" are indistinguishable here. A shared upstream mito-state is the **hypothesis to test, not a result**.

### Slide 8 — …and un-pinnable exactly where we needed it  *(figure: fig2_coupling_by_dose)*
- At the 3-well transition doses, per-plate r ranges **up to 0.30 — larger than the estimate itself**.
- The premise (resolve ordering *at the transition*) lands on the least-estimable quantity in the dataset.

### Slide 9 — Direction cannot be resolved here
- Partial r is **symmetric** (= √(b_morph·b_atp)); the slope asymmetry (0.038 vs 0.358) is just the variance ratio — **no directional content**.
- The two mediation orderings give **opposite-sign** indirect estimates (MIC-100 +1.01 vs −0.09) — the fingerprint of non-identification, not a result.

### Slide 10 — Treatment effects & the ATP-"rise" artifacts (two different cases)  *(figures: fig3_treatment_screen, fig5_retention_by_dose)*
- **FCCP+Oligomycin ATP "rise" is the wrong sign** for an uncoupler on a synthase block → likely a **pH-sensitive ATeam ratiometric / saturation artifact**. It is **not** survivor-driven: FCCP **retains ~0.95** vs its Oligomycin vehicle, so survivor composition is the *least* likely explanation.
- **COH-SR4 ">1 µM ATP surge" is a different case:** it co-occurs with **real survivor selection** (retention 0.74→0.35) and 2.2× per-cell ATP-SD inflation → candidate artifact unless an orthogonal readout supports it.
- MIC-100's correctly-signed −49% depletion is the sensor sanity check that makes both "rises" stand out.
- **Built-in falsification test:** FCCP+Oligomycin *must* depolarize ΔΨm — so a **TMRM channel showing depolarization while ATeam "rises" would prove the ATeam artifact outright** (one experiment, a clean yes/no on whether the headline ATP changes are even real).

### Slide 11 — What's solid vs what isn't
| Solid (reproduced, plate-robust) | Soft / not established |
|---|---|
| MIC-100 ATP depletion (sensor sanity) | the ATP↔morph coupling (≤0.5% variance) |
| dose-response landscape, ordering, + a real (mean-decoupled) median-ecc heterogeneity rise | heterogeneity = the *registered* `morph_var_ecc` metric |
| rigorous, honest, reproducible methodology | the FCCP / COH ATP "rises" (artifact-suspect) |
| direction non-identifiable given the measured variables | any causal arrow (ATP→morph or reverse) |

### Slide 12 — Why it's inconclusive (limitations)
- **3-well treatment replication** caps all treatment inference.
- **No direct ΔΨm channel** → "uncoupling" and the common-cause DAG `T → ΔΨm → {ATP, Morph}` are **unfalsifiable** here; a pH-sensitive ATeam ratio can't substitute.
- **Cross-sectional** → no temporal ordering. **Survivor/collider** exposure at high doses.

### Slide 13 — Ongoing / Future directions  *(the forward-looking close)*
- **The single highest-leverage experiment:** re-run at **≥8 wells/dose** with a **TMRM/JC-1 (ΔΨm) + PercevalHR / biochemical ATP** co-channel and a **pH reporter** — one design that simultaneously (i) gives the orthogonal ATP truth (the FCCP falsification test), (ii) supplies the pH/saturation channels to de-confound `atp_var`, and (iii) provides the well replication for treatment-level inference.
- **Go time-resolved / live** to convert co-movement into *ordering* (the original aim).
- **Lead, for now,** with the well-powered control coupling + the descriptive dose-response landscape.
- **Status:** nominating screen complete; hypotheses + the exact experiments to test them are defined. → carried forward as an active project.

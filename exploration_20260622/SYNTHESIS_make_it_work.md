The key numbers are verified against the actual result files (iter9 multi_gain: FCCP +0.092, COH +0.031, MIC -0.246, Doxa +0.014; iter10 FCCP R_morph|atp obs=0.65 p=0.0053 full / 0.788 p=0.0010 at ret>0.8; COH 0.956 p=0.0003 full, collapses to 0.333 p=0.15 at ret>0.8; MIC 0.222 p=0.24 null; Doxa -0.072 p=0.62 null). These match the round summaries. Writing the report.

---

# ATP–Morphology Mediation Analysis: 10-Round Synthesis Report

## 1. Did the ATP analysis 'work'? — one-paragraph honest verdict

**Partially, and only after the question was correctly reframed.** The original mission — extract a defensible *cell-level ATP↔morphology coupling* and *resolve the mediation direction* from this cross-sectional snapshot — **does not work and provably cannot work with this data.** Across 8 independent constructs the per-cell coupling is null in the collider-free regime (control within-well partial r = **−0.019**, r² < 0.04%), the direction is structurally non-identifiable, and the apparent high-dose coupling rise (within-well r up to **+0.21–0.54** at COH 3–10 µM / FCCP 10 µM) is fully reproduced by an edge-free survivorship collider with zero ATP↔morph edge. What *does* work — and is genuinely new — is the **treatment-grain** reframing in rounds 9–10: the design supports a properly-calibrated per-channel dose-effect p-value (replacing the pessimistic "sign-test floor 0.25"), and morphology carries reproducible dose information **orthogonal to ATP** (a non-redundancy / complementarity result). So the honest verdict is: *the coupling/direction question is a characterized impossibility; the "are these two channels both informative" question is a defensible yes at the treatment level.*

## 2. The most defensible signal found across the 10 rounds, with numbers — and whether it survives artifact/survivorship checks

**The single most defensible positive (iter10): morphology carries reproducible dose-ordered treatment information *orthogonal* to ATP — a complementarity/non-redundancy result, not a coupling and not a direction.**

The statistic is a leave-one-plate-out (LOPO) cross-plate Spearman concordance of one channel's dose-trajectory *residualized within-plate on the other channel*, calibrated by a within-plate dose-label permutation null (B=3000).

| Drug | R_morph\|atp (obs, p) | Survives strict pre-cliff? | Verdict |
|---|---|---|---|
| **COH-SR4** | 0.956, **p=0.0003** (full); 0.924, p=0.0003 (ret>0.6) | ret>0.8 collapses to 4 doses, underpowered (0.33, p=0.15) | **cleanest collider-free hit** (ret>0.6) |
| **FCCP** | 0.65, **p=0.0053** (full); **0.788, p=0.0010 (ret>0.8, all 9 doses)** | survives strictest window | hit (baseline-caveated) |
| MIC | 0.222, p=0.24 | — | correct null (MIC barely moves morph) |
| Doxazosin (inert) | −0.072, p=0.62 | — | correct null (built-in negative control) |

**Why it survives the checks that killed everything else:**
- **Proxy-strength confound (the project's central foe): PASSED for the first time.** The generative validation shows that under a pure shared-driver model with *no* channel-unique signal (S0), the test fires only **7.5%** of the time (nominal ~5%), while a true morph-unique signal (S1) fires **100%**. The differential-reporter confound is a confound on *asymmetry/direction* — it **cannot** manufacture cross-plate *reproducibility* of a residual, because that requires genuine plate-replicated orthogonal structure a single latent driver (already partialled out) does not supply.
- **Survivorship/collider: immune.** Lives at the well-mean/plate grain (never touches cell-level survivor coupling). COH survives ret>0.6; FCCP survives ret>0.8 retaining all 9 doses.
- **Saturation/pH: not the driver** (de-saturated atp_ds partial identical: COH 0.956 both).
- **Internal negative controls pass**: inert Doxazosin null both directions; MIC-morphology correctly null.

**Honest caveats (not papered over):** (a) it is *complementarity / non-interchangeability*, **not** an ATP↔morph mechanistic edge and **not** a direction — it is fully consistent with the shared-mito-state hypothesis; (b) FCCP's "pre-cliff" baseline is the Oligomycin vehicle which itself pre-kills ~65%, so COH (ret>0.6, monotone ecc-collapse at 1→1.5 µM *before* the ATP rise at 3 µM) is the cleaner case; (c) only 3 wells/dose means each per-plate trajectory point is a single well, so reproducibility is across-plate, not across-well.

**Second defensible positive (iter9):** the plate-as-replicate ordered-trajectory permutation test yields a *properly calibrated treatment-level p* (generative Type-I = exactly 0.050, null p uniform, power 1.0 strong / 0.4 weak; scramble negative control null at 0.20–0.72). FCCP/COH/MIC each show a **reproducible, survivorship-robust dose-dependent effect (p=0.0003, holding at ret>0.6 and ret>0.8)**; Doxazosin correctly inert (p=0.19). This **replaces the project's stated honest-state item (d)** "3 wells/dose ⇒ no calibrated treatment p."

## 3. Approaches that conclusively FAILED and why (do not re-try)

All direction-ID and cell-level-coupling strategies died, and — critically — **the direction attempts all died to the *same single parameter*: the differential proxy gain of ATP vs morphology w.r.t. the latent dose-driven mito-state C.** Each was killed not by hand-waving but by a *purpose-built generative null that reproduced the apparent signal at edge = 0.*

| Construct | Result | Decisive failure mode |
|---|---|---|
| Subpopulation/mixture-dilution (iter1) | null | Coupling uniform (~0.05–0.08) across all clusters; no stressed cluster. Perm p=0.002 is a large-n significance-without-effect-size trap (r² 0.44%→0.60%). |
| Non-linear dCor magnitude (iter2) | weak real dependence | dCor=0.088 (Pearson 0.007, p=8e-16) is a *real* monotone non-linear LEVEL dependence — but small and **direction-mute**. |
| **ANM-HSIC asymmetry (iter2)** | **null (direction)** | "ATP→Morph" fired on all scales — but a pure common-cause sim with **no edge** fires it 87.5%; locked to the bounded-[0,1] eccentricity marginal, not causation. |
| **CI-asymmetry / pdcor with dose (iter2)** | **null (direction)** | Pure confound with ATP as better dose-proxy reproduces MIC asym to within 2% (+0.667 vs +0.681); a *true* edge gives a *smaller* asym than proxy-strength alone. |
| **ED50 dose-threshold ordering (iter3)** | **null (direction)** | Passed every cheap check (3/3 plate-replicated, saturation, survivorship) — but a no-edge common-cause with unequal proxy onset reproduces a true-chain gap; onset sweep gives **cor(proxy-asymmetry, ED50-gap) = 1.000**. |
| Residual-after-latent (iter4) | null | The *correct* identifying observable, valid in sims — but nonzero only where it is collider-contaminated (slope vs 1/retention p=0.001); selection at ret 0.35 manufactures r up to +0.43 with no edge. |
| Within/between-well split (iter5) | null | 98.7% variance is within-well so pooled r ≈ within_r ≈ 0; high-dose rise vanishes (p=0.69) once post-cliff doses dropped. Dispersion within_r permutation **p=0.888** = shared-factor floor. |
| **IPW survivorship correction (iter6)** | **null + impossibility** | Positivity violation: selection AUC 0.99–1.00, **88–95% of survivors off the baseline support**, ESS 2.5–5.5%. IPW is extrapolation; also cannot remove *latent*-axis selection (G2 sim inflates spurious r). |
| Lee/Manski partial-ID bounds (iter7) | null + impossibility | Assumption-free and valid (100% coverage), but span zero at every selected dose (COH3 Lee **[−0.66, 0.75]**). No model-free bound separates edge from selection. |
| Proximal / negative-control inference (iter7) | null | No valid negative control exists: cell_ecc is too weak a within-cell proxy (cor −0.036), so the weak-proxy generative null reproduces the "edge" gap at edge=0. |
| Kill-axis identification (iter8) | null | Same proxy-strength confound in survival-prediction space: under a *known* ATP-kill, unique-dR² mis-attributes more to morphology. (One *real* fact: kill is multi-dimensional, collinearity 0.40–0.81 ≪ 0.98 shared-axis, **not** the pure-shared worst case.) |
| Multivariate-gain / joint discrimination (iter9) | null | Joint trajectory never beats the better marginal by >0.09 (saturated); drug discrimination 100% ATP-driven (ecc-only 75%). Morphology adds nothing to *discrimination*. |

**Do not re-run any snapshot-based direction or cell-level-coupling statistic.** The search space of clever snapshot statistics is demonstrably closed: the coupling is null in the collider-free regime, and the direction cannot be conditioned past, reweighted past, assumption-free-bounded past, or proxy-adjusted past.

## 4. What this adds beyond the prior conclusion (coupling r=0.067, direction non-identifiable)

The prior posture ("weak coupling r≈0.067; direction non-identifiable from a snapshot") was *correct but under-justified and partly mis-attributed.* The 10 rounds upgrade it on four fronts:

1. **From "weak" to "null in the clean regime + collider-driven where it appears."** The r≈0.067 was a within-cell *dispersion* pair; on the LEVEL pair the control within-well r is **−0.019** (r²<0.04%), and the dispersion 0.067 is **permutation-indistinguishable from the shared-factor floor (p=0.888)**. The only nonzero coupling (+0.21–0.54) is localized to post-cliff doses and *quantitatively reproduced by an edge-free survivorship collider* — so it is selection, not coupling.

2. **From "non-identifiable" (assertion) to a *quantitative impossibility result with this dataset's numbers.*** The congeneric loading-ratio family proves the mean structure is DAG-mute; the only identifying observable (residual-after-latent) is collider-confounded exactly where nonzero; and **no** correction class works — reweighting fails on positivity (AUC 0.99, 90% off-support), assumption-free bounds span [−0.66, 0.75], and no valid proximal negative control exists. The non-identifiability is now *proven structurally, not feared.*

3. **A unifying thesis the prior conclusion lacked:** *one* parameter — the differential proxy gain of ATP vs morphology on the latent mito-state — defeats coupling, direction, **and** kill-axis identity simultaneously. Three independent direction tests (ANM, CI-asymmetry, ED50) collapse to the identical confound, with a clean cor=1.000 generative signature.

4. **Two genuinely new *positive capabilities* that did not exist before:** (i) a calibrated treatment-level dose-effect p (iter9), overturning honest-state item (d); and (ii) a defensible treatment-grain *complementarity* result (iter10) — morphology and ATP are non-redundant readouts. It also forces an **honest retraction**: the iter3 "morphology crosses its half-span dose ~3× before ATP" ordering is **not reproducible in the strictly collider-free window** (COH ret>0.8: 4 low doses, morph flat, p=1.0) — it was a cliff-edge (1–1.5 µM, onset-of-lethality) phenomenon, not clean pre-selection precedence.

## 5. The single decisive next experiment, and the strongest analysis on EXISTING data

**Decisive next experiment (unchanged across rounds, now fully motivated):** A **co-measured ΔΨ_m channel (TMRM)** plus a **2–3 timepoint chronic chase**, run in the **COH-SR4 0.5–1.5 µM pre-cliff onset window** (retention still >0.9, where morphology already moves but ATP/survival do not yet, so the survivorship collider is not active). This breaks the two proven walls: TMRM *observes the latent driver C* (the non-correctable axis from iter6-G2; and iter8 proves the kill is multi-dimensional so TMRM is **not** redundant with ATP or morph), and the timepoints *order the arrow by temporal precedence* without selection contamination. **Sizing (hard requirements):** ≥**8 wells/dose** (iter5 — 3 wells gives degenerate ±0.99 between-well r); ~**10 wells / 4 plates** to detect a co-measured-conditional edge of r=0.05, ~3 wells for r=0.10 (iter4 power table), against a between-well SD of within-well r of **0.055** (iter5).

**Strongest analysis to run on the EXISTING data (no new experiment):** Promote the **iter10 orthogonal-information / partial-trajectory reproducibility test** to the headline analysis, with the iter9 calibrated-treatment-p test as its companion. Deliver exactly two calibrated treatment-level claims and one impossibility result:
- *"Each active drug (FCCP/COH/MIC) produces a reproducible, survivorship-robust dose-dependent effect"* (iter9, p=0.0003, holds at ret>0.6/0.8; Doxazosin correct inert control).
- *"Morphology and ATP are non-redundant chronic-stress readouts: morphology carries reproducible dose information orthogonal to ATP"* (iter10, COH R_morph|atp=0.92 p=0.0003 at ret>0.6, generative shared-driver null calibrated at 0.075).
- *"At every dose where a cell-level ATP–morph coupling appears, the assumption-free Lee bound spans [−0.66, 0.75] and 90% of surviving cells have no counterpart in the unselected population (AUC 0.99) — so no statistic that does not model the unobserved kill mechanism can distinguish a real edge from selection."*

One cheap hardening still worth doing on existing data (iter10 refinement A): replace the 3-well single-point trajectory with a well-bootstrap of the partial-reproducibility statistic where wells permit, and add a generative scenario where the morph-unique signal is itself partly collider-driven, to confirm the pre-cliff arms separate true complementarity from selection-induced orthogonality.

---

**Bottom line:** The mediation/coupling question *still does not work, and the report above is the proof it cannot* from this snapshot — air-tight across 8 constructs, all defeated by one parameter (differential proxy gain) plus a non-correctable survivorship collider. The only path to the arrow is the TMRM + chronic-chase experiment in the COH 0.5–1.5 µM pre-cliff window. What *was* salvaged is real but more modest than the original ambition: two calibrated treatment-level capabilities (a per-channel dose-effect p; ATP/morphology non-redundancy), and an honest retraction of the one over-stated descriptive ordering.

Relevant files (all absolute):
- `/opt/GitHub/ATP_MorphMediationAnalysis/exploration_20260622/iter10/orthogonal_information.R` (+ `partial_reproducibility.csv`, `generative_validation_fast.csv`) — the defensible positive
- `/opt/GitHub/ATP_MorphMediationAnalysis/exploration_20260622/iter9/plate_replicate_trajectory.R` (+ `q1_reproducibility.csv`) — calibrated treatment p
- `/opt/GitHub/ATP_MorphMediationAnalysis/exploration_20260622/iter6/survivorship_ipw_coupling.R` + `positivity_check.R` — the positivity-violation impossibility result
- `/opt/GitHub/ATP_MorphMediationAnalysis/exploration_20260622/iter7/proximal_ncbounds.R` (`partial_id_bounds.csv`) — the Lee/Manski [−0.66, 0.75] bound
- `/opt/GitHub/ATP_MorphMediationAnalysis/exploration_20260622/iter4/latent_factor_identifiability.R` — power table + non-identifiability proof
- `/opt/GitHub/ATP_MorphMediationAnalysis/scripts/04_dose_resolved_coupling.R`, `/opt/GitHub/ATP_MorphMediationAnalysis/docs/data_dictionary.md` — canonical data definitions (untouched by exploration)

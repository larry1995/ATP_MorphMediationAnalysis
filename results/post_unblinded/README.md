# Post-Unblinded Results

Analyses that use real compound identities (post-unblinding), kept SEPARATE from the frozen blinded discovery
(`results/blinded/`, `BLINDED_FREEZE.sha256` — unchanged by anything here).

## Current directed analysis (ACTIVE)

The descriptive screen + the user-requested named compound windows, with an honest slope-ratio verdict.

- `named_window_conclusions.csv` — the named compounds (FCCP+Oligo, COH-SR4, dihydrorotenone, AMPK_Activator_2,
  Visomitin, Chelerythrine, CIL56) at their requested dose windows: well-level A (ATeam) and M (morphology)
  dose-response + bM/bA verdict (reported|withheld). Built by `scripts/post_unblinded/named_window_analysis.R`
  (name→Compound_NN from the private decode key).
- `DESCRIPTIVE_SCREEN_SUMMARY.md` — readable narrative tying together the all-compound descriptive screen
  (`results/blinded/all_compound_conclusions.csv`, blinded) and the named windows.
- `POST_UNBLIND_FREEZE.sha256` — checksums pinning this descriptive work (independent of the blinded freeze).

## Legacy exploratory (PROVENANCE ONLY — not active)

Historical exploratory analyses retained for provenance only; not used for transition selection or response
classification, and may contain biology-dependent assumptions from earlier unblinded inspection:

- `crossdrug_iv_*` (cross-drug instrumental-variable analysis), `threepoint_doseresponse_*` (three-point coupling),
  `SUMMARY_legacy.md`, `figures/`.

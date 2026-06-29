# Data flow & code map — blinded named-window deliverable

```text
raw chronic-single-cell*.csv                 (MetaData/ ; gitignored large per-cell table)
  │
  ▼
scripts/blinded/                             (UPSTREAM blinding pipeline; sources _common.R privately)
  - 00_validate_inputs.R        : validates raw files
  - 01_create_blinded_manifest.R: creates blinded manifest;
                                  assigns anonymous compound/condition/plate/well/background IDs
                                  (seeded random permutation) + writes decode keys to .atpmm_private/keys/
  - 02_build_cell_table.R       : builds the frozen blinded cell table (538,455 cells)
  - 03..13                      : broad blinded discovery (well summaries, landscape, slope ratios, etc.)
  │
  ▼
results/blinded/                             (FROZEN blinded dataset — READ-ONLY input here)
  - 02_cell_table.rds           : canonical blinded cell table (reused)
  - 01_blinded_condition_manifest.csv, 03_well_survival_flags.csv, 04_categorical_dose_landscape.csv, ...
  - BLINDED_FREEZE.sha256       : pins 52 artifacts (integrity-verified before reuse)
  - all_compound_conclusions.csv, BLINDED_SUMMARY.md : broad blinded discovery output
  │
  ▼
scripts/blinded_named_window/                (THIS layer; sources _config.R; reuses frozen outputs)
  - 00_reconcile_inventory.R    : verifies frozen hashes (52/52); builds the requested-window inventory
  - 01_analyze_single_cell_named_windows.R : analyzes the requested named windows;
                                  computes single-cell heterogeneity + within-well coupling endpoints
  - 02_finalize_named_window_deliverable.R : conforms to the manager's decisions; SUMMARY + conclusions
  - 03_make_figures.R           : presentation figures
  │
  ▼
results/blinded_named_window_single_cell/    (CURRENT manager-facing deliverable)
  - requested_window_inventory.csv
  - all_compound_conclusions.csv
  - single_cell_added_value_conclusions.csv
  - 09_local_slope_ratios_by_endpoint_family.csv, 04/05/07/08/10_*.csv
  - figures/  (fig_ATeam_vs_morphology_local_slopes.{png,pdf}, fig_compound_window_conclusion_heatmap.{png,pdf})
  - BLINDED_NAMED_WINDOW_SUMMARY.md, WORK_REPORT.md, BLINDING_PROVENANCE.md, this file
```

## Explicit statements

- **`results/blinded/` is a READ-ONLY input** for the latest analysis. This named-window layer verifies its hashes (`BLINDED_FREEZE.sha256`, 52/52) and reuses `02_cell_table.rds` + the frozen manifest/QC tables; it **never writes to or modifies** `results/blinded/`.
- **`results/blinded_named_window_single_cell/` is the CURRENT deliverable** — the manager-facing, SUMMARY-style result built on top of the frozen blinded dataset (regenerable via `00 → 01 → 02 → 03`).
- **Private decode files are NOT public deliverables.** The real↔blinded mapping and the named-window private selector/audit live only under the gitignored `.atpmm_private/` quarantine root (`.atpmm_private/keys/`, `.atpmm_private/blinded_named_window*/`) and never enter a ship path.
- **`results/post_unblinded/` is legacy / post-unblinded context, NOT the current blinded analysis.** It contains earlier exploratory and post-unblinding material (e.g., the original `fig_crossdrug_iv_overid.png`); it is retained for provenance only and is not part of this blinded named-window deliverable.

See `BLINDING_PROVENANCE.md` for where the blinding code lives and exactly which frozen inputs are reused.

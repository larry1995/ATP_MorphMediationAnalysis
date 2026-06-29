# Blinding provenance — blinded named-window deliverable

This deliverable (`results/blinded_named_window_single_cell/`) is a **downstream, blinded analysis layer**. It does **not** blind anything itself: it **reuses the already-frozen blinded outputs** produced by the earlier `scripts/blinded/` pipeline, rather than re-blinding from raw. The blinding (assignment of anonymous `Compound_NN` / `Condition_NN` / `Plate_NN` / `W####` / `BG_NN` IDs and the decode keys) is created once, upstream, and frozen.

## Where the blinding code lives

`scripts/blinded/` — the upstream pipeline that creates and freezes the blinded dataset:

| Script | Role in blinding |
|---|---|
| `scripts/blinded/_common.R` | **Private-side** module. Defines `KEYDIR` (`.atpmm_private/keys/`), `META` (the raw `MetaData/chronic-single-cell*.csv` source), the write guards (`guard_write_path`, `safe_private_path`), and the leak-token list. Sourced by the blinding phases only. |
| `scripts/blinded/00_validate_inputs.R` | Validates the raw source files (row/well/plate/condition counts, category decoding) before anything is blinded. |
| `scripts/blinded/01_create_blinded_manifest.R` | **The actual anonymizer.** Maps each real identity → an anonymous ID via a *seeded random permutation* (`set.seed(PIPE_SEED); sample(...)` → `Compound_%03d`, `Condition_%03d`, `BG_%02d`, `W%04d`, `Plate_%02d`), and writes the decode keys to `.atpmm_private/keys/01_unblinding_key_*.csv`. Emits the blinded condition manifest. |
| `scripts/blinded/02_build_cell_table.R` | Applies the manifest to the raw per-cell data to build the frozen blinded cell table (538,455 cells; all blinded IDs + the 7 features). *(Note: the actual script is `02_build_cell_table.R`, not `02_build_blinded_cell_table.R`.)* |
| `scripts/blinded/run_phase_00_03.R` | Driver that runs phases 00–03 (validate → blind → cell table → well summaries). |
| `scripts/blinded/_common_public.R` | **Public-side** module used by the downstream analysis phases (04+); it deliberately has **no** key path and **no** raw-source path, so those phases can never see real identities. |

**Firewall:** the mapping is created only in phases 00–03 (which source `_common.R`). Everything downstream — including this named-window layer — sees only `Compound_NN`. The single trusted exception is the named-window Phase-2 *private selector*, which reads `.atpmm_private/keys/01_unblinding_key_compounds.csv` solely to translate the requested named compounds → `Compound_NN`; it never labels a public output.

## Canonical blinded inputs reused by this analysis (read-only)

This deliverable consumes the frozen artifacts and verifies their integrity (sha256 against `results/blinded/BLINDED_FREEZE.sha256`) before use; it never writes to `results/blinded/`:

| Reused frozen input | Used for |
|---|---|
| `results/blinded/02_cell_table.rds` | the canonical 538,455-cell blinded table (all 7 features + blinded IDs) — the analytic source |
| `results/blinded/01_blinded_condition_manifest.csv` | condition/dose/well/background mapping (720 wells / 218 conditions) |
| `results/blinded/03_well_survival_flags.csv` | per-well retention / survival QC |
| `results/blinded/04_categorical_dose_landscape.csv` | per-well categorical dose-landscape summaries |
| `results/blinded/02_cell_table_qc.csv` | frozen per-feature QC (cross-checked, not recomputed from raw) |
| `results/blinded/08_slope_ratio_estimates.csv` | the **Compound_021 frozen carry-forward**: original-gate slope ratio (≈ −0.4872), `bA`/`bM`, and Fieller interval — read by `02_finalize_named_window_deliverable.R` and the figure script `03_make_figures.R` |
| `results/blinded/all_compound_conclusions.csv` | broad-discovery membership (`included_in_previous_blinded_discovery`) + Compound_021 stricter-gate context (withheld / opposite-direction). **NOTE: this is a `results/blinded/` discovery output that is NOT one of the 52 frozen artifacts** (see freeze caveat below) |

Of these seven reused inputs, **six are part of the 52-artifact freeze** (the five above plus `08_slope_ratio_estimates.csv`), so verifying `BLINDED_FREEZE.sha256` (52/52) integrity-gates them. The one exception is `results/blinded/all_compound_conclusions.csv`: it lives in the `results/blinded/` directory but is a discovery output that is **not** listed in the freeze manifest, so it is not hash-pinned. It is used only for *informational* previous-discovery membership and Compound_021 carry-forward context — never as an analytic input to any named-window slope/conclusion. A from-raw rebuild is a **separate provenance audit**, not a dependency of this named-window deliverable.

## Decode keys are private, not deliverables

The real↔blinded mapping lives only under the gitignored `.atpmm_private/` quarantine root (`.atpmm_private/keys/01_unblinding_key_*.csv`, plus this layer's `.atpmm_private/blinded_named_window*/` selector + audit files). These are **not** public deliverables and never enter a git-trackable ship path.

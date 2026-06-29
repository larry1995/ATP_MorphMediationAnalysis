# ATP_MorphMediationAnalysis

Blinded, dose-resolved single-cell preprocessing for the relationship between:

- A = mitochondrial ATeam FRET-ratio reporter signal
- M = mitochondrial morphology measurements

The active repository path is the blinded preprocessing boundary through Phase 03. It creates public anonymous inputs for later blinded analysis. It does not perform final response classification.

## Active Pipeline

Run only the active blinded preprocessing phases:

```bash
Rscript scripts/blinded/run_phase_00_03.R
```

Optional path configuration:

```bash
ATPMM_ROOT=/path/to/repo \
ATPMM_OUTPUT_DIR=/path/to/public/blinded-output \
ATPMM_KEYDIR=/path/to/private/keydir \
Rscript scripts/blinded/run_phase_00_03.R
```

Supported configuration variables are `ATPMM_ROOT`, `ATPMM_OUTPUT_DIR`, and `ATPMM_KEYDIR`. Equivalent command-line arguments are `--root=`, `--output-dir=`, and `--keydir=`.

## Active Outputs

Public blinded outputs are written under `results/blinded/` by default. The private decode keys are written under `.atpmm_private/keys/` by default and must not be committed.

The active Phase 00-03 public artifacts are:

- `00_qc_report.csv`
- `01_blinded_condition_manifest.csv`
- `01_manifest_validation.csv`
- `02_cell_table_qc.csv`
- `03_well_level_metrics.csv`
- `03_well_survival_flags.csv`
- `PHASE_00_03_ARTIFACT_HASHES.sha256`

`02_cell_table.rds` is reproducible and intentionally ignored by git because it is large.

## Scientific Posture

This project is a blinded feasibility screen. Treatment is assigned at the well level, and cells are observational subsamples within wells. Outputs are descriptive candidate nominations only. The active pipeline does not claim causal mediation, does not infer ATeam reporter sign as absolute ATP concentration or energetic flux, and does not use compound identity to interpret responses.

## Legacy Material

Historical unblinded or superseded scripts and outputs are quarantined under:

- `scripts/legacy/`
- `scripts/post_unblinded/`
- `results/legacy/`
- `results/post_unblinded/`

Those files are retained for provenance only. The active runner does not call them.

## Separate Morphology-Anchor Proof-of-Principle Analysis

`scripts/morph_anchor/` holds a **separate, post-unblinded, targeted** analysis that is **not** part of the blinded primary discovery pipeline. It asks whether a *predeclared* morphology-anchor compound panel can serve as a structure→function proof-of-principle, and how badly such a mediation-like analysis needs replicate wells.

```bash
Rscript scripts/morph_anchor/run_morph_anchor.R   # honors ATPMM_ROOT / ATPMM_KEYDIR / --root=
```

- Direction is anchored **only** by the predeclared external intervention class (the morphology-anchor panel), never inferred from regression. No causal-mediation claim. The ATeam reporter sign is never interpreted biologically.
- Inputs: the clean blinded artifacts under `results/blinded/`, plus the **predeclared panel** `config/morphology_anchor_panel.csv` and the private decode key (used only in the trusted name→blind-id mapping step). The panel and the private decode map are git-ignored to preserve the blind.
- Outputs: `results/morph_anchor/` (public, blinded `Anchor_NNN`/`A0N` labels) — start at `MORPH_ANCHOR_SUMMARY.md`. Real identities live only in the git-ignored `results/morph_anchor/private/`.

## Tests

Run fixture-based infrastructure tests:

```bash
Rscript tests/test_blinded_phase00_03.R
```

Run the same infrastructure tests plus real-data Phase 00-03 checks:

```bash
Rscript tests/test_blinded_phase00_03.R --real
```

# Blinded Phase 00-03 Summary

This is the active public blinded summary. It is limited to preprocessing and QC through Phase 03. It is not a final scientific classification.

## Scope

- Phase 00 validates raw file structure and independent category decoding.
- Phase 01 creates the anonymous public condition manifest and private decode keys.
- Phase 02 creates the anonymous cell table.
- Phase 03 creates well-level summaries and retention/baseline-reference flags.

No causal mediation, mechanism, or biological direction is inferred here.

## Current Status

The regenerated Phase 00-03 artifacts passed the active validation suite. See:

- `results/blinded/00_qc_report.csv`
- `results/blinded/01_manifest_validation.csv`
- `results/blinded/02_cell_table_qc.csv`
- `results/blinded/03_well_survival_flags.csv`
- `results/blinded/PHASE_00_03_ARTIFACT_HASHES.sha256`

## Baseline-Reference Caveat

Some matched baseline references have one well on a plate. These singleton reference cases are not rejected automatically, but baseline-relative summaries and retention values depending on them have no within-plate baseline replication. The flags are carried in the Phase 03 outputs as:

- `baseline_reference_n_wells`
- `baseline_reference_is_singleton`
- `baseline_reference_method`
- `baseline_reference_plate`
- `retention_reference_n_wells`
- `retention_reference_is_singleton`

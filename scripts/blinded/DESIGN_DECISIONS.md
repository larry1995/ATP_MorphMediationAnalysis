# Blinded A-M Pipeline Design Notes

These notes describe the active blinded preprocessing and analysis boundary.
They intentionally avoid source labels, source identifiers, compound names,
plate names, source well labels, and background identities. The private decode
key is the only place where those values may be written.

## Scope

- Phases 00-03 are trusted preprocessing phases. They may read source metadata
  to validate inputs, assign anonymous IDs, and write private decode keys.
- Later blinded analysis phases must consume only public blinded artifacts and
  must not read source metadata or private keys.
- This repository state freezes public blinded inputs only through Phase 03.
  Final response-pattern classification must be performed by a fresh blinded
  agent.

## Scientific Posture

- Outputs are descriptive response-pattern nominations, not causal mediation
  tests.
- The reporter signal is treated as an uncalibrated ratio readout. Coefficient
  signs are mathematical signs only.
- Wells are the treatment-level replicate unit. Cell rows are observational
  subsamples and must not create treatment-level precision.

## Public Manifest Contract

The public condition manifest uses explicit columns for analytical state rather
than inferring role from missing dose, well count, condition order, or anonymous
compound ID. Required public fields include:

- anonymous compound, condition, well, plate, background, and solvent-regime IDs;
- chemical arity and analysis role;
- titrated and constant-background counts;
- dose-axis ranks and eligibility flags;
- matched-baseline and local-reference condition IDs;
- analysis status.

## Special Cases

- The matched background vehicle is analytically a background reference and is
  not eligible for dose-axis analysis.
- The fixed-point multi-active condition is retained in the manifest but is not
  eligible for transition analysis, local slopes, slope ratios, or ordinary
  dose-response classification.
- Two distinct vehicle-control roles are represented explicitly with anonymous
  IDs.
- The standalone eight-dose series is represented internally for validation,
  but its source name is not public.

## Baseline Reference Quality

Singleton baseline references are allowed, but they are explicitly flagged.
Downstream outputs must carry baseline and retention reference counts, singleton
flags, reference methods, and reference plate IDs so that baseline-relative
effects are not presented as replicated within-plate estimates when they are
not.

## Legacy Boundary

Historical or biology-dependent analyses are quarantined outside the active
blinded pipeline. Active runners do not invoke quarantined scripts, and active
summaries do not present those analyses as primary results.

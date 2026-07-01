# v2 Clean-Cells Input Provenance

This records the **v2 clean-cell input freeze** used to rebuild the blinded named-window
single-cell ATeam(A) × morphology(M) co-response analysis. The v2 files carry cleaner cell
definitions intended to reduce edge effects relative to v1. **The v1 result folder
(`results/blinded_named_window_single_cell/`) is left frozen/reference and is NOT overwritten;**
all v2 outputs are written under `results/blinded_named_window_single_cell_v2_clean_cells/`.

## Source

- **Source directory:** `/opt/GitHub/ATP_MorphMediationAnalysis/MetaData/`
- **Run datetime (UTC):** 2026-07-01T17:26:00Z
- **Git SHA at run time:** `f961b3e86c87043e6eb2803037ba54a95ccc69ef` (branch `main`; working tree
  had uncommitted changes: this v2 output tree, the `.gitignore` additions below, and other
  pre-existing untracked files).

## Filename discrepancy (reported, not silently guessed)

The task spec referenced space-separated names (`chronic v2.csv`, `chronic v2_objects.csv`,
`chronic v2_categories.csv`). Those exact paths **do not exist** on disk. `list.files(pattern =
"chronic.*v2")` resolves to exactly three files that use **underscores**. The mapping is
unambiguous (one candidate per role), so the underscore files were adopted and all paths are still
quoted defensively in code:

| Spec name (spaces) | Actual file used (underscore) | Role |
|---|---|---|
| `chronic v2.csv` | `chronic_v2.csv` | per-well / per-field metadata (`row_id`, `Well Label`, `Barcode`, `Base Name`, `Position Name`, …) |
| `chronic v2_objects.csv` | `chronic_v2_objects.csv` | per-object / per-cell feature table (`row_id`, `object_id`, features) |
| `chronic v2_categories.csv` | `chronic_v2_categories.csv` | category-index decode (`category_index`, `Folder Name`, `Base Name`, `Position Name`) |

## Exact files, sizes, hashes

| File | Size (bytes) | Rows (excl. header) | sha256 |
|---|---:|---:|---|
| `chronic_v2.csv` | 739,935 | 720 wells | `53aa687cab698c1b83baac2ad0f0d9fec0840f523f8fc84ff0f2d66f496d1755` |
| `chronic_v2_objects.csv` | 107,364,891 | 492,731 objects/cells | `28a9fbe98393c060f1895922c5b2db47d39664cdde30358a27784e3fb9b1a75b` |
| `chronic_v2_categories.csv` | 6,400 | 218 conditions | `0e335c3754a703dbe7b4f1b11b41c83b71d223ece686a6e8f75c9516f61ee1ca` |

Canonical machine-readable hashes: `INPUT_FILE_HASHES.txt` (same directory).

## Cleaner cells (v2 vs v1)

- v2 has **492,731 cells** vs v1 **538,455** — a reduction consistent with cleaner cell
  definitions that trim edge/border objects. Well count (720), plate count (3, blinded
  `Plate_01/02/03`), and condition count (218) are unchanged.

## Blinding alignment check (v2 ↔ v1 decode keys)

The v2 condition strings (`Position Name`) are format-identical to v1 and parse to the **same 24
real compounds** as the frozen v1 decode key (`.atpmm_private/keys/01_unblinding_key_compounds.csv`)
— both set differences are empty. Dose grid is the 9-point `{0.09, 0.15, 0.3, 0.5, 1, 1.5, 3, 5,
10}` for all compounds except **one compound with 8 points (missing 0.09)**, matching v1's known
standalone 8-dose series. `row_id` is `1:720` in both v1 and v2 with full overlap. The three plate
labels map to the three blinded plates `Plate_01/02/03`.

**Consequence:** v2 reuses the existing v1 decode keys (real→blind for compound / plate /
condition), so `Compound_NN` / `Plate_NN` labels are identical across v1 and v2. This is what makes
the per-window v2↔v1 comparison valid and keeps the same 10 named-window definitions (the seven
windowed blinded compounds `Compound_018 / 015 / 009 / 011 / 014 / 022 / 012`). Real compound
identities live ONLY in the git-ignored internal package and the v1 decode key, never in this file.

## Column verification (feature freeze)

All 12 requested v2 endpoint source columns exist **verbatim** in `chronic_v2_objects.csv`
(34-column per-cell table), and all join keys are present:

- Level (Winsorized mean P1-P99): ATeam pixel values, eccentricity, fiber length, ln(area),
  Intramitochondrial-Thickness normalized-share-entropy — all present.
- Within-cell dispersion (Variance): same five families — all present.
- `Each of eccentricity in Cells`, `Each of area in Cells` — present.
- Join keys: `row_id` + `object_id` (objects); `row_id`, `Well Label`, `Barcode`, `Position Name`
  (well) — present.
- Entropy `Median` / `MAD` columns also exist but are **excluded from all primary endpoints**
  (validation-only), per the entropy rule (entropy works with mean / Winsorized mean, not median).

## Output placement & .gitignore

- Public, blinded/name-free v2 outputs: `results/blinded_named_window_single_cell_v2_clean_cells/`.
- Internal unblinded (real-name-labelled) copies: `.../internal_unblinded_review_package/` — added
  to `.gitignore` (the repo-root-anchored rule did not reach this nested path).
- The 103 MB `chronic_v2_objects.csv` and the large regenerable `cell_table_v2_clean_cells.csv`
  are git-ignored (mirroring the v1 discipline of not tracking the big per-object table); their
  hashes above pin the freeze.

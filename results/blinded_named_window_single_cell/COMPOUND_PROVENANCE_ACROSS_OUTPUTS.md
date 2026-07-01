# Compound provenance across analysis outputs (v1, blinded)

**Why this file.** Three different analyses in this repository use **different compound
selections**, drawn from the same 24-compound frozen blinded table
(`results/blinded/02_cell_table.rds`). This table makes the overlaps and gaps explicit in one
place so the outputs are not misread as sharing one compound set.

All identifiers are **blinded** (`Compound_NNN` / `Window_NNN` / `Instrument_A–D`). Real names
appear only in the gitignored internal copies. Mechanism / perturbation class is intentionally
**withheld** here to preserve blinding.

## Provenance table (one row per compound appearing in any v1 output)

| Compound | Named-window (windows) | Cross-drug ER | 3-pt dose-coupling | Appears in |
|---|---|---|---|---|
| `Compound_002` | — | ✅ Instrument | — | cross-drug ER only |
| `Compound_008` | — | ✅ Instrument | — | cross-drug ER only |
| `Compound_009` | ✅ `Window_005` | ✅ Instrument | — | **named-window + cross-drug ER** (only shared compound) |
| `Compound_011` | ✅ `Window_006` | — | ✅ | named-window + dose-coupling |
| `Compound_012` | ✅ `Window_010` | — | ✅ | named-window + dose-coupling |
| `Compound_014` | ✅ `Window_007` | — | ✅ | named-window + dose-coupling |
| `Compound_015` | ✅ `Window_003`, `Window_004` | — | — | named-window only |
| `Compound_017` | — | ✅ Instrument | — | cross-drug ER only |
| `Compound_018` | ✅ `Window_001`, `Window_002` | — | — | named-window only |
| `Compound_021` | reference only¹ | — | — | named-window direct-question reference |
| `Compound_022` | ✅ `Window_008`, `Window_009` | — | ✅ | named-window + dose-coupling |

¹ `Compound_021` is the frozen "direct-question" carry-forward reference; it appears in
`all_compound_conclusions.csv` / `conclusions_with_coupling_class.csv` only, and is **not** one
of the 10 analyzed named windows.

## Compound sets, summarized

- **Named-window analysis** (10 windows / 7 compounds): `009, 011, 012, 014, 015, 018, 022`
  (+ `021` as reference). Internally consistent across **every** named-window output —
  `all_compound_conclusions`, `conclusions_with_coupling_class`, `requested_window_inventory`,
  `qc_relaxation_levels`, `heterogeneity_transition_flags`, `within_cell_heterogeneity_extension`,
  `sensitivity_labels`, the effect-space tables (keyed `Window_001–010`), and all figures.
- **Cross-drug exclusion-restriction diagnostic** (4 instruments): `002, 008, 009, 017`. A
  distinct selection from the full frozen table; only `Compound_009` overlaps the named-window
  set. `002 / 008 / 017` appear in **no** named-window output.
- **3-point dose-coupling** (added-compound register, post-unblinded phase): `011, 012, 014, 022`
  — a subset of the named-window 7.

## Overlaps and gaps at a glance

- **Only `Compound_009`** is present in both the named-window analysis and the cross-drug ER —
  the single compound comparable across those two analyses.
- **Cross-drug-ER-exclusive:** `002, 008, 017`.
- **Named-window-exclusive (not in cross-drug ER or dose-coupling):** `015, 018`.
- **Named-window ∩ dose-coupling:** `011, 012, 014, 022`.

## Not covered here

- `Compound_016` appears in **no** v1 output.
- The **v2 clean-cells** analysis (`results/blinded_named_window_single_cell_v2_clean_cells/`)
  is a separate, in-progress track with its own (evolving) window/compound set and is **out of
  scope** for this v1 provenance table.

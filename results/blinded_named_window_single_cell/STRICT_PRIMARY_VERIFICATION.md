# Strict-primary verification (authoritative) — blinded named-window single-cell ATeam–morphology

**This is the strict primary result and is authoritative. It must NOT be overwritten or weakened by any sensitivity
output.** Generated 2026-06-30 from the frozen blinded results. Blinded IDs only (the real-name annotated copies live
in the gitignored internal_unblinded_review_package/).

## Strict result (Level-0 / strict gates)

| Quantity | Value |
|---|---|
| Named windows analyzed | **10** |
| Windows reaching **Level 3** (coordinated dose-associated ATeam–morphology co-response) | **2** — `Window_002` (NW002), `Window_003` (NW003) |
| Windows reaching **Level 4** (proportional local coupling) | **0** |
| Named windows with a **reportable local slope ratio** | **0** |

### coupling_class counts
| coupling_class | count |
|---|---|
| nonproportional_multi_regime | 2 (`Window_002`, `Window_003`) |
| decoupled_M_only | 1 (`Window_001`) |
| indeterminate (QC-limited) | 7 (`Window_004`–`Window_010`) |
| coordinated_co_response | 1 (`Compound_021` carry-forward reference — NOT one of the 10 named windows) |
| proportional_local_coupling | 0 |

### Per-window strict calls (blinded)
- `Window_002` (NW002) — Level 3, **nonproportional / one-slope inadequate** (co-response, no single stable slope ratio).
- `Window_003` (NW003) — Level 3, **nonproportional / multi-regime**.
- `Window_001` (NW001) — Level 2, **decoupled M-only**.
- `Window_004`–`Window_010` — Level 2, **indeterminate / QC-limited**.
- `Compound_021` — frozen carry-forward reference (blind ID), **not** one of the 10 named windows.

No causal mediation, causal direction, or Level 5 claim is supported by this cross-sectional replicated
dose-response design. A is reported as **ATeam reporter signal** (a mitochondrial-function reporter proxy), never as
a measure of ATP being made or used up.

## Integrity checks (2026-06-30)
| Check | Result |
|---|---|
| Conclusion tables agree row-for-row on shared analysis columns (public name-free vs internal unblinded) | **TRUE** |
| Canonical blinded outputs unchanged (16/16 byte-identical to pre-work hashes) | **PASS** |
| Frozen blinded discovery bundle (`results/blinded/BLINDED_FREEZE.sha256`) | **52/52 OK** |
| Public / name-free outputs under the deliverable root contain real compound names | **0 (CLEAN)** |

## Relationship to the sensitivity layer
The QC-threshold sensitivity layer (`sensitivity/`) is **secondary and descriptive**. It measures how far each window
is from a stronger conclusion under documented gate relaxation; it never promotes the strict result. Expected:
`strict_Level4` = 0 windows. Where Level 4 appears only under large or unsafe relaxation, the correct reading is
**"no robust proportional local coupling," not "no effect."**

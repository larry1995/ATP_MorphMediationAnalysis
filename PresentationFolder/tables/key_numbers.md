# Key numbers — ATP × morphology screen (for the deck)

Source of record: `../../results/SUMMARY.md` (post 5-reviewer academic review). Reproduced from raw.

## Design
| | |
|---|---|
| Cells / wells / plates / conditions | 538,455 / 720 / 3 / 218 |
| Wells per drug-dose condition | **3** (1/plate) — the binding constraint |
| Control DMSO_10 wells | 66 (only well-replicated condition) |
| Treatment-inference floor | sign-test p = 0.25 (nominating screen) |

## Control (DMSO) cell-level coupling, partial r ( | plate)
| Pair | r | r² | note |
|---|---|---|---|
| ATP level × morph dispersion | +0.020 | 0.04% | comparator |
| Dispersion × dispersion (ATP-side corrected only) | +0.117 | 1.4% | one-sided |
| **Dispersion × dispersion (symmetric — honest)** | **+0.067** | **0.4%** | **pre-registered primary** |
| Dispersion × morph shape | −0.170 | 2.9% | post-hoc grid max (not pre-reg) |

## Treatment effects (per-plate standardized difference vs baseline)
| Contrast | ATP (median) | morphology (ecc) | read |
|---|---|---|---|
| MIC-100 (DMSO→10) | **−7.6 SD (≈−49%)** | −0.4 SD | correctly-signed ATP depletion (sensor sanity) |
| COH-SR4 ≤1 µM (DMSO→1) | −0.66 SD | **−2.2 SD** | morphology-dominant |
| COH-SR4 >1 µM (1→3) | **+4.5 SD** | continues to −4 SD | ATP rise — artifact-suspect |
| FCCP 0.09→10 | +2.0 SD | −0.7 SD | wrong sign for uncoupler — artifact-suspect |
| Doxazosin (DMSO→10) | ~0 (−0.25 SD) | −0.5 SD | near-null (screen control) |

## Per-well retention vs each drug's matched vehicle (survivor/collider context)
| COH-SR4 3 µM | COH-SR4 5 µM | COH-SR4 10 µM | FCCP 10 µM | MIC-100 10 µM |
|---|---|---|---|---|
| 0.35 | 0.32 | 0.36 | **0.95** | 0.59 |

- COH-SR4 & MIC top doses are vs **DMSO_10**; **FCCP is vs its Oligomycin vehicle** (the matched baseline, since Oligomycin is held constant). FCCP's plain-DMSO-relative number (~0.32) is **not** the right contrast — it conflates Oligomycin's own toxicity.
- So COH-SR4 >1 µM is genuinely survivor-exposed (→0.35), but **FCCP retains ~0.95** — its ATP "rise" is **not** survival-driven (pH/saturation instead).

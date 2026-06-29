# Work Report — Blinded Named-Window Single-Cell layer

_Blinded report (Compound_NN / Window_NNN only). Companion to `BLINDED_NAMED_WINDOW_SUMMARY.md`._
_Scope of THIS report: the reconciliation/inventory foundation (Phases 0–3), the blinding-firewall fix, and the 20× understanding review. It also gives an honest accounting of a **concurrent** downstream build (Phases 4–11) that appeared in this directory and was **not** authored as part of the Phase 0–3 work._

> **STATUS — FINAL (current):** the deliverable is **complete and internally consistent**. Pipeline `00 → 01 → 02 → 03 → 04`; `FINAL_VERIFICATION.txt` = **OVERALL PASS** (that file is the authoritative per-check result and count); figures present; `output_hashes.csv` covers every deliverable file; frozen bundle 52/52 unmodified; no L4, causation/mediation/direction = FALSE. **§§1–5 below are build *history*** (including an intermediate state where figures were not yet generated and the downstream build was not yet conformed); the authoritative final state is §9 (verification & firewall scope) + §10 (final-packaging verification) and the deliverable files themselves.

---

## 1. What was built here, and by whom

| Component | Author | Status |
|---|---|---|
| `scripts/blinded_named_window/_config.R` | Phase 0–3 work, later **refactored** (portable ROOT/PUB/PRIV via env/args) by a concurrent process | reused by both layers |
| `scripts/blinded_named_window/00_reconcile_inventory.R` (Phases 0–3) | Phase 0–3 work | re-run cleanly under the refactor (19/19 pass) |
| `00–03` QC outputs + `requested_window_inventory.csv` | Phase 0–3 work | complete, verified |
| `.atpmm_private/blinded_named_window*/…` (private selector + name-bearing companions) | Phase 0–3 work | gitignored (firewall) |
| `scripts/blinded_named_window/01_analyze_single_cell_named_windows.R` (Phases 4–11) | concurrent process, then owned + conformed | finalized + verified (§4/§10) |
| `02_finalize_named_window_deliverable.R`, `03_make_figures.R`, `04_final_verification.R` | this work (conform to the 12 decisions; figures; verification) | complete |
| `04,05,07,08,09,10`, `all_compound_conclusions.csv`, `single_cell_added_value_conclusions.csv`, `BLINDED_NAMED_WINDOW_SUMMARY.md`, figures, `RUN_LOG/sessionInfo/output_hashes/FINAL_VERIFICATION` | conformed + finalized via 02/03/04 | complete (§10) |

The two layers share `_config.R` and the private selector; the downstream script reuses the frozen Phase 1–3 artifacts exactly as the foundation intended.

---

## 2. Phase 0–3 foundation (reconciliation + inventory)

Goal: protect the frozen blinded discovery, verify+reuse the frozen 538,455-cell table (no raw reload), and build the requested-window inventory.

- **Phase 0** — frozen discovery bundle verified **52/52 OK** (`results/blinded/BLINDED_FREEZE.sha256`); treated strictly read-only. Spec↔repo reconciliation recorded: the spec's literal raw Phase 1/3 (re-load `chronic-single-cell*.csv` + rebuild blinding) is satisfied here by **verify-and-reuse** of the frozen canonical cell table, per the project owner's instruction. A from-raw rebuild is a separate provenance audit, not a dependency.
- **Phase 1** — `01_input_validation_qc.csv`: **19/19 checks pass**. Cell-table sha256 matches the freeze manifest; all 5 reused inputs are freeze-covered; 538,455 rows / 720 wells / 3 plates / 218 conditions; 7 features present + numeric; composite key `(well_id, cell_id)` unique; blinded-ID patterns conform; vehicle/control rows carry empty `blind_compound_id` by design; leak scan clean; missingness matches frozen QC.
- **Phase 2** — `02_blinding_qc.csv` + `requested_window_inventory.csv`: all 10 requested windows resolved against the frozen manifest; **nothing gated away** (every window `included = TRUE`). The trusted private selector maps requested names → `Compound_NN` and confirms each is the uniquely-best key match (so a salt-variant is rejected). Manifest/landscape/flags confirmed blinded.
- **Phase 3** — `03_cell_table_qc.csv`: per-feature QC recomputed and **matches the frozen QC exactly**.

### Requested-window inventory (blinded)
| analysis_id | compound | regime | doses used | n_wells | notes |
|---|---|---|---|---|---|
| NW001 | Compound_018 | low | 0.3, 0.5, 1 | 9 | constant background BG_01 |
| NW002 | Compound_018 | high | 1.5, 3, 5, 10 | 12 | 4-dose → one-slope check pending |
| NW003 | Compound_015 | low | 0.15, 0.3, 0.5, 1 | 12 | **crosses solvent-regime/reference boundary** |
| NW004 | Compound_015 | high | 1, 1.5, 3 | 9 | |
| NW005 | Compound_009 | full | all 9 | 27 | **crosses regime**; local ratio on coherent subwindows only |
| NW006 | Compound_011 | high-3 | 3, 5, 10 | 9 | |
| NW007 | Compound_014 | broad | 0.5, 1, 1.5, 3 | 12 | low high-dose retention |
| NW008 | Compound_022 | mid (sensitivity) | 1, 1.5, 3, 5 | 12 | distinct from the alternate salt variant; 1–5 µM range = sensitivity (Decision 2) |
| NW009 | Compound_022 | high-3 (primary) | 3, 5, 10 | 9 | last-three selector = **primary** (Decision 2) |
| NW010 | Compound_012 | broad | 0.5, 1, 1.5, 3 | 12 | low high-dose retention |

---

## 3. Blinding-firewall breach — caught and fixed

A stop-time review flagged **"private blinding map exposed in ship paths."** It was correct, and on investigation it was **three** map leaks (all introduced during the foundation build), now fixed:

1. Private name-bearing outputs were under a bare `private/` directory that is **not** gitignored → relocated to `.atpmm_private/` (the repo's gitignored quarantine root); exposed tree deleted; defensive `/private/` rule added to `.gitignore`.
2. `_config.R` paired real names with `Compound_NN` in tracked code → real names moved to the gitignored `.atpmm_private/blinded_named_window/named_window_selector_PRIVATE.csv`, joined by `analysis_id` in the Phase 2 trusted step only.
3. A hardcoded `key_real_of("Compound_022") == "<name>"` disambiguation guard → replaced with a **map-free** uniquely-best-match rule (still rejects salt variants, names nothing).

**Verification after fix:** no real-name↔`Compound_NN` pairing in any git-trackable path; all 3 private files `git check-ignore` → ignored; whole-folder leak scan clean (including the concurrent Phase 4–11 outputs); frozen bundle still 52/52. The git-staged set contains only blinded scripts + blinded public outputs — no private files.

---

## 4. Concurrent downstream build (Phases 4–11) — accounting

A separate script, `01_analyze_single_cell_named_windows.R`, originally produced the Phase 4–11 outputs. **This has since been taken over, conformed to the owner's 12 decisions, independently audited, and finalized** — the description below records the *historical* intermediate state; the current state is captured in §9/§10 and the deliverable itself.

**Resolved since this section was first written:**
- **Figures now exist** (Phase 12 delivered via `03_make_figures.R`): `figures/fig_ATeam_vs_morphology_local_slopes.{png,pdf}` and `figures/fig_compound_window_conclusion_heatmap.{png,pdf}` + `FIGURE_CAPTIONS.md`. `figures/` is **not** empty.
- **All owner-required deliverables (final-packaging requirement #6) are present** — see §10 and `FINAL_VERIFICATION.txt` (OVERALL PASS, all checks). The original spec-§9 extras (`06_local_window_qc.csv`, `08_within_well_coupling_summary.csv`, `FREEZE_MANIFEST.csv`) are **not** part of the owner's final required set (Decision 10's relaxed list), so they are intentionally not produced.
- **Independently audited:** multiple codex stop-reviews + a 20× cross-check; the gate-caught issues (NW003 L4 over-call, cross-file consistency, withheld-reason propagation, downgraded-window wording, manager-sentence vs response-flag contradictions, provenance omission, incomplete hash manifest) were all fixed and re-verified.
- The non-prefixed alias files (`heterogeneity_transition_conclusions.csv` etc.) are intentional duplicates of the `07_/08_/09_`-prefixed files (both byte-identical), kept for naming-convention compatibility.

---

## 5. 20× understanding review (Opus + Codex)

Purpose: verify the work genuinely answers the questions and understands the project, watching for the project's known "answer-a-different-question" failure mode.

**Important caveat on the review:** the 20 reviews ran in two batches that read **different disk states** — the first 10 saw the Phase 0–3 foundation only; the top-up 10 ran after the concurrent Phase 4–11 files had appeared. So "scope accurate" flips between batches are an artifact of the directory changing mid-review, not of a single inconsistent claim.

**Convergent outcome:** purpose **understood** (15/20 "yes", 5 "mostly"; no reviewer found a misunderstanding of the goal). Both batches independently confirmed the hard cases were read correctly (the combination compound titrated against its constant background BG_01, not a plain vehicle; the duplicate "low" label resolved to the high window; salt-variant disambiguation correct; report-all/nothing gated; no mediation/sign/cell-unit violations).

**Findings (forward decisions, not code defects):**
1. **[MAJOR] Compound_021 / acceptance Q6** — you asked about it directly; it was silently deferred. Compound_021 is **correctly not** one of the 10 named windows (spec §4.1 excludes it), but its answer already exists in the frozen discovery and the named-window summary never restates it or cross-references it. See §6.
2. **[MINOR — RESOLVED] NW008/NW009 primary/sensitivity tag** (the dual-window compound) — the spec leads with "last three" and lists "also 1–5 µM" as secondary; an earlier draft had these inverted. **Resolved per Decision 2:** NW009 (last-three, 3;5;10) = **primary**, NW008 (1–5 µM) = sensitivity, applied consistently across `_config.R`, the inventory, and all output tables.
3. **[MINOR] §9 completeness** of the concurrent build (the missing files/figures in §4).
4. **[NIT] Reconciliation log** reads "RECONCILIATION COMPLETE" without a "Phases 4–13 / Q1–Q7 pending" note.

---

## 6. The Compound_021 answer (from frozen data, blinded)

The honest answer to "is the highest conclusion for Compound_021 that A and M move oppositely and proportionally — and how is that different from correlated?" depends on the gate set, and the project's own stricter gates **withhold** proportionality:

- **Frozen `results/blinded/all_compound_conclusions.csv` (stricter honest gates, full window):** A rises weakly and non-monotonically (t≈2.96, below the 3.2 denominator gate); M falls strongly and non-monotonically; `joint_pattern = opposite_direction`; **`ratio_verdict = withheld`** (denominator not strong, both channels non-monotone, leave-one-out + retention fail); within-cell A–M coupling ≈0 (Pearson≈0.06).
- **Original discovery gates (narrower window):** bM/bA ≈ −0.49, Fieller [−0.85, −0.38], REPORTED — real, but a weaker-gate result that the stricter screen supersedes.

**Defensible conclusion:** *opposite-direction, dose-associated co-response* — **not** proportional local coupling, and not mere correlation. It is stronger than correlation because it uses dose ordering + plate replication + a slope relationship; it is weaker than proportional coupling because the slope **ratio is withheld** under honest QC; and it is not causal mediation. The near-zero within-cell coupling is consistent with "dose-level trend, not cell-level coupling." Do **not** let the spec's pedagogical "Compound_021 shows proportional coupling" example wording drive the verdict.

---

## 7. How to verify
```
# from repo root
sha256sum -c results/blinded/BLINDED_FREEZE.sha256              # frozen discovery still 52/52
Rscript scripts/blinded_named_window/00_reconcile_inventory.R   # re-runs Phases 0-3 (19/19)
# leak scan: grep the public dir against the PUBLIC_DENY token list defined in scripts/blinded_named_window/_config.R -> must be clean
git check-ignore .atpmm_private/blinded_named_window/named_window_selector_PRIVATE.csv  # -> ignored
```
Public outputs: `results/blinded_named_window_single_cell/`. Name-bearing companions (gitignored): `.atpmm_private/blinded_named_window*/`.

---

## 8. The 12 decisions — implementation status

All 12 decisions implemented. You chose **"conform the concurrent build"**; a finalization pass (`scripts/blinded_named_window/02_finalize_named_window_deliverable.R`) reuses the concurrent analytic outputs and conforms them. Independently re-verified (frozen 52/52; whole-dir leak scan clean incl. the rewritten summary). A codex cross-check of the finalizer is the last gate.

| Decision | Status |
|---|---|
| OVERALL / 5 — never modify the frozen bundle | ✅ honored (results/blinded/ read-only, 52/52 throughout) |
| 1 — Compound_021 `direct_question_frozen_carry_forward`, `included_in_named_window_inventory=FALSE`, old −0.4872=`original_gate_reported`, strict=withheld→opposite-direction co-response, causation/mediation/direction=FALSE, manager sentence | ✅ done (row 11 of all_compound_conclusions.csv, **not** counted in the 10) |
| 2 — NW009 (last-three 3;5;10) = **primary**, NW008 (1–5 µM) = sensitivity | ✅ done (`_config.R` roles swapped; inventory + tables relabeled; both rows kept, distinct doses) |
| 3 — ~0 within-well coupling as benchmark, not QC failure; distinguish dose-level / proportional / within-well / heterogeneity | ✅ done (verbatim wording in summary) |
| 4 — reconciliation log: "freeze+input reconciliation complete; Phases 4–13 pending" | ✅ done |
| 6 + 10 — ladder L0–L4 (never L5); `causation/mediation/direction=FALSE`; `evidence_level_0_to_4`; full schema; 10 required files | ✅ done (all rows FALSE; realized levels ∈ {2,3}, no window reaches L4; 36-col schema + carry-forward cols) |
| 7 — distinguish correlation / coordinated / proportional / mediation (verbatim) | ✅ done |
| 8 — ATeam sign mathematical only | ✅ done (no forbidden phrases; rule stated) |
| 9 — 5 endpoint families incl. `heterogeneity_to_level` | ✅ done (`09_…` now has all 5; new family uses 01's SUR/Fieller verbatim) |
| 11 — every requested window incl./reason/doses/QC/conclusion + dual-window fields | ✅ done (inventory augmented; all 10 included=TRUE) |
| 12 — work-report + confirmations | ✅ this report + confirmations below |

### Decision 12 confirmations
1. **20× reviewer tally** — provided (purpose understood 15/20 "yes" + 5 "mostly", 0 misunderstanding; one major finding = Compound_021/Q6, now resolved by Decision 1).
2. **Blinded markdown work-report** — this file.
3. **Frozen inputs protected** — ✅ `results/blinded/` 52/52, read-only, never written.
4. **No raw names leaked into public outputs** — ✅ whole-dir leak scan clean (incl. rewritten summary + this report; one leak I introduced in an earlier draft of this report was caught by codex and fixed).
5. **All required named windows analyzed or explicitly handled** — ✅ all 10 in `all_compound_conclusions.csv` with doses/QC/`highest_allowed_conclusion`; none failed-without-reason.
6. **Compound_021 surfaced as direct-question carry-forward only** — ✅ `included_in_named_window_inventory=FALSE`, not among the 10.
7. **Phase 7/8 weak within-well coupling = benchmark, not QC failure** — ✅ stated verbatim in the summary.
8. **Outputs only under `results/blinded_named_window_single_cell/` + gitignored `.atpmm_private/`** — ✅ verified; nothing written to `results/blinded/`.

### Evidence-ladder result (named windows) — after codex-driven gate fixes
**No named window reaches L4 (proportional local coupling)** under the strict gates — the honest result for a multi-regime / retention-limited replicated screen. A codex cross-check caught that the prior build awarded NW003 an L4 over-call (its window crosses a solvent-regime boundary, `multi_regime_flag=TRUE`) and that retention QC wasn't enforced in the ladder; both were fixed (multi-regime and retention now gate L3/L4).
- **L3 coordinated dose-associated co-response:** NW002; NW003 (slope ratio **withheld**, `multi_regime_or_regime_crossing`); plus the Compound_021 frozen carry-forward.
- **L2 simple association:** NW001 and NW004–NW010 (NW004–010 capped at L2 by failed retention QC).
- **No L5 ever** (causal mediation/direction not assignable); `causation/mediation/direction = FALSE` on every row.

Manager answer: this replicated 3-plate dose-response screen **cannot nominate causation, mediation, or A→M / M→A direction**. The strongest conclusion any window supports is coordinated dose-associated co-response (L3); none clears the QC bar for proportional local coupling (L4) once multi-regime and retention gates are enforced.

---

## 9. Final verification & firewall scope

**Final codex ship-gate: `pass_with_minor` — SHIP SAFE.** All decision-gate fields, cross-file consistency, evidence-ladder/wording alignment, dedup, and the firewall pass. The single non-blocking WARN is a count-framing note: the freeze manifest pins **52 artifacts and all 52 verify**; `results/blinded/` additionally holds non-frozen log files outside the freeze set, and this layer never writes there.

This deliverable went through several gate rounds, each fixing a real issue: (1) a private decode-map leak into ship paths → relocated to gitignored `.atpmm_private/`; (2) an NW003 L4 over-call on a regime-crossing window → multi-regime + retention now gate L3/L4; (3) cross-file contradictions where downstream tables/narratives outran the capped headline → `all_compound_conclusions.csv` is now the single source of truth, propagated to `09`/`10`/`single_cell_added_value`; (4) overstated co-response wording on downgraded windows → all sentences driven by the authoritative capped conclusion.

**Firewall scope (what is and isn't blinded):** blinding hides **compound identities** (real names → `Compound_NN`), raw position/plate labels, and raw vehicle/background solvent names (→ `BG_NN`), plus pharmacological classes and mechanisms. It does **not** hide the **measurement modality** names — `ATeam` (the FRET reporter, "A") and `morphology` ("M") — which the project spec and Decision 8 use verbatim ("the ATeam reporter signal's sign is mathematical only"). So `ATeam`/`ateam` appearing in prose and in frozen-derived column headers is intentional and correct, not a leak.

**Conclusion-flag naming:** `causation_supported` / `mediation_supported` / `direction_identified` (all literal FALSE) follow the owner's Decision 1/6 wording exactly.

---

## 10. Final packaging verification (saved + reproducible)

A reproducible verification script, `scripts/blinded_named_window/04_final_verification.R`, writes `FINAL_VERIFICATION.txt` to this folder with one PASS/FAIL line per check. Result: **OVERALL PASS — all checks pass** (the authoritative per-check list and current count live in `FINAL_VERIFICATION.txt`, so this report never hardcodes a count that could drift).

**Manager-sentence vs response-flag contradiction check (requirement):**
- all 10 named windows checked;
- `all_compound_conclusions.csv` checked → **0 contradictions**;
- `single_cell_added_value_conclusions.csv` checked → **0 contradictions**.

**Required final verification statement:**
- frozen blinded bundle: **52/52 hashes pass**;
- `results/blinded/` remained **read-only** (no modify/delete);
- whole-directory **leak scan clean**;
- **all 10 named windows** represented;
- **Compound_021 handled only as a direct-question carry-forward** (`included_in_named_window_inventory = FALSE`; not in the 10);
- `causation_supported = FALSE` for all rows;
- `mediation_supported = FALSE` for all rows;
- `direction_identified = FALSE` for all rows;
- evidence levels are limited to **{2, 3}**;
- **Level 4 proportional coupling is not reached by any named window** under current gates;
- **Level 5 (causal mediation / direction) is not assignable because the dataset design cannot identify causal mediation, not because causal mediation was proven absent.**

**Highest-level language (no overclaim):** Level 3 rows use "coordinated dose-associated co-response" (never "proportional coupling"); "proportional local coupling" appears only as a Level-4 definition/term, and zero named windows are Level 4. No row asserts causal mediation, direction identified, A→M / M→A, ATP depletion/production, or correct/wrong sign.

**Reproduce:** `Rscript scripts/blinded_named_window/04_final_verification.R` (pipeline order `00 → 01 → 02 → 03 → 04`).

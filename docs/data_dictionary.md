# Data Dictionary — Chronic Single-Cell ATP × Morphology Screen

**Project:** ATP_MorphMediationAnalysis
**Lab:** Gerencser Lab, Buck Institute for Research on Aging
**Source files:** `MetaData/` (uploaded by H. Cheng, 2026-06-18)
**Last updated:** 2026-06-18

---

## 1. Overview

A **chronic drug-screen, single-cell live-imaging experiment** on the Gerencser-lab
ATeam/morphology imaging platform. Each cell was imaged once (a fixed endpoint
snapshot — *not* a timelapse) in two channels:

- **ATeam** — a genetically-encoded FRET **ATP biosensor**; pixel value ≈ cytosolic ATP level.
- **Morph** — **mitochondrial morphology** (segmented "fibers", with length and eccentricity).

| Quantity | Value |
|---|---|
| Cells (objects) | **538,455** |
| Wells | **720** |
| Plates (replicates) | **3** — DST1, DST2, DST3 |
| Conditions | **218** (1 DMSO main control + dose-responses) |
| Folders | 1 — "Chronic Image Files" |
| Frames | 1 (single endpoint snapshot per cell) |

---

## 2. File inventory and grain

| File | Size | Rows | Grain | Role |
|---|---|---|---|---|
| `chronic-single-cell_objects.csv` | 57 MB | 538,455 | **one cell per row** | the single-cell data: per-cell ATP + morphology |
| `chronic-single-cell_categories.csv` | 8 KB | 218 | dictionary | decodes integer category codes → human-readable names |
| `chronic-single-cell.csv` | 480 KB | 720 | **one well per row** | well-level summary metrics + plate-map metadata |

---

## 3. How the files link (verified by direct join)

```
chronic-single-cell_objects.csv  (one row = one cell)
   row_id ───────────────┐   foreign key = WELL  (globally unique; nests inside plate)
   object_id             │   per-cell id (unique within a well)
   folder_category = 1 ──┼──► categories.csv "Folder Name"  = "Chronic Image Files"
   base_category  1..3 ──┼──► categories.csv "Base Name"     = DST1 / DST2 / DST3 (plate)
   position_category ────┼──► categories.csv "Position Name" = one of 218 conditions
                         │
                         └──► chronic-single-cell.csv (same row_id) = Well label (e.g. C3),
                              Barcode, plate Column/Row, + well-level summary statistics
```

**Category encoding:** 1-based integer → name, **separate per dimension**. In
`categories.csv`, `category_index` indexes three independent columns: `Folder Name`
(1 entry), `Base Name` (3 entries: DST1/2/3), `Position Name` (218 entries).

**Verified consistency** (the two routes to a cell's condition agree):
`objects.row_id=1` → `base=1, pos=1`; `chronic-single-cell.csv` row_id=1 →
`Base=DST1, Position="DMSO_10+Oligomycin A - 2_2", Well=C3`; `categories` position
index 1 = `"DMSO_10+Oligomycin A - 2_2"`. ✓

**Structural guarantees (checked):**
- `row_id` is a **globally-unique well key** — 0 row_ids span >1 plate, 0 span >1 condition.
  So *well nests cleanly inside plate*, and each well carries exactly one condition.
- `frame` is always 1 → **cross-sectional** (single snapshot). `timestamp` (16384–27136)
  is an acquisition clock only, not biological time.

---

## 4. Column dictionary — `chronic-single-cell_objects.csv` (per cell)

| # | Original name | Clean name | Group | Meaning |
|---|---|---|---|---|
| 1 | `row_id` | `well_id` | identity | well (FK to well-file & plate) |
| 2 | `object_id` | `cell_id` | identity | per-cell id within well |
| 3 | `frame` | `frame` | identity | always 1 |
| 4 | `timestamp` | `timestamp` | identity | acquisition clock (not biological time) |
| 5 | `folder_category` | `folder` | identity | =1 |
| 6 | `base_category` | `plate_idx` | identity | 1/2/3 → DST1/2/3 |
| 7 | `position_category` | `cond_idx` | identity | 1..218 → condition |
| 8 | `Median of fiber length in Morph Subcellular` | `morph_med_fiberlen` | **mito morphology** | within-cell median mito segment length |
| 9 | `MAD of fiber length in Morph Subcellular` | `morph_mad_fiberlen` | mito morphology | within-cell dispersion of segment length |
| 10 | `Median of eccentricity in Morph Subcellular` | `morph_med_ecc` | mito morphology | within-cell median segment eccentricity |
| 11 | `MAD of eccentricity in Morph Subcellular` | `morph_mad_ecc` | mito morphology | within-cell dispersion of segment eccentricity |
| 12 | `Variance of fiber length in Morph Subcellular` | `morph_var_fiberlen` | mito morphology | within-cell variance of segment length |
| 13 | `Variance of eccentricity in Morph Subcellular` | `morph_var_ecc` | mito morphology | within-cell variance of segment eccentricity (fragmentation/heterogeneity proxy) |
| 14 | `Each of eccentricity in Cells` | `cell_ecc` | whole-cell | the cell's own eccentricity (shape) |
| 15 | `Each of area in Cells` | `cell_area` | whole-cell | the cell's footprint area (size) |
| 16 | `Median of pixel values in ATeam Subcellular` | `atp_median` | **ATP** | within-cell median ATP-sensor signal (ATP *level*) |
| 17 | `Mean of pixel values in ATeam Subcellular` | `atp_mean` | ATP | within-cell mean ATP signal (ATP *level*) |
| 18 | `MAD of pixel values in ATeam Subcellular` | `atp_mad` | ATP | within-cell ATP dispersion (*heterogeneity*) |
| 19 | `Variance of pixel values in ATeam Subcellular` | `atp_var` | ATP | within-cell ATP variance (*heterogeneity*) |

**Key interpretive point:** every ATP and morphology column is a **within-cell summary
statistic over subcellular pixels/segments**, so:
- `atp_median` / `atp_mean` = the cell's **ATP level**;
- `atp_var` / `atp_mad` = within-cell **ATP heterogeneity** (a different construct);
- `morph_var_ecc` / `morph_mad_ecc` = within-cell **morphological heterogeneity**
  (mixed round vs elongated mitochondria → fragmentation proxy).

**Missingness:** morphology columns 0%; `atp_median`/`atp_mean`/`atp_mad` missing on
**19 cells** total (0.004%); `atp_var` 0%. Negligible — handled by per-fit `na.omit`.

### Well-file columns (`chronic-single-cell.csv`) — used only for the plate map
`row_id, dataset_key, Folder Name, Base Name, Position Name, Well Label, Barcode,
Position Number, Frame, Column, Row, Pipeline Name, Pipeline File`, followed by ~48
well-level aggregate statistics (e.g. `Mean of Segments measuring Mean of area in
Morph Field`). The per-cell analysis does **not** require this file; it is the
well-level rollup of the same measurements plus the physical plate coordinates.

---

## 5. Experimental design and condition naming

218 conditions = DMSO vehicle controls + **9-point dose-responses** on a fixed grid:

```
dose grid (µM, categorical — effects are non-linear in dose):
  0.09, 0.15, 0.3, 0.5, 1, 1.5, 3, 5, 10        ("_10" = top dose)
```

Two naming grammars coexist:

| Form | Example | Reading |
|---|---|---|
| single drug | `Doxazosin mesylate_5+DMSO_5` | drug at 5, DMSO co-titrated to balance solvent |
| combination | `FCCP - 10_10+Oligomycin A - 2_2` | `Drug - <max>_<dose>`; here FCCP titrated, **Oligomycin A held fixed at 2** |

**Solvent matching:** top six doses are balanced so drug+DMSO = 10 (e.g. `3+DMSO_7`);
the bottom three (0.3, 0.15, 0.09) are balanced to 0.3 (`0.15+DMSO_0.15`,
`0.09+DMSO_0.21`). The matched vehicle control for a **top dose** is **`DMSO_10`**.

**Main control:** `DMSO_10` = **`position_category` 3** — 59,190 cells across **66 wells**
(~22/plate), since it is the plate-wide reference. Every drug top-dose occupies just
**1 well per plate (3 wells total)**.

---

## 6. The four starting drugs (DMSO_10 vs `_10` top dose)

| Drug | Top-dose `cond_idx` | Top-dose cells | Series present | Mechanism (brief) |
|---|---|---|---|---|
| **FCCP + Oligomycin A (2)** | **201** | 846 | all 9 (Oligo fixed at 2) | uncoupler on ATP-synthase block |
| **MIC-100** | **15** | 1,590 | 8 clean (0.09 only in R162 combo, idx 90) | — |
| **COH-SR4** | **178** | 971 | all 9 | AMPK activator / mito-active |
| **Doxazosin mesylate** | **34** | 2,016 | all 9 | α1-adrenergic antagonist |

Control `DMSO_10` = `cond_idx` **3** (59,190 cells, 66 wells).

**Descriptive preview (control mean ATeam ≈ 1.58; Var-ecc ≈ 0.0248):**

| Drug | ATeam mean (top dose) | Var-ecc (top dose) | Pattern |
|---|---|---|---|
| MIC-100 | ~0.80 | ~0.027 | **strong ATP depletion**, small morph change |
| COH-SR4 | ~1.97 | ~0.035 | ATP up, morph heterogeneity up |
| FCCP+Oligo | ~1.92 | ~0.035 | ATP up, morph heterogeneity up |
| Doxazosin | ~1.55 | ~0.026 | minimal effect on both |

---

## 7. Notes that govern the analysis

1. **Survivorship gradient.** Cell counts fall with dose (FCCP 1,293→846; COH-SR4
   2,895→971), i.e. chronic toxicity kills cells and high-dose wells contain *selected
   survivors*. Conditioning on survival can **induce non-causal ATP–morph correlations**
   (collider/selection bias) — a direct threat to the within-cell mediator→outcome path.
2. **Pseudoreplication.** Cells nest in wells nest in plates; **treatment is assigned at
   the well level**. Cell-to-cell heterogeneity powers the within-condition (mediator→
   outcome) path, but the treatment→mediator path's true replication is **wells**
   (3 drug wells vs ~22 control wells/plate). All models therefore use a **random
   intercept for `well_id`** (and plate as a fixed covariate).
3. **Direction is assumed, not tested.** A single snapshot has no temporal precedence,
   so `T→ATP→Morph` and `T→Morph→ATP` are *both* estimable and the data cannot adjudicate
   between them. Mediation here is hypothesis-generating (same posture as the NFU1
   mediation in the BetaCell_T2D manuscript).
4. **Plate effects are negligible** (control ATeam mean 1.583/1.584/1.587 across plates),
   so plate enters as a light fixed covariate; no heavy per-plate renormalization needed.
5. **Cell size** (`cell_area`) and `cell_ecc` are candidate confounders of ATP↔morph
   and available as sensitivity covariates.

---

## 8. Mediation framing (see `scripts/02_mediation_dmso_vs_topdose.R`)

> ⚠️ **SUPERSEDED (2026-06-18).** Script 02's `lmer`/`mediate` framing below is deprecated
> (fake precision at 3 wells). The current implementation is `scripts/04_dose_resolved_coupling.R`,
> which leads with the symmetric cell-level **coupling** (not mediation), reports both causal
> orderings only as nominations, and emits no calibrated mediation estimate. See `results/SUMMARY.md`
> (v2) and `docs/analysis_plan.md` (v2). The text below is retained for provenance only.

For each drug, binary `T` = {`DMSO_10`, drug `_10`}, two causal orderings are compared:

```
Model A:  T ──a──► ATP ──b──► Morph        indirect (ACME) = a·b
Model B:  T ──a──► Morph ──b──► ATP
```

The current screen fits mixed-effects mediator and outcome models with `lme4::lmer`,
random intercept `(1|well_id)`, and plate fixed effects. The indirect effect is the
linear product of paths `a*b`; uncertainty is approximated by parametric normal draws
from the two fixed effects. This avoids the much slower `mediation::mediate` prediction
simulation over ~60k control cells per contrast.

Mediator and outcome are z-scored within each drug's analysis set so paths/indirect
effects are comparable across drugs and metrics. Default ATP metrics tested:
`atp_median`, `atp_var`; default morphology metric: `morph_var_ecc`. The exact dose-label
map is in `results/starting_drug_dose_labels.csv`; the top-dose mediation screen is in
`results/mediation_results_dmso_vs_top.csv`.

Because treatment is assigned at the well level, `scripts/03_well_level_bootstrap_mediation.R`
also writes `results/treatment_effect_screen.csv` and
`results/mediation_bootstrap_results.csv`. Those files use well means and bootstrap wells
within the control/drug arms, so their intervals reflect treatment-level replication rather
than cell count.

#!/usr/bin/env Rscript
# 07_analyze_within_well_coupling.R — BLINDED ANALYSIS (plan PHASE 8): estimate the within-well ATeam-morphology
# association. For every well, compute the across-cell association between the selected ATeam feature (A_level)
# and the morphology feature (M_level): raw Pearson + Spearman, and an area-adjusted partial correlation
# r(A,M | cell_area) as a sensitivity analysis. Report the three plate-specific (per-well) estimates per
# (compound,dose) and summarize by median + range across the 3 plates — NEVER a cell-level bootstrap CI as
# treatment-level precision (1 well/dose/plate; the cell-level r has huge n but the treatment unit is the well).
# A within-well-centered POOLED Pearson r per region carries the "symmetric mean-corrected" variant (per-well
# centering is location-invariant, so it only bites when pooling across a region's wells). Associations are
# compared across stable-low / transition / stable-high regions (anchored on the nominated series) plus a
# well-powered vehicle-control reference. FIREWALL: sources ONLY _common_public.R; reads ONLY results/blinded/*.
#
# DESIGN (plan-reviewed, plan_sound=TRUE): D1 per-well coupling for ALL wells (incl. vehicle controls), but the
# per-(compound,dose) aggregate + region comparison are restricted to dose-bearing eligible wells (empty-compound
# vehicle rows have no dose). D2 selected features = A_level x M_level (cell_area = area-adjustment covariate only).
# Wells with < MIN_CELLS_PER_WELL complete cells are reported but EXCLUDED (include=FALSE) from every summary.
# Descriptive only — the per-well r distribution is near-zero; nothing is labeled significant.
#
# Inputs : 02_cell_table.rds, 05_transition_nominations.csv, 03_well_survival_flags.csv.
# Outputs: 07_within_well_coupling.csv (per well), 07_coupling_across_plates.csv (per compound x dose:
#          median+range across 3 plates), 07_coupling_by_region.csv (per series x region: pooled-centered r +
#          per-well r median/range; explicit grid so empty regions show n_wells=0).

source("/opt/GitHub/ATP_MorphMediationAnalysis/scripts/blinded/_common_public.R")
SCRIPT <- "07_analyze_within_well_coupling"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")

A_FEAT <- "A_level"; M_FEAT <- "M_level"; AREA <- "cell_area"
VEH_ROLES     <- c("main_vehicle_control", "solvent_matched_vehicle_control", "matched_background_vehicle")
REGION_LABELS <- c("stable_low", "transition", "stable_high", "vehicle_control", "other")

cells <- readRDS(PUB_CELLS); setDT(cells)
noms  <- fread(file.path(OUT, "05_transition_nominations.csv"))[nominated == TRUE]
flg   <- fread(PUB_FLAGS)
assert_or_stop(nrow(cells) == EXPECT$n_cells, sprintf("cell table not %d rows (%d)", EXPECT$n_cells, nrow(cells)))
assert_or_stop(nrow(noms) == 3L, sprintf("expected 3 nominations, got %d", nrow(noms)))

# ---- per-well coupling (complete-case A,M,area; partial via residuals) ----
cw <- cells[is.finite(get(A_FEAT)) & is.finite(get(M_FEAT)) & is.finite(get(AREA))]
wellr <- cw[, {
  a <- A_level; m <- M_level; ar <- cell_area; nn <- .N
  has_var <- sd(a) > 0 & sd(m) > 0
  rp <- if (has_var) cor(a, m) else NA_real_
  rs <- if (has_var) cor(a, m, method = "spearman") else NA_real_
  ra <- if (has_var & sd(ar) > 0) {
    rA <- residuals(lm(a ~ ar)); rM <- residuals(lm(m ~ ar))
    if (sd(rA) > 0 & sd(rM) > 0) cor(rA, rM) else NA_real_
  } else NA_real_
  .(n_cells = nn, r_pearson = rp, r_spearman = rs, r_area_adj = ra)
}, by = well_id]
meta <- unique(cells[, .(well_id, plate_id, blind_compound_id, solvent_regime, within_regime_dose_rank,
                         dose_uM, eligible_for_dose_axis, analysis_role)])
assert_or_stop(nrow(meta) == EXPECT$n_wells, sprintf("well metadata not 720 rows (%d)", nrow(meta)))
wellr <- merge(wellr, meta, by = "well_id")
wellr <- merge(wellr, flg[, .(well_id, retention, flag_low_retention)], by = "well_id", all.x = TRUE)
wellr[, include := n_cells >= MIN_CELLS_PER_WELL]
assert_or_stop(nrow(wellr) == EXPECT$n_wells, sprintf("per-well rows not 720 (%d)", nrow(wellr)))

# ---- region tagging (per nominated series + vehicle reference; everything else 'other') ----
wellr[, region := "other"]
wellr[analysis_role %in% VEH_ROLES, region := "vehicle_control"]
nomseries <- unique(noms[, .(blind_compound_id, solvent_regime, win_lo, win_hi)])
for (i in seq_len(nrow(nomseries))) {
  s <- nomseries[i]
  e <- wellr$blind_compound_id == s$blind_compound_id & wellr$solvent_regime == s$solvent_regime & wellr$eligible_for_dose_axis == TRUE
  wellr[e & within_regime_dose_rank >= s$win_lo & within_regime_dose_rank <= s$win_hi, region := "transition"]
  wellr[e & within_regime_dose_rank <  s$win_lo, region := "stable_low"]
  wellr[e & within_regime_dose_rank >  s$win_hi, region := "stable_high"]
}

perwell <- wellr[, .(well_id, plate_id, blind_compound_id, solvent_regime, within_regime_dose_rank, dose_uM,
                     eligible_for_dose_axis, analysis_role, region, n_cells, include, retention, flag_low_retention,
                     r_pearson, r_spearman, r_area_adj)]
setorder(perwell, blind_compound_id, solvent_regime, within_regime_dose_rank, plate_id, well_id)  # well_id tiebreak: explicit order

# ---- across-plates summary (dose-bearing eligible wells only; exclude empty-compound vehicle rows) ----
axis <- perwell[include == TRUE & blind_compound_id != "" & eligible_for_dose_axis == TRUE & !is.na(within_regime_dose_rank)]
acrossplates <- axis[, .(n_plates = .N,
                         med_r_pearson = median(r_pearson), min_r_pearson = min(r_pearson), max_r_pearson = max(r_pearson),
                         med_r_spearman = median(r_spearman), min_r_spearman = min(r_spearman), max_r_spearman = max(r_spearman),
                         med_r_area_adj = median(r_area_adj), min_r_area_adj = min(r_area_adj), max_r_area_adj = max(r_area_adj),
                         total_cells = sum(n_cells)),               # descriptor only; NEVER a treatment-level CI
                     by = .(blind_compound_id, solvent_regime, within_regime_dose_rank, dose_uM)]
setorder(acrossplates, blind_compound_id, solvent_regime, within_regime_dose_rank)

# ---- within-well-centered cells for the POOLED region r (variant b) ----
cw2 <- merge(cw, perwell[, .(well_id, region, include)], by = "well_id")
cw2 <- cw2[include == TRUE]
cw2[, `:=`(Ac = A_level - mean(A_level), Mc = M_level - mean(M_level)), by = well_id]   # within-well centering (step 2)

# ---- by-region comparison: explicit (series x region) grid so empty regions surface as n_wells=0 ----
grid <- rbind(CJ(series_compound = nomseries$blind_compound_id, region = c("stable_low","transition","stable_high")),
              data.table(series_compound = "", region = "vehicle_control"))
calc_region <- function(scomp, reg) {
  wsel <- if (reg == "vehicle_control") perwell[region == "vehicle_control" & include == TRUE]
          else perwell[blind_compound_id == scomp & region == reg & include == TRUE]
  csel <- cw2[well_id %in% wsel$well_id]
  data.table(series_compound = scomp, region = reg, n_wells = nrow(wsel), n_cells = nrow(csel),
             pooled_centered_r = if (nrow(csel) > 2 && sd(csel$Ac) > 0 && sd(csel$Mc) > 0) cor(csel$Ac, csel$Mc) else NA_real_,
             median_perwell_pearson  = if (nrow(wsel) > 0) median(wsel$r_pearson) else NA_real_,
             min_perwell_pearson     = if (nrow(wsel) > 0) min(wsel$r_pearson) else NA_real_,
             max_perwell_pearson     = if (nrow(wsel) > 0) max(wsel$r_pearson) else NA_real_,
             median_perwell_area_adj = if (nrow(wsel) > 0) median(wsel$r_area_adj) else NA_real_)
}
byregion <- rbindlist(lapply(seq_len(nrow(grid)), function(i) calc_region(grid$series_compound[i], grid$region[i])))
setorder(byregion, series_compound, region)

# ---- gates + leak guard ----
g <- list(); addg <- function(c, p, d="") g[[length(g)+1]] <<- data.table(check=c, pass=isTRUE(p), detail=d)
addg("perwell_720",        nrow(perwell) == EXPECT$n_wells, sprintf("%d", nrow(perwell)))
addg("included_wells",     perwell[include == TRUE, .N] >= 1L, sprintf("%d incl / %d excl", perwell[include==TRUE,.N], perwell[include==FALSE,.N]))
addg("no_empty_compound_in_axis", acrossplates[blind_compound_id == "" | is.na(within_regime_dose_rank), .N] == 0L, "")
addg("nplates_le3",        acrossplates[, all(n_plates >= 1L & n_plates <= EXPECT$n_plates)], "")
addg("byregion_grid_7",    nrow(byregion) == 7L, sprintf("%d", nrow(byregion)))
addg("c004_stable_high_empty", byregion[series_compound == nomseries$blind_compound_id[nomseries$win_hi==max(nomseries$win_hi)][1] & region == "stable_high", n_wells] == 0L, "Compound_004 has no rank>win_hi")
addg("region_labels_valid", perwell[!(region %in% REGION_LABELS), .N] == 0L, "")
addg("no_cell_n_ci_columns", !any(grepl("(_ci|_se|_pval|p_value)", names(acrossplates))), "")
gdt <- rbindlist(g)
assert_public_clean(perwell,      allow_vocab = REGION_LABELS, context = "phase-8 perwell")
assert_public_clean(acrossplates, context = "phase-8 across-plates")
assert_public_clean(byregion,     allow_vocab = REGION_LABELS, context = "phase-8 by-region")

# ground-truth cross-check (printed; proves the per-well computation): W0313 vehicle, W0568 transition
gt <- perwell[well_id %in% c("W0313","W0568"), .(well_id, region, n_cells, r_pearson, r_spearman, r_area_adj)]
cat("\n-- ground-truth wells (expect W0313 ~ -0.055/0.008/-0.060 ; W0568 ~ -0.005/0.055/-0.009) --\n"); print(gt)
cat("\n-- per-well Pearson r(A,M) distribution (included wells) --\n")
print(perwell[include == TRUE, .(median = median(r_pearson), p05 = quantile(r_pearson,.05), p95 = quantile(r_pearson,.95))])
cat("\n-- by-region comparison --\n"); print(byregion)
cat("\n-- gates --\n"); print(gdt)

fails <- gdt[pass == FALSE]
if (nrow(fails)) { log_line(SCRIPT, sprintf("FAIL: %d gates", nrow(fails)))
  stop(sprintf("PHASE 8 FAILED:\n%s", paste(sprintf("  - %s [%s]", fails$check, fails$detail), collapse="\n")), call.=FALSE) }
safe_fwrite(perwell,      file.path(OUT, "07_within_well_coupling.csv"))   # fail-closed
safe_fwrite(acrossplates, file.path(OUT, "07_coupling_across_plates.csv"))
safe_fwrite(byregion,     file.path(OUT, "07_coupling_by_region.csv"))
log_line(SCRIPT, sprintf("perwell %d (incl %d) | across-plates %d | by-region %d | firewall+leak-guard clean | wrote 3 outputs",
                         nrow(perwell), perwell[include==TRUE,.N], nrow(acrossplates), nrow(byregion)))
cat("\n== PHASE 8 (within-well coupling) PASSED ==\n")

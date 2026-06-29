#!/usr/bin/env Rscript
# 04_map_categorical_dose_responses.R — BLINDED ANALYSIS (Phase 5): complete categorical dose-response
# landscape. Re-keyed to the frozen public contract. FIREWALL: sources ONLY _common_public.R (no key, no
# source MetaData); reads ONLY public results/blinded/ artifacts. Methodology unchanged from the audited
# pre-refactor version; only the contract wiring differs — eligibility-flag gating (not !is.na dose),
# canonical within_regime_dose_rank join from the manifest, anonymized SolventRegime_NN/Plate_NN labels,
# assert_public_clean leak guard, and fail-closed writes via safe_fwrite.
#
# Dose stays categorical; NO global linear fit; the full landscape is saved BEFORE any window selection.
# Dose-regime boundaries are enforced SOLELY by partitioning adjacency on the anonymous solvent_regime id.
#
# Outputs: 04_categorical_dose_landscape.csv (per-plate; all stats + retention + flags; display incl non-eligible)
#          04_dose_plate_median.csv          (display-only median-across-plates summary)
#          04_adjacent_interval_slopes.csv   (within-regime adjacent diffs/slopes, keyed by lower-rank dose)
#          04_shape_annotations.csv          (per compound x feature x regime: shape, n_diffs-gated)

source("/opt/GitHub/ATP_MorphMediationAnalysis/scripts/blinded/_common_public.R")
SCRIPT <- "04_map_categorical_dose_responses"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")
feat <- SPEC_FEATURE_NAMES

met <- fread(PUB_METRICS); flg <- fread(PUB_FLAGS); man <- fread(PUB_MANIFEST)
assert_or_stop(nrow(met) == EXPECT$n_wells * length(feat), sprintf("metrics not 5040 (%d)", nrow(met)))
assert_or_stop(nrow(flg) == EXPECT$n_wells, sprintf("flags not 720 (%d)", nrow(flg)))

# ---- canonical within_regime_dose_rank (manifest ONLY; minimal 2-col join) + retention (flags) ----
rk <- unique(man[, .(well_id, within_regime_dose_rank)])
assert_or_stop(nrow(rk) == EXPECT$n_wells, "manifest well_id not 720-unique")
land <- merge(met, rk, by = "well_id", all.x = TRUE)
land <- merge(land, unique(flg[, .(well_id, retention, flag_low_retention)]), by = "well_id", all.x = TRUE)
assert_or_stop(nrow(land) == EXPECT$n_wells * length(feat), sprintf("landscape row count != 5040 (%d)", nrow(land)))

# ---- HARD RULE 1: dose axis = eligible_for_dose_axis == TRUE ALONE (never !is.na(dose_uM)) ----
axis <- land[eligible_for_dose_axis == TRUE]
assert_or_stop(axis[is.na(within_regime_dose_rank), .N] == 0, "an eligible-axis well has NA within_regime_dose_rank")

landscape <- land[, .(blind_compound_id, blind_condition_id, plate_id, well_id, dose_uM, solvent_regime,
                      within_regime_dose_rank, eligible_for_dose_axis, is_combination, feature, n_cells_well,
                      median, mean, sd, mad, iqr, q05, q25, q75, q95, cv, logit_sd, retention, flag_low_retention)]
# well_id tie-break makes row order an explicit determinant (525 NA-rank display rows tie without it).
setorder(landscape, blind_compound_id, feature, solvent_regime, plate_id, within_regime_dose_rank, well_id)

# ---- display-only median-across-plates ----
plate_med <- axis[, .(n_plates = uniqueN(plate_id), platemed_median = median(median), platemed_mean = median(mean),
                      platemed_retention = median(retention)),
                  by = .(blind_compound_id, feature, solvent_regime, within_regime_dose_rank, dose_uM)]
setorder(plate_med, blind_compound_id, feature, solvent_regime, within_regime_dose_rank)
fscale <- axis[, .(scale = mad(median, na.rm = TRUE)), by = feature]; fscale[!is.finite(scale) | scale == 0, scale := 1]

# ---- within-regime adjacent diffs/slopes (co-key on solvent_regime + within_regime_dose_rank) ----
setorder(axis, blind_compound_id, feature, plate_id, solvent_regime, within_regime_dose_rank)
axis[, sr := solvent_regime]   # alias out of the by-collapse so from/to regime survive the j-scope
adj <- axis[, {
  o <- order(within_regime_dose_rank); k <- length(o)
  if (k < 2) .SD[0] else { i <- o[-k]; j <- o[-1]
    .(from_rank = within_regime_dose_rank[i], to_rank = within_regime_dose_rank[j],
      from_dose = dose_uM[i], to_dose = dose_uM[j], from_regime = sr[i], to_regime = sr[j],
      diff_median = median[j] - median[i], diff_mean = mean[j] - mean[i],
      slope_median = (median[j]-median[i])/(log10(dose_uM[j])-log10(dose_uM[i])),
      slope_mean   = (mean[j]-mean[i])/(log10(dose_uM[j])-log10(dose_uM[i])),
      low_ret_either = flag_low_retention[i] | flag_low_retention[j]) }
}, by = .(blind_compound_id, feature, plate_id, solvent_regime)]
# NA tripwire: from/to regime must be non-NA. (The from_regime==to_regime part is a structural restatement of the
# by= partition key — they are the same group value by construction; real cross-regime safety IS the partition.)
assert_or_stop(adj[, all(!is.na(from_regime) & !is.na(to_regime) & from_regime == to_regime)],
               "an adjacent interval has an NA solvent regime")
adj <- merge(adj, fscale, by = "feature")
adj[, sign_median := fifelse(abs(diff_median) < DEADBAND_EPS * scale, 0L, as.integer(sign(diff_median)))]
adj[, scale := NULL]; setorder(adj, blind_compound_id, feature, solvent_regime, plate_id, from_rank)

# ---- shape per (compound, feature, solvent_regime) on the plate-median series ----
pm <- merge(plate_med, fscale, by = "feature")
pm[, dstep := platemed_median - shift(platemed_median), by = .(blind_compound_id, feature, solvent_regime)]
pm[, sgn := fifelse(is.na(dstep), NA_integer_, fifelse(abs(dstep) < DEADBAND_EPS * scale, 0L, as.integer(sign(dstep))))]
shape <- pm[, { s <- sgn[!is.na(sgn)]; nd <- length(s); nz <- s[s != 0]
  nsc <- if (length(nz) >= 2) sum(nz[-1] != nz[-length(nz)]) else 0L
  lab <- if (uniqueN(within_regime_dose_rank) < 3) "insufficient_doses" else if (all(s == 0)) "plateau"
         else if (nsc == 0) "monotonic" else if (nsc == 1 && nd == 2) "reversal"
         else if (nsc == 1 && nd >= 3) "biphasic" else "multi_transition"
  .(n_doses = uniqueN(within_regime_dose_rank), n_diffs = nd, n_sign_changes = nsc, n_plateau_steps = sum(s == 0), shape = lab)
}, by = .(blind_compound_id, feature, solvent_regime)]
disc <- adj[low_ret_either == FALSE, .(signs = list(unique(sign_median[sign_median != 0]))),
            by = .(blind_compound_id, feature, solvent_regime, from_rank)]
disc[, discordant := sapply(signs, function(v) length(v) >= 2)]
disc_n <- disc[, .(n_plate_discordant_intervals = sum(discordant)), by = .(blind_compound_id, feature, solvent_regime)]
shape <- merge(shape, disc_n, by = c("blind_compound_id","feature","solvent_regime"), all.x = TRUE)
shape[is.na(n_plate_discordant_intervals), n_plate_discordant_intervals := 0L]
setorder(shape, blind_compound_id, feature, solvent_regime)

# ---- gates + leak guard (assert_public_clean on every output) ----
g <- list(); addg <- function(c, p, d="") g[[length(g)+1]] <<- data.table(check=c, pass=isTRUE(p), detail=d)
addg("landscape_5040", nrow(landscape) == EXPECT$n_wells * length(feat), sprintf("%d", nrow(landscape)))
addg("no_NA_rank_eligible", axis[is.na(within_regime_dose_rank), .N] == 0, "")
# meaningful invariant (rank-ordered doses must strictly increase): guards slope-sign integrity + dose/rank corruption
addg("adjacency_dose_increasing", adj[, all(to_dose > from_dose)], "")
# VALUE-membership (not a count bound): every within-regime rank must be a member of its regime grid. Catches a
# wrong-rank join (e.g. global dose_rank reaching 7,8,9 in SolventRegime_02's 1:6) that a count bound would miss.
rank_in_grid <- axis[, all(within_regime_dose_rank %in% PUBLIC_REGIME_GRID[[.BY$solvent_regime]]), by = solvent_regime]$V1
addg("ranks_within_grid", all(rank_in_grid), "")
allowed_shapes <- c("insufficient_doses","plateau","monotonic","reversal","biphasic","multi_transition")
addg("shape_labels_valid", shape[!(shape %in% allowed_shapes), .N] == 0, "")
addg("anonymous_plate_ids", all(grepl("^Plate_[0-9]{2}$", land$plate_id)), "")
addg("anonymous_solvent_regimes", all(grepl("^SolventRegime_[0-9]{2}$", land$solvent_regime)), "")
gdt <- rbindlist(g)
for (o in list(landscape, plate_med, adj, shape)) assert_public_clean(o, context = "phase-4 output")

cat("\n-- shape composition --\n"); print(shape[, .N, by = shape][order(-N)])
cat("\n-- adjacent intervals:", nrow(adj), "| plate-discordant:", shape[, sum(n_plate_discordant_intervals)],
    "| eligible-axis wells:", uniqueN(axis$well_id), "--\n")
cat("\n-- gates --\n"); print(gdt)

fails <- gdt[pass == FALSE]
if (nrow(fails)) { log_line(SCRIPT, sprintf("FAIL: %d gates", nrow(fails)))
  stop(sprintf("PHASE 5 (landscape) FAILED:\n%s", paste(sprintf("  - %s [%s]", fails$check, fails$detail), collapse="\n")), call.=FALSE) }
safe_fwrite(landscape, file.path(OUT, "04_categorical_dose_landscape.csv"))   # fail-closed: writes only after all gates pass
safe_fwrite(plate_med, file.path(OUT, "04_dose_plate_median.csv"))
safe_fwrite(adj,       file.path(OUT, "04_adjacent_interval_slopes.csv"))
safe_fwrite(shape,     file.path(OUT, "04_shape_annotations.csv"))
log_line(SCRIPT, sprintf("landscape %d | adj %d | shapes %d | firewall+leak-guard clean | wrote 4 outputs",
                         nrow(landscape), nrow(adj), nrow(shape)))
cat("\n== PHASE 5 (landscape, re-keyed) PASSED ==\n")

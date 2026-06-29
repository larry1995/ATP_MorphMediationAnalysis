#!/usr/bin/env Rscript
# 05_nominate_transitions.R — BLINDED ANALYSIS (Phase 6): rank within-regime adjacent intervals by the 4 locked
# criteria and nominate local 3-dose transition windows. Re-keyed to the frozen public contract. FIREWALL:
# sources ONLY _common_public.R; reads ONLY public results/blinded/* artifacts. Descriptive/EXPLORATORY
# nominations (df-5 is not a calibrated test; no FWER/FDR -> see Phase 12). Methodology unchanged from the
# audited pre-refactor version; only the contract wiring differs — baseline/retention PROVENANCE is re-sourced
# from 03_well_survival_flags.csv (the slimmed 04 landscape no longer carries it), plus assert_public_clean +
# safe_fwrite. The prespecified PRIMARY STABLE_EPS=1.0 yields 3 nominations.
#
# std_change(plate) = |diff_mean| / base_sd(feature,plate); base_sd = per-(feature,plate) MEDIAN of the
# matched-baseline condition's per-well across-cell sd (baseline DERIVED from matched_baseline_condition_id).
# Nominate on the plate-MEDIAN of std_change over >=2 non-low-retention plates. Boundaries are enforced
# solely by anonymous solvent_regime partition.
#
# Inputs : 04_adjacent_interval_slopes.csv, 04_categorical_dose_landscape.csv, 03_well_level_metrics.csv,
#          03_well_survival_flags.csv (provenance source under the frozen contract).
# Output : results/blinded/05_transition_nominations.csv (one row per evaluated interval; nominated flag + window).

source("/opt/GitHub/ATP_MorphMediationAnalysis/scripts/blinded/_common_public.R")
SCRIPT <- "05_nominate_transitions"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")

adj  <- fread(file.path(OUT, "04_adjacent_interval_slopes.csv"))
land <- fread(file.path(OUT, "04_categorical_dose_landscape.csv"))
met  <- fread(PUB_METRICS); flg <- fread(PUB_FLAGS)
assert_or_stop(nrow(adj) == 3507, sprintf("adjacency input row count %d != 3507", nrow(adj)))
assert_or_stop(nrow(land) == EXPECT$n_wells * 7L, sprintf("landscape input row count %d != 5040", nrow(land)))
assert_or_stop(nrow(met)  == EXPECT$n_wells * 7L, sprintf("metrics input row count %d != 5040", nrow(met)))
assert_or_stop(nrow(flg)  == EXPECT$n_wells, sprintf("flags input row count %d != 720", nrow(flg)))

# ---- eligible axis: per-well axis from the (slimmed) 04 landscape + provenance from the flags, joined by well_id.
#      reference/retention cols are constant across a well's 7 features, so the well-level unique() is lossless. ----
axis_well <- unique(land[eligible_for_dose_axis == TRUE,
  .(well_id, blind_compound_id, solvent_regime, plate_id, within_regime_dose_rank, dose_uM)])
prov_well <- flg[eligible_for_dose_axis == TRUE,
  .(well_id, matched_baseline_condition_id, retention,
    baseline_reference_n_wells, baseline_reference_is_singleton, baseline_reference_method,
    baseline_reference_plate, retention_reference_n_wells, retention_reference_is_singleton)]
elig <- merge(axis_well, prov_well, by = "well_id")
assert_or_stop(nrow(elig) == 642L, sprintf("eligible well count %d != 642", nrow(elig)))
n_intervals_eval <- nrow(unique(adj[, .(blind_compound_id, feature, solvent_regime, from_rank)]))
n_series_eval    <- nrow(unique(adj[, .(blind_compound_id, feature, solvent_regime)]))

# ---- base_sd: per (regime, feature, plate) from the DERIVED baseline condition's own wells ----
baseline_ids <- unique(elig$matched_baseline_condition_id)
reg2base <- unique(elig[, .(solvent_regime, matched_baseline_condition_id)])
assert_or_stop(nrow(reg2base) == uniqueN(reg2base$solvent_regime), "regime->baseline map is not 1:1")
base_sd <- met[blind_condition_id %in% baseline_ids,
               .(base_sd = median(sd, na.rm = TRUE)),
               by = .(matched_baseline_condition_id = blind_condition_id, feature, plate_id)]
assert_or_stop(base_sd[!is.finite(base_sd) | base_sd <= 0, .N] == 0, "a baseline across-cell SD is <=0 / non-finite")
base_by_regime <- merge(reg2base, base_sd, by = "matched_baseline_condition_id", allow.cartesian = TRUE)

# ---- per interval-plate std_change + interval-doses retention ----
a <- merge(adj, base_by_regime[, .(solvent_regime, feature, plate_id, base_sd)],
           by = c("solvent_regime","feature","plate_id"), all.x = TRUE)
assert_or_stop(!anyNA(a$base_sd), "an adjacency row has no base_sd")
a[, std_change_plate := abs(diff_mean) / base_sd]
rr <- unique(elig[, .(blind_compound_id, solvent_regime, plate_id, within_regime_dose_rank, retention,
                      baseline_reference_n_wells, baseline_reference_is_singleton,
                      baseline_reference_method, baseline_reference_plate,
                      retention_reference_n_wells, retention_reference_is_singleton)])
a <- merge(a, rr[, .(blind_compound_id, solvent_regime, plate_id, from_rank = within_regime_dose_rank,
                     ret_from = retention, baseline_reference_n_wells,
                     baseline_reference_is_singleton, baseline_reference_method,
                     baseline_reference_plate, retention_reference_n_wells,
                     retention_reference_is_singleton)],
           by = c("blind_compound_id","solvent_regime","plate_id","from_rank"), all.x = TRUE)
a <- merge(a, rr[, .(blind_compound_id, solvent_regime, plate_id, to_rank = within_regime_dose_rank, ret_to = retention)],
           by = c("blind_compound_id","solvent_regime","plate_id","to_rank"), all.x = TRUE)
a[, `:=`(ret_min_plate = pmin(ret_from, ret_to), surv = !low_ret_either)]

# ---- collapse plates -> per interval ----
iv <- a[, {
  ss <- std_change_plate[surv]; nz <- sign_median[surv][sign_median[surv] != 0]
  .(platemed_std = if (sum(surv) >= 2) median(ss) else NA_real_,
    concordant   = if (length(nz) >= CONCORD_MIN_PLATES) uniqueN(nz) == 1 else NA,
    n_plates_concordance_used = length(nz),
    min_retention = if (any(surv)) min(ret_min_plate[surv], na.rm = TRUE) else NA_real_,
    baseline_reference_n_wells = if (any(surv)) min(baseline_reference_n_wells[surv], na.rm = TRUE) else NA_integer_,
    baseline_reference_is_singleton = if (any(surv)) any(baseline_reference_is_singleton[surv]) else NA,
    baseline_reference_method = if (any(surv)) baseline_reference_method[which.max(surv)][1] else NA_character_,
    baseline_reference_plate = paste(sort(unique(baseline_reference_plate[surv])), collapse = ";"),
    retention_reference_n_wells = if (any(surv)) min(retention_reference_n_wells[surv], na.rm = TRUE) else NA_integer_,
    retention_reference_is_singleton = if (any(surv)) any(retention_reference_is_singleton[surv]) else NA)
  }, by = .(blind_compound_id, feature, solvent_regime, from_rank, to_rank, from_dose, to_dose)]

# ---- separation = prominence vs available same-regime STABLE flanks ----
setorder(iv, blind_compound_id, feature, solvent_regime, from_rank)
iv[, prev_std := shift(platemed_std,  1), by = .(blind_compound_id, feature, solvent_regime)]
iv[, next_std := shift(platemed_std, -1), by = .(blind_compound_id, feature, solvent_regime)]
# Fail-closed separation: flank EXISTENCE (an adjacent interval ROW, via shifted from_rank) is tracked separately from
# flank VALUE validity, so an existing-but-unmeasured flank (platemed_std NA from <2 surviving plates) FAILS stability
# rather than being mistaken for an absent boundary flank. A flank is OK iff it does not exist OR is finite & <= STABLE_EPS.
iv[, prev_rank := shift(from_rank,  1), by = .(blind_compound_id, feature, solvent_regime)]
iv[, next_rank := shift(from_rank, -1), by = .(blind_compound_id, feature, solvent_regime)]
iv[, prev_exists := !is.na(prev_rank)]; iv[, next_exists := !is.na(next_rank)]
iv[, n_flanks := prev_exists + next_exists]
iv[, max_flank := pmax(prev_std, next_std, na.rm = TRUE)]; iv[!is.finite(max_flank), max_flank := NA_real_]
iv[, prev_ok := (!prev_exists) | (!is.na(prev_std) & prev_std <= STABLE_EPS)]
iv[, next_ok := (!next_exists) | (!is.na(next_std) & next_std <= STABLE_EPS)]
iv[, flanks_stable := prev_ok & next_ok]
iv[, prominence := platemed_std - max_flank]
iv[, separated := fifelse(n_flanks == 0, NA, flanks_stable & (prominence >= SEP_MIN))]

# ---- four locked gates (fail-closed on NA) + nomination ----
iv[, `:=`(passed_effect    = !is.na(platemed_std) & platemed_std >= EFFECT_FLOOR,
          passed_concord   = !is.na(concordant) & concordant,
          passed_retention = !is.na(min_retention) & min_retention >= RETENTION_MIN,
          passed_sep       = !is.na(separated) & separated)]
iv[, nominated := passed_effect & passed_concord & passed_retention & passed_sep]
iv[, R := max(to_rank), by = .(blind_compound_id, feature, solvent_regime)]
iv[nominated == TRUE, nom_rank := frank(-platemed_std, ties.method = "first"),
   by = .(blind_compound_id, feature, solvent_regime)]

# ---- local 3-dose window (lower-flank preferred; first-rank -> {1,2,3}); validate members against eligible axis ----
iv[, c("win_lo","win_mid","win_hi") := NA_integer_]
iv[nominated == TRUE, `:=`(win_lo  = fifelse(from_rank == 1L, 1L, from_rank - 1L),
                           win_mid = fifelse(from_rank == 1L, 2L, from_rank),
                           win_hi  = fifelse(from_rank == 1L, 3L, from_rank + 1L))]
iv[nominated == TRUE & win_hi > R, win_hi := R]
r2d <- unique(elig[, .(blind_compound_id, solvent_regime, within_regime_dose_rank, dose_uM)])
getdose <- function(cmp, reg, rk) r2d[blind_compound_id == cmp & solvent_regime == reg & within_regime_dose_rank == rk, dose_uM][1]
iv[, c("win_dose_lo","win_dose_mid","win_dose_hi","window_size") := NA_real_]
iv[nominated == TRUE, `:=`(
  win_dose_lo  = mapply(getdose, blind_compound_id, solvent_regime, win_lo),
  win_dose_mid = mapply(getdose, blind_compound_id, solvent_regime, win_mid),
  win_dose_hi  = mapply(getdose, blind_compound_id, solvent_regime, win_hi))]
# window_size = count of DISTINCT ranks that map to a real dose (not a raw non-NA-dose count): a clamped degenerate
# window like {1,2,2} collapses to 2 distinct ranks and is rejected by the gate, rather than falsely reporting 3.
iv[nominated == TRUE, window_size := mapply(function(rl,rm,rh,dl,dm,dh) length(unique(c(rl,rm,rh)[!is.na(c(dl,dm,dh))])),
                                            win_lo, win_mid, win_hi, win_dose_lo, win_dose_mid, win_dose_hi)]
iv[, why := sprintf("std=%.2f conc=%s ret=%.2f prom=%s", platemed_std,
                    ifelse(is.na(concordant), "NA", as.character(concordant)),
                    min_retention, ifelse(is.na(prominence), "NA", sprintf("%.2f", prominence)))]

out <- iv[, .(blind_compound_id, feature, solvent_regime, from_rank, to_rank, from_dose, to_dose,
              platemed_std, n_plates_concordance_used, concordant, min_retention, prominence, flanks_stable,
              passed_effect, passed_concord, passed_retention, passed_sep, nominated, nom_rank,
              baseline_reference_n_wells, baseline_reference_is_singleton, baseline_reference_method,
              baseline_reference_plate, retention_reference_n_wells, retention_reference_is_singleton,
              win_lo, win_mid, win_hi, win_dose_lo, win_dose_mid, win_dose_hi, window_size, why)]
setorder(out, blind_compound_id, feature, solvent_regime, from_rank)

# ---- gates ----
g <- list(); addg <- function(c, p, d="") g[[length(g)+1]] <<- data.table(check=c, pass=isTRUE(p), detail=d)
addg("intervals_collapsed", nrow(iv) == n_intervals_eval, sprintf("%d", nrow(iv)))
addg("nominated_have_window", out[nominated == TRUE & (is.na(window_size) | window_size < 3), .N] == 0,
     sprintf("%d short-window noms", out[nominated==TRUE & (is.na(window_size)|window_size<3), .N]))
addg("window_ranks_increasing", out[nominated == TRUE & !(win_lo < win_mid & win_mid < win_hi), .N] == 0, "")
addg("nominated_all_criteria_nonNA", out[nominated == TRUE & (is.na(platemed_std) | is.na(concordant) | is.na(min_retention)), .N] == 0, "")
addg("fail_closed_sep", iv[is.na(separated) & passed_sep == TRUE, .N] == 0, "")
addg("anonymous_solvent_regimes", all(grepl("^SolventRegime_[0-9]{2}$", out$solvent_regime)), "")
gdt <- rbindlist(g)

# ---- leak guard: validate the ;-joined Plate_NN id set by token, then scan everything except the two
#      safe-by-construction diagnostic columns (baseline_reference_plate = joined Plate_NN; why = numeric free-text). ----
brp_tokens <- unique(unlist(strsplit(out$baseline_reference_plate, ";"))); brp_tokens <- brp_tokens[nzchar(brp_tokens)]
assert_or_stop(all(grepl("^Plate_[0-9]+$", brp_tokens)), "baseline_reference_plate carries a non-Plate token")
# 'why' is excluded from the vocab scan (free-text), so enforce its exact numeric/enum format directly — a name-derived
# value interpolated anywhere in the string breaks this and trips before any write.
assert_or_stop(all(grepl("^std=(NA|-?[0-9.]+) conc=(TRUE|FALSE|NA) ret=(NA|-?[0-9.]+) prom=(NA|-?[0-9.]+)$", out$why)),
               "why free-text carries unexpected (non-numeric/non-enum) content")
assert_public_clean(out[, !c("baseline_reference_plate","why")], context = "phase-5 output")

cat("\n-- evaluated:", n_intervals_eval, "intervals /", n_series_eval, "series (no FWER/FDR; see Phase 12) --\n")
cat("-- nominated:", out[nominated == TRUE, .N], "intervals across",
    out[nominated == TRUE, uniqueN(paste(blind_compound_id, feature, solvent_regime))], "series --\n")
cat("\n-- nomination criterion pass rates --\n")
print(out[, .(effect = mean(passed_effect), concord = mean(passed_concord, na.rm=TRUE),
              retention = mean(passed_retention), separation = mean(passed_sep), nominated = mean(nominated))])
cat("\n-- gates --\n"); print(gdt)

fails <- gdt[pass == FALSE]
if (nrow(fails)) { log_line(SCRIPT, sprintf("FAIL: %d gates", nrow(fails)))
  stop(sprintf("PHASE 6 FAILED:\n%s", paste(sprintf("  - %s [%s]", fails$check, fails$detail), collapse="\n")), call.=FALSE) }
safe_fwrite(out, file.path(OUT, "05_transition_nominations.csv"))   # fail-closed
log_line(SCRIPT, sprintf("evaluated %d intervals / %d series | nominated %d | firewall+leak-guard clean | wrote 05_transition_nominations.csv",
                         n_intervals_eval, n_series_eval, out[nominated==TRUE, .N]))
cat("\n== PHASE 6 (transitions, re-keyed) PASSED ==\n")

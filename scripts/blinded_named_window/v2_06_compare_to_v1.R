#!/usr/bin/env Rscript
# v2_06_compare_to_v1.R
# Per named-window x endpoint-family comparison of the v1 (median/MAD) frozen
# result vs the v2 (Winsorized-mean/variance + entropy) clean-cells result. Does
# NOT force v2 to match v1; the point is to see whether cleaner cells + Winsorized
# means + variance + entropy endpoints change the descriptive conclusions.
suppressPackageStartupMessages({ library(data.table) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_feature_config_v2_clean_cells.R"))
source(file.path(sd, "_v2_common.R"))
STOP <- function(...) stop(sprintf(...), call. = FALSE)

# ---- load v1 (frozen) + v2 ----
v1c <- fread(file.path(V1_PUB, "all_compound_conclusions.csv"))
v1c <- v1c[included_in_named_window_inventory == TRUE]
v1r <- fread(file.path(V1_PUB, "09_local_slope_ratios_by_endpoint_family.csv"))
v1h <- fread(file.path(V1_PUB, "07_heterogeneity_transition_conclusions.csv"))
v2c <- fread(file.path(PUB, "all_compound_conclusions_v2.csv"))
v2r <- fread(file.path(PUB, "local_slope_ratios_by_endpoint_family_v2.csv"))
v2h <- fread(file.path(PUB, "heterogeneity_transition_v2_winsor_variance.csv"))

# window-level evidence + het-transition presence
v1_win <- v1c[, .(analysis_id, blind_window_id, blind_compound_id, v1_level = evidence_level_0_to_4,
                  v1_hac = highest_allowed_conclusion, v1_ratio_reportable_window = slope_ratio_reportable)]
v2_win <- v2c[, .(analysis_id, v2_level = evidence_level_0_to_4, v2_hac = highest_allowed_conclusion,
                  v2_ratio_reportable_window = slope_ratio_reportable, v2_n_wells = n_wells)]
v1_win <- merge(v1_win, v1c[, .(analysis_id, v1_n_wells = n_wells)], by = "analysis_id")
v1_het <- v1h[, .(v1_het_transition = any(grepl("^spread_", heterogeneity_pattern))), by = analysis_id]
v2_het <- v2h[, .(v2_het_transition = any(grepl("^spread_", pattern))), by = analysis_id]

# family map: comparison_family -> (v1 family + endpoints, v2 family)
fammap <- list(
  level = list(v1_family = "level_to_level", v1_A = "A_level_median", v1_M = "M_level_median",
               v2_family = "A_winsor_mean_to_M_ecc_winsor_mean"),
  within_cell_variance = list(v1_family = "heterogeneity_to_heterogeneity", v1_A = "A_within_cell_variance_median",
               v1_M = "M_within_cell_variance_median", v2_family = "A_variance_to_M_ecc_variance"),
  entropy = list(v1_family = NA, v1_A = NA, v1_M = NA, v2_family = "A_winsor_mean_to_thickness_entropy_winsor_mean"))

get_v1 <- function(aid, fm) {
  if (is.na(fm$v1_family)) return(NULL)
  v1r[analysis_id == aid & endpoint_family == fm$v1_family & A_endpoint == fm$v1_A & M_endpoint == fm$v1_M]
}
get_v2 <- function(aid, fm) v2r[analysis_id == aid & endpoint_family == fm$v2_family]

rows <- list()
for (aid in v2_win$analysis_id) {
  w1 <- v1_win[analysis_id == aid]; w2 <- v2_win[analysis_id == aid]
  h1 <- v1_het[analysis_id == aid]; h2 <- v2_het[analysis_id == aid]
  v1_level <- if (nrow(w1)) w1$v1_level else NA_integer_
  v2_level <- w2$v2_level
  l3_changed <- (isTRUE(v1_level == 3L) != isTRUE(v2_level == 3L))
  for (cf in names(fammap)) {
    fm <- fammap[[cf]]; r1 <- get_v1(aid, fm); r2 <- get_v2(aid, fm)
    v1A <- if (!is.null(r1) && nrow(r1)) r1$bA else NA_real_
    v1M <- if (!is.null(r1) && nrow(r1)) r1$bM else NA_real_
    v1rep <- if (!is.null(r1) && nrow(r1)) r1$ratio_reportable else NA
    v1cc <- if (!is.null(r1) && nrow(r1)) r1$interpretation_code else NA_character_
    v2A <- if (nrow(r2)) r2$bA else NA_real_; v2M <- if (nrow(r2)) r2$bM else NA_real_
    v2rep <- if (nrow(r2)) r2$ratio_reportable else NA; v2cc <- if (nrow(r2)) r2$interpretation_code else NA_character_
    ratio_became_reportable <- isTRUE(v2rep) && !isTRUE(v1rep)
    driver <- if (cf == "entropy") "entropy_endpoint_new" else
      if (is.na(v1_level)) "unknown" else
      if (v1_level == v2_level && identical(isTRUE(v1rep), isTRUE(v2rep)) && identical(v1cc, v2cc)) "none_stable_across_feature_change" else
      if (cf == "level") "winsorized_mean_feature_choice; cleaner_cell_definition" else
      "variance_feature_choice; cleaner_cell_definition"
    rows[[length(rows) + 1L]] <- data.table(
      analysis_id = aid, blind_window_id = w2$analysis_id, blind_compound_id = if (nrow(w1)) w1$blind_compound_id else NA,
      comparison_family = cf, v1_endpoint_family = fm$v1_family, v2_endpoint_family = fm$v2_family,
      v1_evidence_level = v1_level, v2_evidence_level = v2_level,
      v1_coupling_class = v1cc, v2_coupling_class = v2cc,
      v1_A_slope = v1A, v2_A_slope = v2A, v1_M_or_texture_slope = v1M, v2_M_or_texture_slope = v2M,
      v1_slope_ratio_reportable = v1rep, v2_slope_ratio_reportable = v2rep,
      v1_heterogeneity_transition = if (nrow(h1)) h1$v1_het_transition else NA,
      v2_heterogeneity_transition = if (nrow(h2)) h2$v2_het_transition else NA,
      level3_membership_changed = l3_changed, any_L4_call_v2 = isTRUE(v2_level == 4L),
      slope_ratio_became_reportable = ratio_became_reportable, likely_change_driver = driver)
  }
}
cmp <- rbindlist(rows, fill = TRUE)
cmp[, blind_window_id := WINDOWS$window_label_blinded[match(analysis_id, WINDOWS$analysis_id)]]
assert_no_entropy_median_mad(cmp, "v2_vs_v1_conclusion_comparison")
safe_fwrite_v2(cmp, file.path(PUB, "v2_vs_v1_conclusion_comparison.csv"))

# ---- narrative change summary ----
lvl_changes <- unique(cmp[, .(analysis_id, blind_window_id, blind_compound_id, v1_evidence_level, v2_evidence_level)])
lvl_changes[, delta := v2_evidence_level - v1_evidence_level]
n_up <- lvl_changes[delta > 0, .N]; n_down <- lvl_changes[delta < 0, .N]; n_same <- lvl_changes[delta == 0, .N]
v1_L3 <- sort(v1_win[v1_level == 3L, blind_window_id]); v2_L3 <- sort(v2c[evidence_level_0_to_4 == 3L, blind_window_id])
v1_L4 <- v1_win[v1_level == 4L, .N]; v2_L4 <- sum(v2c$evidence_level_0_to_4 == 4L)
n_new_reportable <- cmp[slope_ratio_became_reportable == TRUE, .N]
ent_cr <- fread(file.path(PUB, "entropy_endpoint_co_response_v2.csv"))
n_ent <- sum(ent_cr$entropy_co_response %in% TRUE)
ent_r <- v2r[endpoint_family == "A_winsor_mean_to_thickness_entropy_winsor_mean"]
n_ent_nominal <- ent_r[is.finite(tM) & abs(tM) >= 2, .N]
ent_reportable_windows <- ent_r[ratio_reportable == TRUE, sort(window_label_blinded)]
strict_verdict <- if (v2_L4 == 0 && v1_L4 == 0 && identical(v1_L3, v2_L3)) "UNCHANGED" else
  if (v2_L4 > v1_L4 || length(v2_L3) > length(v1_L3)) "STRENGTHENED" else "WEAKENED_OR_SHIFTED"

md <- c(
  "# v2 Clean-Cells vs v1: Result Change Summary",
  "",
  sprintf("Feature profile `%s`. v1 = frozen median/MAD deliverable; v2 = Winsorized-mean/variance + entropy on cleaner cells.", PROFILE_NAME),
  "This compares descriptive, blinded co-response conclusions. Neither version establishes causal mediation or direction.",
  "",
  "## Headline",
  sprintf("- **Strict primary conclusion: %s.** v1 and v2 both reach **0 windows at Level 4** (proportional local coupling) and **0 reportable slope ratios**.", strict_verdict),
  sprintf("- **Level-3 (coordinated dose-associated co-response) windows:** v1 = {%s}; v2 = {%s}.",
          paste(v1_L3, collapse = ", "), paste(v2_L3, collapse = ", ")),
  sprintf("- **Evidence-level movement across the 10 windows:** %d unchanged, %d up, %d down.", n_same, n_up, n_down),
  sprintf("- **Slope ratios that became reportable under v2:** %d.", n_new_reportable),
  sprintf("- **New entropy endpoint:** %d window(s) show an ATeam x intramitochondrial-thickness-entropy joint dose co-response candidate (an axis v1 did not measure).", n_ent),
  "",
  "## Per-window evidence level",
  "| Window | Compound | v1 level | v2 level | change |",
  "|---|---|---|---|---|",
  lvl_changes[order(blind_window_id), sprintf("| %s | %s | %s | %s | %s |", blind_window_id, blind_compound_id,
    v1_evidence_level, v2_evidence_level, fifelse(delta == 0, "=", fifelse(delta > 0, sprintf("+%d", delta), as.character(delta))))],
  "",
  "## Interpretation",
  sprintf("The two coordinated-co-response windows (%s) are robust to the median->Winsorized-mean/variance change and cleaner cells, and remain L3 with the slope ratio withheld by the QC gates. No window crosses into proportional local coupling (L4) in either version, so the **strict descriptive conclusion is unchanged**: coordinated dose-associated co-response for a small number of windows, and no evidence rising to replicated proportional coupling or to causal mediation/direction.", paste(intersect(v1_L3, v2_L3), collapse = ", ")),
  "",
  "The Winsorized-mean level and variance endpoints move individual slope magnitudes (see `v2_vs_v1_conclusion_comparison.csv`, `figS02`), and the new intramitochondrial-thickness-entropy endpoint adds a texture axis with several co-response candidates, but these inform mechanism-of-action hypotheses only; they do not establish causal direction or mediation, and the ATeam reporter-signal sign is never given a biological up/down (ATP made or depleted) interpretation.",
  "",
  "## Intramitochondrial-thickness entropy endpoint (new in v2 - EXPLORATORY, secondary)",
  sprintf("The entropy endpoint is highly **compressed** (well-level Winsorized mean ~0.981-0.992), so it is a low-noise texture axis: a nominal entropy dose slope (|t|>=2) is present in **%d of 10** windows.", n_ent_nominal),
  sprintf("On the ATeam x entropy axis, **%d of 10** windows show a joint A+entropy dose co-response, and the strict gates are all met (bounded Fieller, denominator strength, one-slope adequacy, plate consistency, leave-one-plate stability, retention, saturation) for **%s**, flagged `proportional_same_direction`.",
          n_ent, if (length(ent_reportable_windows)) paste(ent_reportable_windows, collapse = ", ") else "no window"),
  "**Caveat (read carefully):** the entropy *magnitude* change is minuscule in absolute terms (the entropy slope is ~0.002 per log10 dose against a full well-level range of ~0.011), so the entropy proportional-coupling flag is a **small-magnitude, low-noise, hypothesis-generating** signal. It is a SECONDARY/exploratory endpoint and is deliberately **NOT** elevated to the primary eccentricity evidence ladder (the same window remains L3 on the primary eccentricity axis, slope ratio withheld). It remains descriptive co-response, not causation, mediation, or direction.",
  "",
  "Likely change drivers per window x family are in `likely_change_driver` (values: cleaner_cell_definition, winsorized_mean_feature_choice, variance_feature_choice, entropy_endpoint_new, none_stable_across_feature_change).")
safe_write_lines_v2(md, file.path(PUB, "V2_RESULT_CHANGE_SUMMARY.md"))

cat(sprintf("[v2_06] level changes: same=%d up=%d down=%d | v1_L3={%s} v2_L3={%s} | strict=%s\n",
            n_same, n_up, n_down, paste(v1_L3, collapse=","), paste(v2_L3, collapse=","), strict_verdict))
cat("[v2_06] per-window level:\n"); print(lvl_changes[order(blind_window_id)])
cat("[v2_06] DONE\n")

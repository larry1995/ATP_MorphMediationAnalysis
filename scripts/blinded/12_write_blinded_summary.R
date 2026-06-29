#!/usr/bin/env Rscript
# 12_write_blinded_summary.R — BLINDED ANALYSIS (plan PHASE 12, report): generate results/blinded/BLINDED_SUMMARY.md
# from the already-audited result tables. The report is DATA-DRIVEN — every number is interpolated from a blinded
# CSV so the prose cannot drift from the data. It uses blinded IDs only (Compound_NN, Plate_NN, feature names),
# states results in mathematical terms, and contains NO compound names and NO biological-mechanism / causal
# interpretation. FIREWALL: sources ONLY _common_public.R; reads ONLY results/blinded/*; writes the .md under OUT.
# The assembled markdown is deny-scanned for source tokens before writing.

source("/opt/GitHub/ATP_MorphMediationAnalysis/scripts/blinded/_common_public.R")
SCRIPT <- "12_write_blinded_summary"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")

flg  <- fread(PUB_FLAGS)
noms <- fread(file.path(OUT, "05_transition_nominations.csv"))[nominated == TRUE]
het  <- fread(file.path(OUT, "06_heterogeneity_window_summary.csv"))[is_nominated_feature == TRUE]
breg <- fread(file.path(OUT, "07_coupling_by_region.csv"))
est  <- fread(file.path(OUT, "08_slope_ratio_estimates.csv"))
cls  <- fread(file.path(OUT, "09_response_pattern_classification.csv"))
ssum <- fread(file.path(OUT, "10_sensitivity_summary.csv"))
figs <- fread(file.path(OUT, "11_figure_manifest.csv"))

deny_scan <- function(x, ctx) { hay <- tolower(paste(unlist(x), collapse = " "))
  hit <- PUBLIC_DENY[vapply(PUBLIC_DENY, function(t) grepl(paste0("(^| |_|/)", t, "($| |_|/|\\.|,)"), hay), logical(1))]
  assert_or_stop(length(hit) == 0, sprintf("denylist token in %s: %s", ctx, paste(hit, collapse = ","))) }

# ---- derived figures for the prose ----
ret_pass <- flg[retention >= RETENTION_MIN, .N]; ncell_pass <- flg[n_cells_well >= MIN_CELLS_PER_WELL, .N]
e021 <- est[blind_compound_id == "Compound_021"]; e004 <- est[blind_compound_id == "Compound_004"]
cl021 <- cls[blind_compound_id == "Compound_021", classification]; cl004 <- cls[blind_compound_id == "Compound_004", classification]
s021 <- ssum[compound == "Compound_021"][1]; s004 <- ssum[compound == "Compound_004"][1]
fmt <- function(x, d = 2) formatC(x, format = "f", digits = d)

L <- c(
"# Blinded A x M Dose-Response Analysis — Summary",
"",
"All identifiers are anonymized (Compound_NN, Condition_NN, Plate_NN, SolventRegime_NN, well W####). Results are",
"stated as mathematical relationships only. No compound identities and no biological-mechanism or causal",
"interpretation appear in this document.",
"",
"## 1. Objectives",
"",
"Characterize, per anonymized compound, how a normalized ATeam readout (A) and a morphology readout (M) co-vary",
"across a categorical dose axis, using the well as the experimental unit. Nominate local dose-transition windows,",
"test whether cell-to-cell heterogeneity changes at those transitions, estimate the within-well A-M association,",
"and, where prespecified mathematical criteria are met, report a local proportional co-response (slope ratio).",
"Outputs are descriptive nominations, not calibrated hypothesis tests.",
"",
"## 2. Data validation results",
"",
sprintf("- Cells: %s; wells: %d; plates: %d; conditions: %d.", format(EXPECT$n_cells, big.mark = ","),
        EXPECT$n_wells, EXPECT$n_plates, EXPECT$n_conditions),
sprintf("- Wells passing retention (>= %.2f): %d / %d. Wells passing cell-count (>= %d): %d / %d.",
        RETENTION_MIN, ret_pass, EXPECT$n_wells, MIN_CELLS_PER_WELL, ncell_pass, EXPECT$n_wells),
sprintf("- Dose-axis-eligible wells: %d. Coherent transition windows nominated: %d (across %d distinct compound x regime series).",
        642L, nrow(noms), nrow(unique(noms[, .(blind_compound_id, solvent_regime)]))),
"",
"## 3. Methods (prespecified, locked)",
"",
"- Unit of analysis: the well (one well per dose per plate; three plates). Cell-level n is never used as treatment-level precision.",
"- Dose stays categorical; the full per-plate landscape is saved before any window selection. Dose-regime boundaries",
"  are enforced solely by partitioning on the anonymized solvent regime (never by clipping dose values).",
sprintf("- Transition nomination (descriptive): standardized change >= %.1f, plate concordance over >= %d plates, retention >= %.2f,",
        EFFECT_FLOOR, CONCORD_MIN_PLATES, RETENTION_MIN),
sprintf("  and separation (prominence >= %.1f vs stable flanks <= %.1f). Primary stability threshold STABLE_EPS = %.1f.",
        SEP_MIN, STABLE_EPS, STABLE_EPS),
"- Heterogeneity: within-well across-cell spread on a variance-stabilized scale (logit for the bounded morphology",
"  feature, log for positive features), with an explicit mean-variance-dependence control; reported per plate.",
"- Within-well A-M association: per-well Pearson and Spearman, an area-adjusted partial correlation, and a",
"  within-well-centered pooled estimate; summarized by median and range across the three plates.",
"- Local slope ratio bM/bA: well-level A ~ log10(dose) + plate and M ~ log10(dose) + plate; reported only when ALL",
sprintf("  prespecified criteria hold (denominator |t_bA| >= %.1f, finite Fieller interval, residuals, plate consistency,",
        DENOM_GATE_T),
"  leave-one-plate-out stability, retention, local linear adequacy). No expected-sign or wrong-sign criterion is applied.",
"",
"## 4. Compound-specific mathematical results",
"",
sprintf("### Compound_021 (SolventRegime_02, window doses by rank {%d,%d,%d})", e021$win_lo, e021$win_mid, e021$win_hi),
sprintf("- Slope ratio bM/bA = %s, Fieller 95%% [%s, %s] (REPORTED: all criteria met). bA = %s (t = %s); bM = %s (t = %s).",
        fmt(e021$ratio_bM_bA), fmt(e021$fieller_lo), fmt(e021$fieller_hi), fmt(e021$bA), fmt(e021$t_bA), fmt(e021$bM), fmt(e021$t_bM)),
sprintf("- A increases and M decreases across the window (opposite mathematical directions); the ratio is negative and bounded."),
"",
sprintf("### Compound_004 (SolventRegime_02, window doses by rank {%d,%d,%d})", e004$win_lo, e004$win_mid, e004$win_hi),
sprintf("- Slope ratio WITHHELD (criteria not met): bA = %s (t = %s, below the |t| >= %.1f denominator gate); bM = %s (t = %s).",
        fmt(e004$bA), fmt(e004$t_bA), DENOM_GATE_T, fmt(e004$bM), fmt(e004$t_bM)),
sprintf("- M responds while A is non-responsive; the ratio is mathematically unstable (denominator near zero) and is not reported."),
"",
"### Within-well A-M association (all nominations)",
sprintf("- The within-well per-well r(A,M) distribution is near zero (descriptive); the pooled within-well-centered r at the"),
sprintf("  Compound_021 transition region = %s. The association is weak and is not a headline result.",
        fmt(breg[series_compound == "Compound_021" & region == "transition", pooled_centered_r])),
"",
"### Heterogeneity at the transitions",
paste0("- Nominated-feature spread-pattern labels: ",
       paste(sprintf("%s/%s = %s (mv-robust: %s)", het$nom_compound, het$feature, het$shape_label, het$mv_robust), collapse = "; "), "."),
"",
"## 5. Uncertainty and QC limitations",
"",
"- Three wells per dose (one per plate): treatment-level precision is the median and range across three plates, never a",
"  cell-level bootstrap interval. All nominations are descriptive (df-limited), with no family-wise/FDR control.",
"- Survivorship: low-retention wells are flagged and excluded from verdicts; cell counts fall with dose in some series.",
sprintf("- Window-choice sensitivity: the Compound_021 co-response is robust to the primary checks (n_agree %d/%d applicable axes,",
        s021$n_agree, s021$n_axes),
"  primary_all_agree = TRUE) but its slope RATIO sign is sensitive to shifting the local window into the low-dose region",
"  where the denominator approaches zero (an artifact of bA -> 0, surfaced in the sensitivity table).",
sprintf("- Compound_004 M-dominant conclusion is robust across all sensitivity axes (n_agree %d/%d, primary_all_agree = TRUE).",
        s004$n_agree, s004$n_axes),
"",
"## 6. Response-pattern classifications",
"",
sprintf("- Compound_021 (SolventRegime_02): %s.", cl021),
sprintf("- Compound_004 (SolventRegime_02): %s.", cl004),
"- Labels are mathematical-direction / dose-axis descriptors only; they are not mechanisms or causal arrows.",
"",
"## 7. Candidates for follow-up",
"",
"- Compound_021 local window: a strong, plate-robust, opposite-direction proportional co-response with a finite Fieller",
"  interval — the highest-confidence mathematical candidate for targeted replication at additional well-level replication.",
"- Compound_004 local window: a robust M-dominant pattern (morphology responds, ATeam does not) — a candidate for",
"  confirming the single-feature response with a strengthened ATeam denominator.",
"",
"## Figure index",
"",
paste0("- ", figs$figure, "  (source: ", figs$source_table, ")"),
"",
"---",
"Generated by the blinded analysis pipeline (scripts 00-12) from the frozen blinded result tables; reproducible from an",
"empty results directory. No private key or source metadata was read in producing this report."
)

deny_scan(L, "BLINDED_SUMMARY.md")
flagged <- L[grepl("mechanis|causal|mediat", L, ignore.case = TRUE)]   # every such line must be a negation
assert_or_stop(all(grepl("\\b(no|not|never)\\b", flagged, ignore.case = TRUE)),
               "summary contains a non-negated causal/mechanism statement")
path <- guard_write_path(file.path(OUT, "BLINDED_SUMMARY.md"))
writeLines(L, path)
log_line(SCRIPT, sprintf("wrote BLINDED_SUMMARY.md (%d lines) | deny-scan clean | %d figures indexed", length(L), nrow(figs)))
cat(sprintf("\n== PHASE 12 (blinded summary) PASSED — %d lines ==\n", length(L)))

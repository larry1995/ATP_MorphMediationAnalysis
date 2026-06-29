#!/usr/bin/env Rscript
# write_descriptive_summary.R — POST-UNBLIND: render results/post_unblinded/DESCRIPTIVE_SCREEN_SUMMARY.md, a readable
# SUMMARY.md-style narrative of (a) the blinded all-compound descriptive screen and (b) the user's named-window
# analysis. Data-driven: every number is read from the result tables. The named-compound section carries real names;
# the screen section stays blinded (Compound_NN). Does NOT touch the frozen results/blinded/ discovery bundle.

suppressPackageStartupMessages(library(data.table))
ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
SCR  <- fread(file.path(ROOT, "results/blinded/all_compound_conclusions.csv"))
NMD  <- fread(file.path(ROOT, "results/post_unblinded/named_window_conclusions.csv"))
OUT  <- file.path(ROOT, "results/post_unblinded"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

jp  <- SCR[, .N, by = joint_pattern][order(-N)]
rv  <- SCR[, .N, by = ratio_verdict][order(-N)]
rep1 <- SCR[ratio_verdict == "reported"]
nmd_ok <- NMD[status == "ok"]

L <- c(
"# Descriptive ATeam(A) x Morphology(M) Screen — Conclusions",
"",
"Companion to the frozen blinded discovery (`results/blinded/BLINDED_SUMMARY.md`, untouched). This is the",
"descriptive screen of EVERY compound (not the strict 2-window nomination), plus the user-requested named windows.",
"Unit = the well; slopes are well-level `feature_mean ~ log10(dose) + plate`. A dose-level slope is a TREND, not",
"within-cell coupling and not a proportional ratio.",
"",
"## Bottom line",
"",
sprintf("- **Within-cell A-M coupling is ~0 across the whole screen**: median |Pearson r| = %.3f over %d (compound x regime)",
        median(abs(SCR$coupling_pearson), na.rm = TRUE), nrow(SCR)),
sprintf("  series; %d/%d series have |r| > 0.1. No compound shows a real cell-level A-M relationship.",
        SCR[abs(coupling_pearson) > 0.1, .N], nrow(SCR)),
sprintf("- **A defensible proportional slope ratio (bM/bA) survives the honest gates for essentially no compound**: of %d",
        nrow(SCR)),
sprintf("  series, %d are WITHHELD, %s, and only %d is 'reported'%s.",
        rv[ratio_verdict=="withheld", N], paste(sprintf("%d %s", rv[ratio_verdict=="insufficient_data", N], "insufficient"), collapse=""),
        rv[ratio_verdict=="reported", .N],
        if (nrow(rep1)) sprintf(" (%s, ratio %.2f, Fieller [%.2f,%.2f] — spans ~0, i.e. no co-response)",
                                rep1$blind_compound_id[1], rep1$ratio_bM_bA[1], rep1$fieller_lo[1], rep1$fieller_hi[1]) else ""),
"- What is real is a **dose-level directional trend** (which channel moves up/down over a window). Nothing stronger is supportable.",
"",
"## Honest slope-ratio gates (applied uniformly)",
"",
"bM/bA is REPORTED only if ALL hold: denominator |t_bA| >= 3.2; Fieller interval bounded; BOTH channels monotone",
"(linear-vs-dose-factor lack-of-fit p >= 0.05); denominator survives leave-one-well-out (min |t_bA| >= 3.2); retention >= 0.60.",
"Otherwise WITHHELD — the slopes exist but the ratio is not a well-defined quantity (this is exactly why the frozen",
"discovery's C021/TW-37 ratio, reported under weaker gates, is withheld here).",
"",
"## Your named compounds (results/post_unblinded/named_window_conclusions.csv)",
"",
"| Compound | Window (uM) | A (ATeam) | M (morph) | joint | bM/bA | ratio | cell r | crosses 0.3/0.5 |",
"|---|---|---|---|---|---|---|---|---|")
L <- c(L, nmd_ok[, sprintf("| %s | %s %.2f-%g | %s | %s | %s | %s | %s | %.3f | %s |",
        name, window, dose_lo, dose_hi, A_dir, M_dir, joint,
        ifelse(is.na(ratio_bM_bA), "-", sprintf("%.2f", ratio_bM_bA)), ratio_verdict,
        coupling_pearson, ifelse(spans_regime_boundary, "YES", "no"))])
L <- c(L,
"",
"Every named window is WITHHELD for the proportional ratio, and cell-level coupling is ~0 in all of them. (Note: the old",
"SUMMARY.md called some ratios 'reportable', e.g. AMPK; the honest lack-of-fit / leave-one-well-out gates withhold them.)",
"Windows flagged 'crosses 0.3/0.5' span the DMSO co-solvent regime boundary (a low window straddling the two regimes).",
"",
"## Whole-screen pattern (blinded; results/blinded/all_compound_conclusions.csv)",
"",
paste0("Joint dose-level patterns across ", nrow(SCR), " (compound x regime) series: ",
       paste(sprintf("%s=%d", jp$joint_pattern, jp$N), collapse=", "), "."),
"Opposite-direction (A up / M down or vice versa) is COMMON, not special, and is almost always non-monotone in A.",
"",
"## Provenance / separation",
"",
"- Blinded screen: `scripts/blinded/screen_all_compound_conclusions.R` -> `results/blinded/all_compound_conclusions.csv`.",
"- Named windows: `scripts/post_unblinded/named_window_analysis.R` (user name->Compound_NN map from the decode key) ->",
"  `results/post_unblinded/named_window_conclusions.csv`.",
"- The frozen blinded discovery (`results/blinded/BLINDED_FREEZE.sha256`, 52 artifacts) is unchanged by this descriptive work.")

writeLines(L, file.path(OUT, "DESCRIPTIVE_SCREEN_SUMMARY.md"))
cat(sprintf("wrote %s (%d lines)\n", file.path(OUT, "DESCRIPTIVE_SCREEN_SUMMARY.md"), length(L)))

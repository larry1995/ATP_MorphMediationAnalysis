#!/usr/bin/env Rscript
# s07_make_structured_sensitivity_figures.R
#
# Task 7B — SECONDARY, BLINDED structured-sensitivity figures (SVG + PNG, 300 dpi).
# Everything blinded (Window_NNN / Compound_NNN); NO real compound names. Style locked
# in _sens_common.R (theme_sens, save_dual, SENS_LEVEL_COLORS, SENS_GATE_FILL).
#
# These figures are SECONDARY: they only ask whether a STRONGER claim sits near the QC
# threshold under structured relaxation. They DO NOT replace or weaken the strict primary
# result (10 named windows; 2 reach Level 3; 0 reach Level 4 under the frozen strict gate;
# 0 reportable slope ratios). Language is restricted to the allowed vocabulary
# (ATeam reporter signal, morphology, ATeam-morphology co-response, heterogeneity
# transition, proportional local coupling, QC-limited, decoupled A-M response).
#
#   figS01_QC_relaxation_path_heatmap            windows x 5 relaxation levels; tile = highest
#                                                supported conclusion / evidence level; marks
#                                                where Level 4 first appears.
#   figS02_minimum_relaxation_for_Level4_by_window   per-window minimum relaxation for Level 4
#                                                (lollipop); never-reach windows flagged; NW002
#                                                and NW006 flagged near-threshold.
#   figS03_heterogeneity_without_mean_shift_summary  per-window A & M: median (location) response
#                                                vs heterogeneity (spread) response; highlights
#                                                heterogeneity-without-mean-shift cases.
#   figS04_within_cell_heterogeneity_extension   within-cell features' across-cell distribution
#                                                vs dose (per-window); skip-note if insufficient.
#
# Inputs (READ-ONLY, blinded), under results/blinded_named_window_single_cell/sensitivity/:
#   qc_relaxation_levels.csv, sensitivity_labels.csv, relaxation_level_definitions.csv,
#   heterogeneity_transition_flags.csv, within_cell_heterogeneity_extension.csv,
#   within_cell_heterogeneity_by_dose.csv (if present).

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
suppressWarnings(suppressPackageStartupMessages(library(ggrepel)))

# ---- locate repo, source config + locked style -----------------------------
args0    <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)[1]
SDIR <- if (!is.na(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)) else getwd()
ROOT <- normalizePath(file.path(SDIR, "..", "..", ".."), mustWork = TRUE)
Sys.setenv(ATPMM_ROOT = ROOT)
source(file.path(SDIR, "..", "_config.R"))    # PUB, thresholds, WINDOWS, deny_scan_named()
source(file.path(SDIR, "_sens_common.R"))     # theme_sens(), save_dual(), palettes

SENS <- file.path(PUB, "sensitivity")
FIGD <- file.path(SENS, "figures")
dir.create(FIGD, showWarnings = FALSE, recursive = TRUE)

set.seed(SEED)

# ---- shared SECONDARY caption (allowed language only) ----------------------
SECONDARY_CAP <- paste(
  "SECONDARY sensitivity figure: it asks only whether a stronger conclusion sits near the QC threshold.",
  "It does NOT replace or weaken the strict primary result (10 named windows; 2 reach Level 3; 0 reach Level 4",
  "under the frozen strict gate; 0 reportable slope ratios). Descriptive ATeam-morphology co-response only;",
  "no causal or directional claim is made or implied.")

# ---- conclusion ladder -> integer evidence level ---------------------------
# simple_association = Level 2, coordinated_dose_associated_co_response = Level 3,
# proportional_local_coupling = Level 4 (Level 4 appears ONLY under structured relaxation).
CONCL_LEVEL <- c(
  "simple_association"                       = 2L,
  "coordinated_dose_associated_co_response"  = 3L,
  "proportional_local_coupling"              = 4L)
CONCL_SHORT <- c(
  "simple_association"                       = "assoc.",
  "coordinated_dose_associated_co_response"  = "co-resp.",
  "proportional_local_coupling"              = "prop.")

# Okabe-Ito channel colours (colour-blind safe) for A vs M, consistent with the style guide.
A_M_COLORS <- c("ATeam reporter signal" = "#0072B2", "morphology" = "#E69F00")

# convenience: window | compound row label
mk_row_label <- function(w, c) paste0(w, " | ", c)

# ============================================================================
# LOAD INPUTS (blinded) + deny-scan
# ============================================================================
f_rel  <- file.path(SENS, "qc_relaxation_levels.csv")
f_lab  <- file.path(SENS, "sensitivity_labels.csv")
f_def  <- file.path(SENS, "relaxation_level_definitions.csv")
f_het  <- file.path(SENS, "heterogeneity_transition_flags.csv")
f_wext <- file.path(SENS, "within_cell_heterogeneity_extension.csv")
f_wdose<- file.path(SENS, "within_cell_heterogeneity_by_dose.csv")

rel <- fread(f_rel);  deny_scan_named(rel, "qc_relaxation_levels.csv")
lab <- fread(f_lab);  deny_scan_named(lab, "sensitivity_labels.csv")
ldef<- fread(f_def);  deny_scan_named(ldef, "relaxation_level_definitions.csv")
het <- fread(f_het);  deny_scan_named(het, "heterogeneity_transition_flags.csv")
wext<- fread(f_wext); deny_scan_named(wext, "within_cell_heterogeneity_extension.csv")
cat(sprintf("loaded: rel=%d lab=%d ldef=%d het=%d wext=%d rows\n",
            nrow(rel), nrow(lab), nrow(ldef), nrow(het), nrow(wext)))

# canonical window order Window_001..Window_010 (top of heatmap = Window_001)
win_order <- sort(unique(rel$blind_window_id))

# ============================================================================
# FIGURE S01 — QC relaxation path heatmap (windows x relaxation levels)
# ============================================================================
s01 <- copy(rel)
s01[, ev_level := CONCL_LEVEL[highest_allowed_conclusion]]
stopifnot(!anyNA(s01$ev_level))                         # mapping must cover all conclusions
s01[, ev_label    := level_label(ev_level)]             # "Level 2/3/4"
s01[, concl_short := CONCL_SHORT[highest_allowed_conclusion]]
s01[, tile_txt    := paste0("L", ev_level, "\n", concl_short)]
s01[, xlab := factor(paste0(relaxation_level, "\n", relaxation_level_name),
                     levels = paste0(0:4, "\n", c("strict","mild","moderate","large","unsafe")))]
# verdict tag per window (from sensitivity labels)
verdict_tag <- c("no_Level4_even_relaxed" = "no L4",
                 "near_threshold_reasonable" = "near-threshold",
                 "unsafe_only" = "L4 unsafe-only")
labv <- lab[, .(blind_window_id, sensitivity_label,
                minL4 = min_relaxation_level_for_Level4)]
s01 <- merge(s01, labv, by = "blind_window_id", all.x = TRUE)
s01[, ylab := paste0(mk_row_label(blind_window_id, blind_compound_id),
                     "  [", verdict_tag[sensitivity_label], "]")]
# rows: Window_001 at TOP -> reverse factor order
ylab_order <- s01[order(blind_window_id), unique(ylab)]
s01[, ylab := factor(ylab, levels = rev(ylab_order))]
s01[, ev_label := factor(ev_label, levels = paste0("Level ", 0:4))]

# cells where Level 4 FIRST appears (== window's minimum-relaxation-for-L4 level)
firstL4 <- s01[!is.na(minL4) & relaxation_level == minL4]
firstL4[, reach_class := fifelse(minL4 <= 2L,
                                 "Level 4 reachable under reasonable relaxation",
                                 "Level 4 reachable only under extreme relaxation")]
# reach-class colours drawn from SENS_GATE_FILL (reasonable = sensitivity_pass; extreme = extreme_only)
REACH_COLORS <- c("Level 4 reachable under reasonable relaxation" = unname(SENS_GATE_FILL["sensitivity_pass"]),
                  "Level 4 reachable only under extreme relaxation" = unname(SENS_GATE_FILL["extreme_only"]))

pS01 <- ggplot(s01, aes(xlab, ylab)) +
  geom_tile(aes(fill = ev_label), colour = "white", linewidth = 1.1) +
  geom_text(aes(label = tile_txt), size = 3.1, colour = "grey10", lineheight = 0.95,
            position = position_nudge(y = -0.10)) +
  # heavy border on the cell where Level 4 first appears
  geom_tile(data = firstL4, fill = NA, colour = "grey5", linewidth = 1.5) +
  # star marker (lifted to the top of the tile), coloured by reasonable vs extreme reachability
  geom_point(data = firstL4, aes(colour = reach_class), shape = 8, size = 3.8, stroke = 1.4,
             position = position_nudge(y = 0.27)) +
  scale_fill_manual(values = SENS_LEVEL_COLORS, name = "Highest supported\nconclusion (evidence level)",
                    labels = c("Level 2" = "Level 2 - association",
                               "Level 3" = "Level 3 - ATeam-morphology co-response",
                               "Level 4" = "Level 4 - proportional local coupling"),
                    drop = TRUE) +
  scale_colour_manual(values = REACH_COLORS, name = "Level 4 first appears (star)", drop = TRUE) +
  scale_x_discrete(position = "top") +
  guides(fill   = guide_legend(order = 1, override.aes = list(colour = "white")),
         colour = guide_legend(order = 2, override.aes = list(size = 4))) +
  labs(title = "QC relaxation ladder: highest supported conclusion per window",
       subtitle = wrap_txt(paste("Rows = 10 named windows (blind window | blind compound; bracket = Level-4 reachability verdict).",
                                  "Columns = the 5 structured relaxation levels (strict -> unsafe). Tile = highest supported conclusion;",
                                  "a black border + star marks where Level 4 (proportional local coupling) FIRST appears. At the strict",
                                  "(left) column 0 windows reach Level 4 - the authoritative primary result."), 118),
       x = "Structured QC relaxation level", y = NULL,
       caption = wrap_txt(SECONDARY_CAP)) +
  theme_sens() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(size = 10, lineheight = 0.9),
        axis.text.y = element_text(size = 10),
        plot.subtitle = element_text(size = 9.5, colour = "grey30"),
        legend.position = "right")
deny_scan_named(s01[, .(blind_window_id, blind_compound_id, xlab = as.character(xlab),
                        ev_label = as.character(ev_label), tile_txt, ylab = as.character(ylab))],
                "figS01_data")
save_dual(pS01, file.path(FIGD, "figS01_QC_relaxation_path_heatmap"), width = 11.4, height = 7.4)

# ============================================================================
# FIGURE S02 — minimum relaxation level for Level 4, by window (lollipop)
# ============================================================================
NEVER_X <- 5L
s02 <- lab[, .(blind_window_id, blind_compound_id,
               strict_evidence_level, sensitivity_label,
               minL4 = min_relaxation_level_for_Level4,
               minL4_name = min_relaxation_level_name_for_Level4)]
s02[, reaches := !is.na(minL4)]
s02[, x_point := fifelse(reaches, as.numeric(minL4), as.numeric(NEVER_X))]
s02[, near_threshold := sensitivity_label == "near_threshold_reasonable"]
# category -> SENS_GATE_FILL
SENS_CAT <- c(
  "near_threshold_reasonable" = "near-threshold (reachable under reasonable relaxation)",
  "unsafe_only"               = "reachable only under extreme / unsafe relaxation",
  "no_Level4_even_relaxed"    = "no robust proportional local coupling (never reaches Level 4)")
S02_FILL <- c(
  "near-threshold (reachable under reasonable relaxation)"        = unname(SENS_GATE_FILL["sensitivity_pass"]),
  "reachable only under extreme / unsafe relaxation"             = unname(SENS_GATE_FILL["extreme_only"]),
  "no robust proportional local coupling (never reaches Level 4)" = unname(SENS_GATE_FILL["fail"]))
s02[, cat := factor(SENS_CAT[sensitivity_label], levels = names(S02_FILL))]
# row label + ordering: easiest-to-reach (smallest minL4) at top; never-reach at bottom
s02[, rank_key := fifelse(reaches, x_point, 99) ]
s02[, ylab := mk_row_label(blind_window_id, blind_compound_id)]
ord <- s02[order(rank_key, blind_window_id), ylab]
s02[, ylab := factor(ylab, levels = rev(ord))]

x_breaks <- 0:5
x_labels <- c("0\nstrict","1\nmild","2\nmoderate","3\nlarge","4\nunsafe","never")

pS02 <- ggplot(s02, aes(x_point, ylab)) +
  # reasonable | extreme divider, with region labels placed inside the panel top
  geom_vline(xintercept = 2.5, linetype = "22", colour = "grey60", linewidth = 0.6) +
  annotate("text", x = 1.0, y = Inf, label = "reasonable\nrelaxation", vjust = 1.2,
           size = 3.0, colour = "grey40", fontface = "italic", lineheight = 0.9) +
  annotate("text", x = 4.2, y = Inf, label = "extreme / never", vjust = 1.2,
           size = 3.0, colour = "grey40", fontface = "italic") +
  # lollipop sticks: reachable -> solid 0..minL4 ; never -> faint dotted 0..never
  geom_segment(data = s02[reaches == TRUE],  aes(x = 0, xend = x_point, y = ylab, yend = ylab, colour = cat),
               linewidth = 1.3) +
  geom_segment(data = s02[reaches == FALSE], aes(x = 0, xend = NEVER_X, y = ylab, yend = ylab),
               linewidth = 0.7, linetype = "dotted", colour = "grey65") +
  # points: all filled circles (one shared fill legend); never-reach drawn at the "never" tick
  geom_point(aes(fill = cat), shape = 21, size = 6.0, stroke = 0.9, colour = "grey20") +
  # ring + tag on near-threshold windows (Window_002, Window_006)
  geom_point(data = s02[near_threshold == TRUE], aes(x = x_point, y = ylab),
             shape = 21, size = 9.6, fill = NA, colour = "#1B7837", stroke = 1.3) +
  geom_text(data = s02[near_threshold == TRUE], aes(x = x_point, y = ylab, label = "near-threshold"),
            nudge_y = 0.42, size = 3.1, fontface = "bold", colour = "#1B7837") +
  scale_fill_manual(values = S02_FILL, name = "Level-4 reachability", drop = FALSE) +
  scale_colour_manual(values = S02_FILL, name = "Level-4 reachability", drop = FALSE,
                      guide = "none") +
  scale_x_continuous(breaks = x_breaks, labels = x_labels, limits = c(-0.2, 5.4),
                     expand = expansion(mult = c(0.01, 0.02))) +
  labs(title = "Minimum QC relaxation to reach Level 4, by window",
       subtitle = wrap_txt(paste("One row per named window. Stick length = how much structured relaxation is needed before",
                                  "proportional local coupling (Level 4) first becomes supportable; shorter = nearer threshold.",
                                  "Two windows (Window_002, Window_006) are near-threshold (reachable at the moderate level);",
                                  "three are reachable only under the extreme/unsafe level; five never reach Level 4. No window",
                                  "reaches Level 4 at the strict gate."), 118),
       x = "Minimum structured relaxation level for Level 4", y = NULL,
       caption = wrap_txt(SECONDARY_CAP)) +
  theme_sens() +
  theme(axis.text.x = element_text(size = 10, lineheight = 0.9),
        plot.subtitle = element_text(size = 9.5, colour = "grey30"),
        panel.grid.major.y = element_line(colour = "grey92"),
        plot.margin = margin(20, 14, 10, 12),
        legend.position = "right")
deny_scan_named(s02[, .(blind_window_id, blind_compound_id, sensitivity_label,
                        cat = as.character(cat), ylab = as.character(ylab))], "figS02_data")
save_dual(pS02, file.path(FIGD, "figS02_minimum_relaxation_for_Level4_by_window"), width = 11.0, height = 6.6)

# ============================================================================
# FIGURE S03 — heterogeneity-without-mean-shift summary (A & M)
# ============================================================================
# long form: one row per (window, channel); x = |median (location) slope t|,
# y = |strongest heterogeneity (spread) slope t|; flag heterogeneity-without-mean-shift.
mk_chan <- function(dt, ch, med_t, spr_t, flag, dir) {
  data.table(blind_window_id = dt$blind_window_id,
             blind_compound_id = dt$blind_compound_id,
             channel = ch,
             median_t = dt[[med_t]],
             spread_t = dt[[spr_t]],
             het_no_mean_shift = as.logical(dt[[flag]]),
             spread_dir = dt[[dir]])
}
s03 <- rbindlist(list(
  mk_chan(het, "ATeam reporter signal", "A_median_slope_t", "A_spread_strongest_slope_t",
          "heterogeneity_without_mean_shift_A", "A_spread_direction"),
  mk_chan(het, "morphology",            "M_median_slope_t", "M_spread_strongest_slope_t",
          "heterogeneity_without_mean_shift_M", "M_spread_direction")))
s03[, abs_median := abs(median_t)]
s03[, abs_spread := abs(spread_t)]
s03[, flag_lab := fifelse(het_no_mean_shift,
                          "heterogeneity transition without mean shift",
                          "no heterogeneity-without-mean-shift flag")]
s03[, flag_lab := factor(flag_lab, levels = c("heterogeneity transition without mean shift",
                                              "no heterogeneity-without-mean-shift flag"))]
s03[, channel := factor(channel, levels = c("ATeam reporter signal", "morphology"))]
# thresholds: |t| 2 (nominal) and 3.2 (strong = DENOM_GATE_T); region = location weak (<2) & spread present (>=2)
T_NOM <- 2.0; T_STRONG <- DENOM_GATE_T
FLAG_COLORS <- c("heterogeneity transition without mean shift" = "#D55E00",
                 "no heterogeneity-without-mean-shift flag"    = "grey55")

pS03 <- ggplot(s03, aes(abs_median, abs_spread)) +
  annotate("rect", xmin = 0, xmax = T_NOM, ymin = T_NOM, ymax = Inf, fill = "#D55E00", alpha = 0.07) +
  geom_vline(xintercept = T_NOM,    linetype = "22", colour = "grey70", linewidth = 0.5) +
  geom_vline(xintercept = T_STRONG, linetype = "42", colour = "grey55", linewidth = 0.5) +
  geom_hline(yintercept = T_NOM,    linetype = "22", colour = "grey70", linewidth = 0.5) +
  geom_hline(yintercept = T_STRONG, linetype = "42", colour = "grey55", linewidth = 0.5) +
  geom_point(aes(fill = flag_lab, size = het_no_mean_shift), shape = 21, stroke = 0.9, colour = "grey20") +
  ggrepel::geom_text_repel(aes(label = blind_window_id, fontface = ifelse(het_no_mean_shift, "bold", "plain")),
                           size = 3.1, min.segment.length = 0, box.padding = 0.55, max.overlaps = 30,
                           colour = "grey20", seed = SEED) +
  facet_wrap(~ channel, nrow = 1, scales = "free") +
  scale_fill_manual(values = FLAG_COLORS, name = NULL) +
  scale_size_manual(values = c(`TRUE` = 5.0, `FALSE` = 3.4), guide = "none") +
  labs(title = "Heterogeneity transition vs mean (location) shift, by window",
       subtitle = wrap_txt(paste("One point per named window, per channel. x = strength of the per-well median (location) dose trend;",
                                  "y = strength of the strongest cell-to-cell heterogeneity (spread) dose trend (|t|). Dashed lines mark the",
                                  "nominal (|t|=2) and strong (|t|=3.2) thresholds. Shaded upper-left = heterogeneity-without-mean-shift",
                                  "region (weak location trend but present spread trend); highlighted points carry that flag (decoupled A-M",
                                  "response at the location level)."), 120),
       x = "Per-well median (location) dose-trend strength  |t|",
       y = "Cell-to-cell heterogeneity (spread) dose-trend strength  |t|",
       caption = wrap_txt(paste(SECONDARY_CAP,
                                "Heterogeneity transition = a dose-dependent change in cell-to-cell spread/shape, not necessarily a mean change."))) +
  theme_sens() +
  theme(plot.subtitle = element_text(size = 9.5, colour = "grey30"),
        strip.text = element_text(size = 11, face = "bold"),
        legend.position = "top", panel.spacing = unit(1.0, "lines"))
deny_scan_named(s03[, .(blind_window_id, blind_compound_id, channel = as.character(channel),
                        flag_lab = as.character(flag_lab), spread_dir)], "figS03_data")
save_dual(pS03, file.path(FIGD, "figS03_heterogeneity_without_mean_shift_summary"), width = 11.2, height = 6.2)

# ============================================================================
# FIGURE S04 — within-cell heterogeneity extension (across-cell distribution vs dose)
# ============================================================================
# Sufficiency: the by-dose table must exist, be non-empty, carry the needed columns,
# both channels, and >=2 dose levels for >=1 window. Else: write a 1-row skip note + skip.
skip_path <- file.path(SENS, "figS04_skipped_reason.txt")
need_cols <- c("blind_window_id","blind_compound_id","dose_uM","feature","feature_channel",
               "across_cell_median","flag_low_retention")
s04_ok <- FALSE
skip_reason <- NULL
if (!file.exists(f_wdose)) {
  skip_reason <- "within_cell_heterogeneity_by_dose.csv not found; within-cell dose-resolved extension unavailable."
} else {
  wd <- fread(f_wdose); deny_scan_named(wd, "within_cell_heterogeneity_by_dose.csv")
  if (nrow(wd) == 0L) {
    skip_reason <- "within_cell_heterogeneity_by_dose.csv is empty."
  } else if (!all(need_cols %in% names(wd))) {
    skip_reason <- paste0("within_cell_heterogeneity_by_dose.csv missing required columns: ",
                          paste(setdiff(need_cols, names(wd)), collapse = ", "), ".")
  } else {
    wd_mad <- wd[feature %in% c("A_within_cell_MAD","M_within_cell_MAD")]
    chans  <- length(unique(wd_mad$feature_channel))
    n_multi_dose <- wd_mad[, uniqueN(dose_uM), by = .(blind_window_id, feature)][V1 >= 2L, .N]
    if (nrow(wd_mad) == 0L || chans < 2L || n_multi_dose < 1L) {
      skip_reason <- sprintf("within-cell MAD data insufficient (rows=%d, channels=%d, multi-dose series=%d).",
                             nrow(wd_mad), chans, n_multi_dose)
    } else {
      s04_ok <- TRUE
    }
  }
}

if (!s04_ok) {
  note <- data.table(figure = "figS04_within_cell_heterogeneity_extension",
                     status = "skipped",
                     reason = skip_reason)
  deny_scan_named(note, "figS04_skipped_reason")
  fwrite(note, skip_path)
  cat("figS04 SKIPPED:", skip_reason, "-> wrote", skip_path, "\n")
} else {
  # robust MAD feature shown (variance gives concordant trends in the extension table).
  s04 <- copy(wd_mad)
  s04[, channel := fifelse(grepl("^A_", feature), "ATeam reporter signal", "morphology")]
  # fold-change vs each (window, channel) series' lowest-dose median -> A & M comparable on one axis
  s04[, dmin := min(dose_uM), by = .(blind_window_id, channel)]
  refdt <- s04[dose_uM == dmin, .(ref = median(across_cell_median, na.rm = TRUE)),
               by = .(blind_window_id, channel)]
  s04 <- merge(s04, refdt, by = c("blind_window_id","channel"))
  s04 <- s04[is.finite(ref) & ref > 0]
  s04[, fold := across_cell_median / ref]
  # dose-level median line (never pool cells across wells as replicates: median of well summaries)
  s04_line <- s04[, .(fold = median(fold, na.rm = TRUE)),
                  by = .(blind_window_id, blind_compound_id, channel, dose_uM)]
  # QC-limited tag per window (from the within-cell extension table)
  qcw <- unique(wext[, .(blind_window_id, qc_limited = as.logical(qc_limited))])
  qcw <- qcw[, .(qc_limited = any(qc_limited)), by = blind_window_id]
  panel_dt <- unique(s04[, .(blind_window_id, blind_compound_id)])
  panel_dt <- merge(panel_dt, qcw, by = "blind_window_id", all.x = TRUE)
  panel_dt[is.na(qc_limited), qc_limited := FALSE]
  # compact QC-limited marker ("*") so strip labels are not truncated; explained in caption
  panel_dt[, panel := paste0(blind_window_id, " | ", blind_compound_id,
                             fifelse(qc_limited, " *", ""))]
  setorder(panel_dt, blind_window_id)
  panel_dt[, panel := factor(panel, levels = panel)]
  s04      <- merge(s04,      panel_dt[, .(blind_window_id, panel)], by = "blind_window_id")
  s04_line <- merge(s04_line, panel_dt[, .(blind_window_id, panel)], by = "blind_window_id")
  s04[, channel := factor(channel, levels = names(A_M_COLORS))]
  s04_line[, channel := factor(channel, levels = names(A_M_COLORS))]

  pS04 <- ggplot(s04, aes(dose_uM, fold, colour = channel)) +
    geom_hline(yintercept = 1, colour = "grey80", linewidth = 0.5) +
    geom_point(size = 2.2, alpha = 0.75) +
    geom_line(data = s04_line, aes(group = channel), linewidth = SENS_STYLE$line_width) +
    facet_wrap(~ panel, scales = "free", ncol = 5) +
    scale_x_log10() +
    scale_colour_manual(values = A_M_COLORS, name = "Channel") +
    labs(title = "Within-cell heterogeneity extension: intracellular variability vs dose",
         subtitle = wrap_txt(paste("Per window: across-cell median of the within-cell MAD (intracellular spatial variability),",
                                    "as fold-change vs the lowest-dose value, so ATeam reporter signal and morphology are comparable.",
                                    "Points = wells; lines = per-dose medians of well summaries (cells are never pooled as replicates).",
                                    "This descriptive within-cell extension is distinct from the cell-to-cell level interpretation."), 122),
         x = "Dose (uM, log scale)", y = "Within-cell MAD, across-cell median\n(fold-change vs lowest dose)",
         caption = wrap_txt(paste(SECONDARY_CAP,
                                  "* = QC-limited window (minimum well retention below RETENTION_MIN).",
                                  "Within-cell MAD shown; within-cell variance gives concordant trends (within_cell_heterogeneity_extension.csv)."))) +
    theme_sens() +
    theme(plot.subtitle = element_text(size = 9.5, colour = "grey30"),
          strip.text = element_text(size = 9.0),
          legend.position = "top",
          panel.spacing = unit(0.6, "lines"))
  deny_scan_named(s04[, .(blind_window_id, blind_compound_id, channel = as.character(channel),
                          panel = as.character(panel))], "figS04_data")
  save_dual(pS04, file.path(FIGD, "figS04_within_cell_heterogeneity_extension"), width = 13.2, height = 6.6)
  cat("figS04 written (within-cell MAD fold-change vs dose, per window).\n")
}

# ============================================================================
# verify PNG/SVG pairs + report
# ============================================================================
made <- c("figS01_QC_relaxation_path_heatmap",
          "figS02_minimum_relaxation_for_Level4_by_window",
          "figS03_heterogeneity_without_mean_shift_summary")
if (s04_ok) made <- c(made, "figS04_within_cell_heterogeneity_extension")
cat("\n--- output verification ---\n")
ok_all <- TRUE
for (m in made) {
  p_png <- file.path(FIGD, paste0(m, ".png"))
  p_svg <- file.path(FIGD, paste0(m, ".svg"))
  has_png <- file.exists(p_png); has_svg <- file.exists(p_svg)
  ok_all <- ok_all && has_png && has_svg
  cat(sprintf("  %-50s PNG:%s  SVG:%s\n", m, ifelse(has_png,"ok","MISSING"), ifelse(has_svg,"ok","MISSING")))
}
if (!ok_all) stop("one or more figures missing a PNG/SVG pair", call. = FALSE)
cat("\ndeny_scan: PASSED on all plotted tables.\n")
cat("s07: done. figures dir =", FIGD, "\n")

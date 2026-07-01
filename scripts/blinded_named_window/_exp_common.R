# _exp_common.R
# Shared config for the EXPANDED compound/window methods-sensitivity extension.
# Reuses the v2 clean-cells feature profile + fit machinery. Isolated outputs
# under results/blinded_named_window_single_cell_v2_clean_cells/expanded_compound_window_analysis/
# (public, blinded) and .../internal_unblinded_review_package/expanded_compound_window_analysis/
# (gitignored, real-name labels). Never overwrites the strict v2 root outputs or the v1 tree.
#
# Posture unchanged: ATeam = reporter signal (NOT ATP production/depletion); descriptive
# co-response / proportional local coupling only; NO causal mediation or direction.
suppressPackageStartupMessages({ library(data.table) })
.exp_dir <- local({
  a <- commandArgs(FALSE); h <- a[grepl("^--file=", a)]
  if (length(h)) dirname(normalizePath(sub("^--file=", "", h[[length(h)]]), mustWork = TRUE)) else getwd()
})
source(file.path(.exp_dir, "_feature_config_v2_clean_cells.R"))
source(file.path(.exp_dir, "_v2_common.R"))

EXP_OUT      <- file.path(PUB, "expanded_compound_window_analysis")
EXP_FIG      <- file.path(EXP_OUT, "figures")
EXP_INTERNAL <- file.path(INTERNAL_UNBLINDED, "expanded_compound_window_analysis")
EXP_INT_FIG  <- file.path(EXP_INTERNAL, "figures")
for (d in c(EXP_OUT, EXP_FIG, EXP_INTERNAL, EXP_INT_FIG)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ---- consolidated compound set: BLINDED ids ONLY in tracked source ---------------------------
# Real display names are loaded at RUNTIME from the gitignored trusted decode key (KEY_COMPOUNDS,
# defined in _feature_config_v2_clean_cells.R) and are used ONLY for the gitignored internal
# real-name outputs. This public pipeline source therefore carries NO unblinded compound identity
# and NO blind<->real mapping. If the key is absent (e.g. a headless public checkout), real_display
# falls back to the blinded id, so the pipeline degrades to fully blinded rather than failing.
EXP_COMPOUND_IDS <- c("Compound_017","Compound_018","Compound_015","Compound_011","Compound_009","Compound_002","Compound_016")
.exp_decode  <- tryCatch(fread(KEY_COMPOUNDS), error = function(e) NULL)                       # blind_compound_id, real_compound (gitignored)
.exp_display <- tryCatch(fread(file.path(KEYDIR, "expanded_display_names.csv")), error = function(e) NULL)  # blind_compound_id, display_name (gitignored, curated clean labels)
# real_display resolution (vectorized), most-preferred last: blind id -> raw decode-key label -> curated clean display.
.real_of <- function(bid) {
  out <- bid
  if (!is.null(.exp_decode)) { r <- .exp_decode$real_compound[match(bid, .exp_decode$blind_compound_id)]; out <- fifelse(!is.na(r) & nzchar(r), r, out) }
  if (!is.null(.exp_display)) { d <- .exp_display$display_name[match(bid, .exp_display$blind_compound_id)]; out <- fifelse(!is.na(d) & nzchar(d), d, out) }
  out
}
EXP_COMPOUNDS <- data.table(blind_compound_id = EXP_COMPOUND_IDS)
EXP_COMPOUNDS[, real_display := .real_of(blind_compound_id)]                 # real (from key) for INTERNAL only; == blind id if key absent
EXP_COMPOUNDS[, compound_key := blind_compound_id]                          # name-free key (never a real-name-derived token)

# ---- blinded window definitions (single source of truth) ----
# CONSOLIDATED 13-window set (refined spec; blinded ids): Compound_017 full+high(3-10);
# Compound_018 full+low(0.3-1)+high(1.5-10); Compound_015 full+low(0.15-1)+high(1-3);
# Compound_011 full+high(3-10); Compound_009 / Compound_002 / Compound_016 FULL-RANGE ONLY
# (three prior high windows removed to match the refined consolidated set).
EXP_WINDOWS <- rbindlist(list(
  data.table(blind_compound_id="Compound_017", window_type="full", selector="full", dose_min=0.09, dose_max=10),
  data.table(blind_compound_id="Compound_017", window_type="high", selector="range", dose_min=3,    dose_max=10),
  data.table(blind_compound_id="Compound_018", window_type="full", selector="full", dose_min=0.09, dose_max=10),
  data.table(blind_compound_id="Compound_018", window_type="low",  selector="range", dose_min=0.3,  dose_max=1),
  data.table(blind_compound_id="Compound_018", window_type="high", selector="range", dose_min=1.5,  dose_max=10),
  data.table(blind_compound_id="Compound_015", window_type="full", selector="full", dose_min=0.09, dose_max=10),
  data.table(blind_compound_id="Compound_015", window_type="low",  selector="range", dose_min=0.15, dose_max=1),
  data.table(blind_compound_id="Compound_015", window_type="high", selector="range", dose_min=1,    dose_max=3),
  data.table(blind_compound_id="Compound_011", window_type="full", selector="full", dose_min=0.09, dose_max=10),
  data.table(blind_compound_id="Compound_011", window_type="high", selector="range", dose_min=3,    dose_max=10),
  data.table(blind_compound_id="Compound_009", window_type="full", selector="full", dose_min=0.09, dose_max=10),
  data.table(blind_compound_id="Compound_002", window_type="full", selector="full", dose_min=0.09, dose_max=10),
  data.table(blind_compound_id="Compound_016", window_type="full", selector="full", dose_min=0.09, dose_max=10)
), fill = TRUE)
EXP_WINDOWS <- merge(EXP_WINDOWS, EXP_COMPOUNDS, by = "blind_compound_id", sort = FALSE)
EXP_WINDOWS[, window_label := sprintf("%s_%s", blind_compound_id, window_type)]     # BLINDED label (public-safe)
# curated dose-curve panel set (key windows: the 9 windows figS04/figS03 highlight)
dose_panel <- c("Compound_017_full","Compound_017_high","Compound_018_full","Compound_018_high",
                "Compound_015_full","Compound_015_low","Compound_011_full","Compound_011_high","Compound_016_full")
# human-readable dose-selection rule per window (recorded in the manifest as dose_rule)
EXP_WINDOWS[, dose_rule := fifelse(window_type == "full",
  "all available non-DMSO doses for this compound (full range)",
  sprintf("doses in [%g, %g] uM inclusive (%s range)", dose_min, dose_max, window_type))]
EXP_WINDOWS[, `:=`(
  include_in_main_effect_space   = window_type == "full",
  include_in_slope_space         = TRUE,
  include_in_dose_curve_panels   = window_label %in% dose_panel,
  include_in_heterogeneity_panels= window_type == "full",
  include_in_entropy_panels      = window_type == "full",
  include_in_qc_matrix           = TRUE)]
EXP_WINDOWS[, notes := fifelse(blind_compound_id %in% c("Compound_017","Compound_016","Compound_002"),
                               "newly added to consolidated expanded set", "carried from strict named-window set")]
setorder(EXP_WINDOWS, blind_compound_id, dose_min)

# ---- label map: public uses blinded id; internal uses real display ----
disp_public   <- function(bid) bid                                   # blinded
disp_internal <- function(bid) EXP_COMPOUNDS$real_display[match(bid, EXP_COMPOUNDS$blind_compound_id)]

# ---- expanded output write helpers (public = deny-scanned; internal = real names ok) ----
# SCOPED EXCEPTION: the expanded effect-space tables/figures reference the plate-matched DMSO vehicle
# by name in column titles ("..._vs_DMSO"). DMSO is the universal solvent/vehicle present in every
# well - it is NOT one of the 24 blinded compound identities and reveals nothing about them. So the
# expanded public deny-scan allows the single token "dmso" while still blocking ALL real compound
# fragments, plate barcodes (dst*), and the fixed background co-solvent token.
PUBLIC_DENY_EXP <- setdiff(PUBLIC_DENY, "dmso")
deny_scan_exp <- function(x, ctx) {
  assert_no_raw_id_columns(x, ctx)   # same hard raw-identifier column rejection as the strict firewall
  parts <- names(x)
  if (is.data.frame(x)) { chr <- names(x)[vapply(x, function(c) is.character(c) || is.factor(c), logical(1))]
    for (cc in chr) parts <- c(parts, unique(as.character(x[[cc]]))) } else parts <- c(parts, unique(as.character(unlist(x, use.names = FALSE))))
  hay <- tolower(paste(parts, collapse = " "))
  hit <- PUBLIC_DENY_EXP[vapply(PUBLIC_DENY_EXP, function(t) grepl(t, hay, fixed = TRUE), logical(1))]
  if (length(hit)) stop(sprintf("PUBLIC LEAK in %s: %s", ctx, paste(hit, collapse = ", ")), call. = FALSE); invisible(TRUE)
}
exp_fwrite_pub <- function(x, name) { p <- file.path(EXP_OUT, name); assert_write_path_v2(p); deny_scan_exp(x, basename(p))
  dir.create(dirname(p), showWarnings = FALSE, recursive = TRUE); fwrite(x, p) }
exp_write_pub  <- function(lines, name) { p <- file.path(EXP_OUT, name); assert_write_path_v2(p); deny_scan_exp(data.table(line = lines), basename(p))
  dir.create(dirname(p), showWarnings = FALSE, recursive = TRUE); writeLines(lines, p) }
exp_fwrite_int <- function(x, name) { dir.create(EXP_INTERNAL, showWarnings = FALSE, recursive = TRUE); fwrite(x, file.path(EXP_INTERNAL, name)) }

# ---- expanded dose grid ----
EXP_DOSE_GRID <- c(0.09, 0.15, 0.3, 0.5, 1, 1.5, 3, 5, 10)
DENOM_SAFE_ASD <- 0.5   # safe-denominator threshold for effect-space ratio spread (|a_sd|)

# ---- QC relaxation ladder (SHARED single source of truth for exp_05, exp_08, exp_09) ----
# strict = the authoritative primary gate set; mild/moderate/large/unsafe are SENSITIVITY only.
# These thresholds are FROZEN (part of the accepted v2 result - do NOT change).
RELAX <- list(
  strict   = list(ret = 0.60, denomT = 3.2, need = c("one_slope","plate","lopo","fieller","sat"), allow_multi = FALSE),
  mild     = list(ret = 0.50, denomT = 2.5, need = c("one_slope","plate","fieller","sat"),        allow_multi = FALSE),
  moderate = list(ret = 0.40, denomT = 2.0, need = c("fieller","sat"),                             allow_multi = TRUE),
  large    = list(ret = 0.30, denomT = 2.0, need = c("fieller"),                                   allow_multi = TRUE),
  unsafe   = list(ret = 0.00, denomT = 1.5, need = c("fieller"),                                   allow_multi = TRUE))
# score one gate-row (window) to its highest supported evidence level under gate set L. Endpoint-agnostic:
# any gates row with tA,tM,min_retention,one_slope_adequacy,plate_consistency,leave_one_plate_ok,
# fieller_bounded,saturation_qc,multi_regime works (eccentricity, fiber length, thickness entropy).
exp_eval_level <- function(row, L) {
  both <- is.finite(row$tA) && is.finite(row$tM) && abs(row$tA) >= 2 && abs(row$tM) >= 2
  ret_ok <- is.finite(row$min_retention) && row$min_retention >= L$ret
  denom_ok <- is.finite(row$tA) && abs(row$tA) >= L$denomT
  gate_ok <- all(vapply(L$need, function(g) isTRUE(switch(g,
    one_slope = row$one_slope_adequacy, plate = row$plate_consistency, lopo = row$leave_one_plate_ok,
    fieller = row$fieller_bounded, sat = row$saturation_qc)), logical(1)))
  regime_ok <- L$allow_multi || !isTRUE(row$multi_regime)
  if (both && ret_ok && denom_ok && gate_ok && regime_ok) 4L
  else if (both && ret_ok) 3L
  else if ((is.finite(row$tA) && abs(row$tA) >= 2) || (is.finite(row$tM) && abs(row$tM) >= 2)) 1L else 0L
}
build_ladder <- function(gates) rbindlist(lapply(seq_len(nrow(gates)), function(i) {
  row <- gates[i]; vals <- vapply(names(RELAX), function(L) exp_eval_level(row, RELAX[[L]]), integer(1))
  first_L4 <- names(RELAX)[which(vals == 4L)[1]]
  as.data.table(c(list(window_label = row$window_label, blind_compound_id = row$blind_compound_id, window_type = row$window_type),
                  as.list(setNames(vals, names(RELAX))),
                  list(first_level_reaching_L4 = if (length(first_L4) && !is.na(first_L4)) first_L4 else "never")))
}), fill = TRUE)

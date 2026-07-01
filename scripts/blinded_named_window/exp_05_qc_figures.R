#!/usr/bin/env Rscript
# exp_05_qc_figures.R — figS07 QC gate matrix + figS08 QC relaxation ladder.
# Both generated public (blinded) + internal (real names). Also writes the
# machine-readable relaxation-ladder table. No causal / ATP-production wording.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
a0 <- commandArgs(FALSE); fa <- grep("^--file=", a0, value = TRUE)[1]
sd <- if (!is.na(fa)) dirname(normalizePath(sub("^--file=", "", fa), mustWork = TRUE)) else getwd()
source(file.path(sd, "_exp_common.R"))
has_repel <- requireNamespace("ggrepel", quietly = TRUE)

gates <- fread(file.path(EXP_OUT, "expanded_window_local_slopes_and_gates.csv"))
BASE <- theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold", size = 13),
  plot.caption = element_text(hjust = 0, size = 8.5, colour = "grey30"), panel.grid.minor = element_blank(),
  strip.background = element_rect(fill = "grey92"), axis.text.x = element_text(angle = 30, hjust = 1, size = 8))
CAP <- "ATeam = reporter signal (a mathematical quantity, never given an ATP up/down interpretation).\nDescriptive co-response only; not causal mediation or direction."

# ---- relaxation ladder (RELAX + exp_eval_level + build_ladder are SHARED from _exp_common.R) ----
ladder <- build_ladder(gates)
exp_fwrite_pub(ladder, "expanded_QC_relaxation_ladder.csv")
# machine-readable relaxation-level DEFINITIONS (single source of truth = RELAX above), so the docs can
# render exactly what each level relaxes without hardcoding it. Blinded/name-free by construction.
relax_def <- rbindlist(lapply(names(RELAX), function(L) { r <- RELAX[[L]]
  data.table(relaxation_level = L, retention_min = r$ret, ateam_denom_abs_t_min = r$denomT,
             required_adequacy_checks = paste(r$need, collapse = "; "), allow_multi_regime = r$allow_multi) }))
exp_fwrite_pub(relax_def, "expanded_QC_relaxation_definitions.csv")

HAC_SHORT <- c("0" = "L0 none", "1" = "L1 single", "2" = "L2 assoc", "3" = "L3 co-response", "4" = "L4 proportional")

make_qc_figs <- function(mode, figdir) {
  dm <- copy(EXP_COMPOUNDS); disp <- function(bid) if (mode == "internal") dm$real_display[match(bid, dm$blind_compound_id)] else bid
  ok <- c(); bad <- c()
  sf <- function(p, name, w = 10, h = 6) tryCatch({
    ggsave(file.path(figdir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
    ggsave(file.path(figdir, paste0(name, ".svg")), p, width = w, height = h, device = svglite::svglite, bg = "white")
    ok <<- c(ok, name) }, error = function(e) bad <<- c(bad, sprintf("%s: %s", name, conditionMessage(e))))

  # ---- figS07 QC gate matrix ----
  tryCatch({
    g <- copy(gates); g[, wlab := sprintf("%s [%s]", disp(blind_compound_id), window_type)]
    mat <- g[, .(wlab,
      `A response` = as.integer(A_response), `M/entropy response` = as.integer(M_response | (is.finite(entropy_tM) & abs(entropy_tM) >= 2)),
      `retention` = as.integer(retention_qc), `denominator strength` = as.integer(denominator_gate),
      `one-slope adequacy` = as.integer(one_slope_adequacy), `single-regime` = as.integer(single_regime),
      `plate consistency` = as.integer(plate_consistency), `Fieller bounded` = as.integer(fieller_bounded),
      `saturation/floor` = as.integer(saturation_qc), `ratio reportable` = as.integer(ratio_reportable),
      `evidence level` = evidence_level)]
    m <- melt(mat, id.vars = "wlab", variable.name = "gate", value.name = "v")
    m[, lab := ifelse(gate == "evidence level", paste0("L", v), ifelse(v > 0, "pass", "fail"))]
    m[, fillv := ifelse(gate == "evidence level", v / 4, v)]
    p <- ggplot(m, aes(gate, wlab, fill = fillv)) + geom_tile(colour = "white") + geom_text(aes(label = lab), size = 2.7) +
      scale_fill_gradient(low = "#fdd", high = "#2c7fb8", guide = "none") +
      labs(title = "figS07 — expanded window QC gate matrix", x = NULL, y = "compound [window]",
           subtitle = "Why a window near the dashed line does/does not qualify as proportional local coupling", caption = CAP) + BASE
    sf(p, "figS07_expanded_window_QC_gate_matrix", 11, 6.5)
  }, error = function(e) bad <<- c(bad, paste("figS07:", conditionMessage(e))))

  # ---- figS08 QC relaxation ladder ----
  tryCatch({
    L <- copy(ladder); L[, wlab := sprintf("%s [%s]", disp(blind_compound_id), window_type)]
    m <- melt(L, id.vars = c("wlab", "first_level_reaching_L4"), measure.vars = names(RELAX), variable.name = "relaxation", value.name = "lvl")
    m[, relaxation := factor(relaxation, levels = names(RELAX))]
    m[, star := (as.character(relaxation) == first_level_reaching_L4)]
    p <- ggplot(m, aes(relaxation, wlab, fill = factor(lvl))) + geom_tile(colour = "white") +
      geom_text(aes(label = HAC_SHORT[as.character(lvl)]), size = 2.5) +
      geom_point(data = m[star == TRUE], shape = 8, size = 3, colour = "black") +
      scale_fill_manual(values = c("0" = "grey90", "1" = "#fee08b", "3" = "#66c2a5", "4" = "#3288bd"), name = "highest conclusion") +
      labs(title = "figS08 — expanded QC relaxation ladder", x = "gate relaxation level (strict = reported)", y = "compound [window]",
           subtitle = paste0("Tile = highest supported conclusion; star = first level reaching Level 4 (proportional coupling).\n",
                             "ROBUSTNESS PROBE: reaching L4 only under moderate/unsafe relaxation means the coupling is NOT\n",
                             "supported at strict QC - it is a sensitivity artifact, not a basis for a stronger claim.\n",
                             "(Level definitions: expanded_QC_relaxation_definitions.csv.)"), caption = CAP) + BASE
    sf(p, "figS08_expanded_QC_relaxation_ladder", 10, 6.5)
  }, error = function(e) bad <<- c(bad, paste("figS08:", conditionMessage(e))))
  list(ok = ok, bad = bad)
}
rp <- make_qc_figs("public", EXP_FIG); ri <- make_qc_figs("internal", EXP_INT_FIG)
cat(sprintf("[exp_05] public OK: %s\n", paste(rp$ok, collapse = ", ")))
if (length(rp$bad)) cat("[exp_05] public FAILED:\n  ", paste(rp$bad, collapse = "\n  "), "\n")
cat(sprintf("[exp_05] internal OK (%d)\n", length(ri$ok)))
cat("[exp_05] relaxation ladder — first level reaching L4 per window:\n")
print(ladder[, .(window_label, window_type, strict, mild, moderate, large, unsafe, first_level_reaching_L4)])
cat("[exp_05] DONE\n")

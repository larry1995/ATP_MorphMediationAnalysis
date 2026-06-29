#!/usr/bin/env Rscript
# 09_classify_response_patterns.R — BLINDED ANALYSIS (plan PHASE 10): classify each coherent local regime
# (the 2 nominated windows) into ONE mathematical response-pattern label, synthesizing the local slope
# analysis (Phase 9) and the within-window adjacent slopes (Phase 5/landscape). Provide the quantitative
# reason for every classification. NO biological mechanism, NO causal arrow — labels are mathematical-direction
# / dose-axis terms only. FIREWALL: sources ONLY _common_public.R; reads ONLY results/blinded/*.
#
# DECISION TREE (plan-reviewed; first match wins). A slope is "responsive" iff |t| >= T_RESP (= DENOM_GATE_T=3.2,
# the prespecified denominator gate, here REPURPOSED symmetrically as a per-feature responsiveness threshold):
#   1. neither responsive                 -> indeterminate
#   2. A responsive only                  -> A-dominant       (responsiveness is checked BEFORE proportionality,
#   3. M responsive only                  -> M-dominant        so a withheld-ratio one-sided window routes here)
#   4. both responsive:
#        a. ratio not reportable (report_ratio==FALSE OR !fieller_bounded) -> multi-regime or nonproportional
#           (NO curve-shape clause: 04_shape_annotations is a WHOLE-AXIS shape over ranks 1-6, not a window shape,
#            so it cannot veto a Phase-9 bounded ratio; proportionality is carried by Phase 9's own machinery.)
#        b. else a magnitude-gated dose-axis OFFSET between the A and M steepest within-window steps
#           (different step rank AND both steps sharp, dominance >= LEAD_MARGIN) -> A-/M-leading on the dose axis
#        c. else concurrent: sign(bA)==sign(bM) -> coordinated same; else -> coordinated opposite mathematical directions
#
# Inputs : 08_slope_ratio_estimates.csv, 04_adjacent_interval_slopes.csv.
# Output : 09_response_pattern_classification.csv (per window: label + the deciding stats + quantitative_reason).

source("/opt/GitHub/ATP_MorphMediationAnalysis/scripts/blinded/_common_public.R")
SCRIPT <- "09_classify_response_patterns"; set.seed(PIPE_SEED)
log_init(SCRIPT); log_line(SCRIPT, "start")

T_RESP     <- DENOM_GATE_T   # 3.2; DENOM_GATE_T repurposed symmetrically as the per-feature responsiveness threshold
LEAD_MARGIN <- 2             # a feature's steepest within-window step must dominate the other step by >= this factor
RESPONSE_LABELS <- c("coordinated, same mathematical direction", "coordinated, opposite mathematical directions",
                     "A-leading on the dose axis", "M-leading on the dose axis", "A-dominant", "M-dominant",
                     "multi-regime or nonproportional", "indeterminate")

est <- fread(file.path(OUT, "08_slope_ratio_estimates.csv"))
adj <- fread(file.path(OUT, "04_adjacent_interval_slopes.csv"))
assert_or_stop(nrow(est) == 2L, sprintf("expected 2 slope-ratio windows, got %d", nrow(est)))

# steepest within-window step per feature: plate-median |slope_median| over the 2 steps (from_rank in {win_lo,win_mid});
# tie -> lower rank (deterministic). dom = top/second (Inf if second==0).
step_info <- function(cmp, reg, wlo, wmid, ft) {
  # exclude low-retention steps, mirroring the survivorship convention in scripts 04 (low_ret_either==FALSE) / 05 (surv)
  aw <- adj[blind_compound_id == cmp & solvent_regime == reg & feature == ft & from_rank %in% c(wlo, wmid) &
            low_ret_either == FALSE, .(abs_slope = median(abs(slope_median))), by = from_rank]
  setorder(aw, -abs_slope, from_rank)
  top <- aw$abs_slope[1]; second <- if (nrow(aw) >= 2) aw$abs_slope[2] else NA_real_
  rank_top <- if (nrow(aw) >= 2 && top == second) min(aw$from_rank) else aw$from_rank[1]
  dom <- if (is.na(second)) NA_real_ else if (second == 0) Inf else top / second
  list(step_rank = rank_top, dom = dom)
}

classify_one <- function(i) {
  e <- est[i]; cmp <- e$blind_compound_id; reg <- e$solvent_regime
  A_resp <- abs(e$t_bA) >= T_RESP; M_resp <- abs(e$t_bM) >= T_RESP
  sA <- sign(e$bA); sM <- sign(e$bM)
  Ai <- step_info(cmp, reg, e$win_lo, e$win_mid, "A_level")
  Mi <- step_info(cmp, reg, e$win_lo, e$win_mid, "M_level")
  offset <- isTRUE(Ai$step_rank != Mi$step_rank) && isTRUE(Ai$dom >= LEAD_MARGIN) && isTRUE(Mi$dom >= LEAD_MARGIN)

  label <- if (!A_resp && !M_resp) "indeterminate"
    else if (A_resp && !M_resp) "A-dominant"
    else if (!A_resp && M_resp) "M-dominant"
    else if (!isTRUE(e$report_ratio) || !isTRUE(e$fieller_bounded)) "multi-regime or nonproportional"
    else if (offset && Ai$step_rank < Mi$step_rank) "A-leading on the dose axis"
    else if (offset && Mi$step_rank < Ai$step_rank) "M-leading on the dose axis"
    else if (sA == sM) "coordinated, same mathematical direction"
    else "coordinated, opposite mathematical directions"

  reason <- sprintf("tbA=%.2f tbM=%.2f report_ratio=%s fieller=%s Astep_rank=%d Mstep_rank=%d signA=%d signM=%d",
                    e$t_bA, e$t_bM, isTRUE(e$report_ratio), isTRUE(e$fieller_bounded),
                    Ai$step_rank, Mi$step_rank, sA, sM)
  data.table(blind_compound_id = cmp, solvent_regime = reg, win_lo = e$win_lo, win_mid = e$win_mid, win_hi = e$win_hi,
             t_bA = e$t_bA, t_bM = e$t_bM, A_responsive = A_resp, M_responsive = M_resp, sign_bA = sA, sign_bM = sM,
             report_ratio = isTRUE(e$report_ratio), fieller_bounded = isTRUE(e$fieller_bounded), ratio_bM_bA = e$ratio_bM_bA,
             A_step_rank = Ai$step_rank, A_step_dominance = Ai$dom, M_step_rank = Mi$step_rank, M_step_dominance = Mi$dom,
             dose_axis_offset = offset, classification = label, quantitative_reason = reason)
}

out <- rbindlist(lapply(seq_len(nrow(est)), classify_one))
setorder(out, blind_compound_id, solvent_regime)

# ---- gates + leak guard ----
g <- list(); addg <- function(c, p, d="") g[[length(g)+1]] <<- data.table(check=c, pass=isTRUE(p), detail=d)
addg("two_windows", nrow(out) == 2L, sprintf("%d", nrow(out)))
addg("labels_valid", out[!(classification %in% RESPONSE_LABELS), .N] == 0L, "")
# ground-truth regression checks (prespecified windows; verified by plan-review)
addg("c004_M_dominant", isTRUE(out[blind_compound_id=="Compound_004", classification] == "M-dominant"), "")
addg("c021_coord_opposite", isTRUE(out[blind_compound_id=="Compound_021", classification] == "coordinated, opposite mathematical directions"), "")
addg("no_causal_columns", !any(grepl("mechanism|causal|because|leads_to", names(out))), "")
gdt <- rbindlist(g)
# the reason free-text is excluded from the vocab scan but enforced to be numeric/enum-only (mirrors 05's `why` guard)
RX <- "^tbA=-?[0-9.]+ tbM=-?[0-9.]+ report_ratio=(TRUE|FALSE) fieller=(TRUE|FALSE) Astep_rank=[0-9]+ Mstep_rank=[0-9]+ signA=-?[01] signM=-?[01]$"
assert_or_stop(all(grepl(RX, out$quantitative_reason)), "quantitative_reason carries unexpected (non-numeric/non-enum) content")
assert_public_clean(out[, !c("quantitative_reason")], allow_vocab = RESPONSE_LABELS, context = "phase-10 classification")

cat("\n-- response-pattern classification --\n")
print(out[, .(blind_compound_id, t_bA = round(t_bA,2), t_bM = round(t_bM,2), report_ratio, classification)])
cat("\n-- gates --\n"); print(gdt)

fails <- gdt[pass == FALSE]
if (nrow(fails)) { log_line(SCRIPT, sprintf("FAIL: %d gates", nrow(fails)))
  stop(sprintf("PHASE 10 FAILED:\n%s", paste(sprintf("  - %s [%s]", fails$check, fails$detail), collapse="\n")), call.=FALSE) }
safe_fwrite(out, file.path(OUT, "09_response_pattern_classification.csv"))   # fail-closed
log_line(SCRIPT, sprintf("classified %d windows | firewall+leak-guard clean | wrote 09_response_pattern_classification.csv", nrow(out)))
cat("\n== PHASE 10 (response-pattern classification) PASSED ==\n")

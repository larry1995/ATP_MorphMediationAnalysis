#!/usr/bin/env Rscript
# 02_mediation_dmso_vs_topdose.R
# !! SUPERSEDED by 04_dose_resolved_coupling.R — REJECTED on review: lmer + (1|well_id) gives
# !! fake precision at 3 wells/condition (SE collapses to cell count). Kept for provenance.
# !! See docs/analysis_plan.md section 0.
# Mixed-effects mediation screen, DMSO_10 vs each drug top dose, BOTH orderings:
#   Model A:  T -> ATP   -> Morph   (ACME = effect of T on Morph carried via ATP)
#   Model B:  T -> Morph  -> ATP    (ACME = effect of T on ATP  carried via Morph)
#
# Design: treatment T is a WELL-level binary {DMSO, drug}. Cells nest in wells
# nest in plates. We therefore fit mediator/outcome as lme4::lmer with a random
# intercept for well_id and plate as a fixed covariate.
#
# For the initial screen, ACME is estimated as the linear product of paths a*b:
#   a = T -> mediator
#   b = mediator -> outcome | T
# This is equivalent to linear mediation without treatment-mediator interaction
# and is much faster than mediation::mediate() on ~60k control cells per contrast.
# Uncertainty is approximated with independent normal draws from the two fixed
# effects. Use this as a screening statistic, not final causal proof.
#
# Mediator & outcome are z-scored within each drug's analysis set so paths/ACME
# are comparable across drugs and metrics.
#
# CAVEATS baked into interpretation (see docs/data_dictionary.md):
#  - cross-sectional snapshot -> direction is ASSUMED, both A & B are estimable;
#  - high-dose wells are survivors -> selection/collider risk on the within-cell path;
#  - hypothesis-generating, not causal proof.

suppressPackageStartupMessages({
  library(data.table); library(lme4); library(parallel)
})

ROOT <- "/opt/GitHub/ATP_MorphMediationAnalysis"
OUT  <- file.path(ROOT, "results")
dt   <- readRDS(file.path(OUT, "analysis_table.rds"))

parse_env_vec <- function(name, default) {
  x <- Sys.getenv(name, unset = paste(default, collapse = ","))
  trimws(strsplit(x, ",", fixed = TRUE)[[1]])
}

DRUGS         <- c("FCCP_Oligo" = 201L, "MIC-100" = 15L, "COH-SR4" = 178L, "Doxazosin" = 34L)
ATP_METRICS   <- parse_env_vec("ATP_METRICS", c("atp_median", "atp_var"))
MORPH_METRICS <- parse_env_vec("MORPH_METRICS", c("morph_var_ecc"))
SIMS          <- as.integer(Sys.getenv("MEDIATION_SIMS", "20000"))

grid <- as.data.table(expand.grid(
  drug      = names(DRUGS),
  atp       = ATP_METRICS,
  morph     = MORPH_METRICS,
  direction = c("ATP_to_Morph", "Morph_to_ATP"),
  stringsAsFactors = FALSE
))

ctrl <- lmerControl(optimizer = "bobyqa",
                    optCtrl = list(maxfun = 2e5),
                    check.conv.singular = .makeCC("ignore", tol = 1e-4))

run_one <- function(i) {
  r <- grid[i]
  out_base <- data.table(drug = r$drug, atp = r$atp, morph = r$morph,
                         direction = r$direction)
  res <- tryCatch({
    d <- dt[cond_idx %in% c(3L, DRUGS[[r$drug]])]
    d[, Tx := factor(fifelse(cond_idx == 3L, "DMSO", "drug"), levels = c("DMSO","drug"))]
    d[, ATP := as.numeric(scale(get(r$atp)))]
    d[, M   := as.numeric(scale(get(r$morph)))]
    d <- d[is.finite(ATP) & is.finite(M)]

    if (r$direction == "ATP_to_Morph") { medv <- "ATP"; outv <- "M" }
    else                               { medv <- "M";   outv <- "ATP" }

    fm_med <- as.formula(sprintf("%s ~ Tx + plate + (1|well_id)", medv))
    fm_out <- as.formula(sprintf("%s ~ %s + Tx + plate + (1|well_id)", outv, medv))
    med.fit <- lmer(fm_med, data = d, REML = TRUE, control = ctrl)
    out.fit <- lmer(fm_out, data = d, REML = TRUE, control = ctrl)

    vc_med <- as.matrix(vcov(med.fit))
    vc_out <- as.matrix(vcov(out.fit))

    a_path <- fixef(med.fit)[["Txdrug"]]      # T -> mediator
    b_path <- fixef(out.fit)[[medv]]          # mediator -> outcome | T
    direct <- fixef(out.fit)[["Txdrug"]]      # T -> outcome | mediator

    a_se <- sqrt(vc_med["Txdrug", "Txdrug"])
    b_se <- sqrt(vc_out[medv, medv])
    direct_se <- sqrt(vc_out["Txdrug", "Txdrug"])

    set.seed(1000 + i)
    a_draw <- rnorm(SIMS, mean = a_path, sd = a_se)
    b_draw <- rnorm(SIMS, mean = b_path, sd = b_se)
    indirect_draw <- a_draw * b_draw
    indirect <- a_path * b_path
    indirect_ci <- as.numeric(quantile(indirect_draw, c(0.025, 0.975), na.rm = TRUE))
    indirect_p <- 2 * min(mean(indirect_draw <= 0), mean(indirect_draw >= 0))
    indirect_p <- max(indirect_p, 1 / SIMS)

    p_norm <- function(est, se) 2 * pnorm(-abs(est / se))
    total_approx <- direct + indirect
    prop_med_approx <- if (isTRUE(abs(total_approx) > .Machine$double.eps)) {
      indirect / total_approx
    } else {
      NA_real_
    }

    cbind(out_base, data.table(
      n_cells = nrow(d),
      n_wells = uniqueN(d$well_id),
      n_control_wells = uniqueN(d[Tx == "DMSO", well_id]),
      n_drug_wells = uniqueN(d[Tx == "drug", well_id]),
      a_path = a_path, a_se = a_se, a_p = p_norm(a_path, a_se),
      b_path = b_path, b_se = b_se, b_p = p_norm(b_path, b_se),
      indirect = indirect, indirect_lo = indirect_ci[1],
      indirect_hi = indirect_ci[2], indirect_p = indirect_p,
      direct = direct, direct_se = direct_se, direct_p = p_norm(direct, direct_se),
      total_approx = total_approx, prop_med_approx = prop_med_approx,
      sims = SIMS, error = NA_character_))
  }, error = function(e) cbind(out_base, data.table(
      n_cells = NA, n_wells = NA, n_control_wells = NA, n_drug_wells = NA,
      a_path = NA, a_se = NA, a_p = NA, b_path = NA, b_se = NA, b_p = NA,
      indirect = NA, indirect_lo = NA, indirect_hi = NA, indirect_p = NA,
      direct = NA, direct_se = NA, direct_p = NA,
      total_approx = NA, prop_med_approx = NA, sims = SIMS,
      error = conditionMessage(e))))
  cat(sprintf("[%2d/%2d] %-11s %-12s %-17s %-12s indirect=%s\n", i, nrow(grid),
              r$drug, r$atp, r$morph, r$direction,
              ifelse(is.na(res$indirect), "ERR",
                     sprintf("%.4f (p=%.3g)", res$indirect, res$indirect_p))))
  res
}

ncores <- as.integer(Sys.getenv("MEDIATION_CORES", "4"))
ncores <- max(1L, min(ncores, detectCores() - 1L))
cat(sprintf("Running %d mediation product-screen fits on %d cores (sims=%d)...\n",
            nrow(grid), ncores, SIMS))
results <- rbindlist(mclapply(seq_len(nrow(grid)), run_one, mc.cores = ncores, mc.preschedule = FALSE))

setorder(results, drug, atp, morph, direction)
fwrite(results, file.path(OUT, "mediation_results_dmso_vs_top.csv"))
cat("\n== wrote results/mediation_results_dmso_vs_top.csv ==\n")
print(results[, .(drug, atp, morph, direction, n_cells,
                  a_path = round(a_path,3), b_path = round(b_path,3),
                  indirect = round(indirect,4),
                  indirect_p = signif(indirect_p,3),
                  prop_med_approx = round(prop_med_approx,3), error)])

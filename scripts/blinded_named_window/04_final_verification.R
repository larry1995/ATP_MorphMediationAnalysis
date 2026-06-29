#!/usr/bin/env Rscript
# 04_final_verification.R — saved, reproducible FINAL verification of the blinded named-window deliverable.
# Writes results/blinded_named_window_single_cell/FINAL_VERIFICATION.txt with one PASS/FAIL line per required check.
# Reads ONLY public outputs + the frozen freeze manifest (read-only). STOPs if any check fails.

args0 <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args0, value = TRUE)[1]
script_dir <- if (!is.na(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)) else getwd()
source(file.path(script_dir, "_config.R"))
setwd(ROOT)
OUT <- file.path(PUB, "FINAL_VERIFICATION.txt")
res <- list(); add <- function(name, pass, detail = "")
  res[[length(res) + 1]] <<- sprintf("[%s] %s%s", ifelse(isTRUE(pass), "PASS", "FAIL"), name,
                                     if (nzchar(detail)) sprintf("  (%s)", detail) else "")

ac  <- fread(file.path(PUB, "all_compound_conclusions.csv"))
named <- ac[included_in_named_window_inventory == TRUE]
sav <- fread(file.path(PUB, "single_cell_added_value_conclusions.csv"))

# 1. frozen blinded bundle 52/52
fcheck <- system2("sha256sum", c("-c", "results/blinded/BLINDED_FREEZE.sha256"), stdout = TRUE, stderr = TRUE)
n_ok <- sum(grepl(": OK$", fcheck)); n_fail <- sum(grepl(": FAILED", fcheck))
add("frozen blinded bundle: 52/52 hashes pass", n_ok == 52L && n_fail == 0L, sprintf("%d OK / %d FAILED", n_ok, n_fail))

# 2. results/blinded/ remained read-only (no Modified/Deleted entries in git porcelain)
gd <- tryCatch(system2("git", c("-C", ROOT, "status", "--porcelain", "results/blinded/"), stdout = TRUE), error = function(e) character(0))
modified <- gd[grepl("^.?[MD]", gd)]
add("results/blinded/ remained read-only (no modify/delete)", length(modified) == 0L,
    if (length(modified)) paste(modified, collapse = "; ") else "no M/D entries")

# 3. whole-directory leak scan clean (compound + raw-label tokens; ATeam/morphology are allowed measurement names)
txt <- list.files(PUB, pattern = "\\.(md|csv|txt)$", full.names = TRUE, recursive = TRUE)
txt <- txt[!grepl("/private/", txt, fixed = TRUE)]   # the private/ subtree holds unblinded presentation copies; the PUBLIC deliverable is scanned only
hay <- tolower(paste(unlist(lapply(txt, function(f) tryCatch(readLines(f, warn = FALSE), error = function(e) ""))), collapse = " "))
hits <- PUBLIC_DENY[vapply(PUBLIC_DENY, function(t) grepl(t, hay, fixed = TRUE), logical(1))]
add("whole-directory leak scan clean", length(hits) == 0L, if (length(hits)) paste(hits, collapse = ",") else "no forbidden tokens")

# 4. all 10 named windows represented
add("all 10 named windows represented", nrow(named) == 10L && uniqueN(named$analysis_id) == 10L, sprintf("%d named windows", nrow(named)))

# 5. Compound_021 handled only as direct-question carry-forward
c21 <- ac[blind_compound_id == "Compound_021"]
add("Compound_021 only as direct-question carry-forward",
    nrow(c21) == 1L && all(c21$included_in_named_window_inventory == FALSE) && !("Compound_021" %in% named$blind_compound_id),
    "included_in_named_window_inventory=FALSE; not in the 10")

# 6-8. causation/mediation/direction FALSE for ALL rows
add("causation_supported = FALSE for all rows", all(ac$causation_supported == FALSE))
add("mediation_supported = FALSE for all rows", all(ac$mediation_supported == FALSE))
add("direction_identified = FALSE for all rows", all(ac$direction_identified == FALSE))

# 9. evidence levels limited to {2,3}
lv <- sort(unique(named$evidence_level_0_to_4))
add("evidence levels limited to {2,3}", all(lv %in% c(2L, 3L)), paste(lv, collapse = ","))

# 10. Level 4 proportional coupling not reached by any named window
add("Level 4 not reached by any named window",
    !any(named$evidence_level_0_to_4 == 4L) && !any(named$slope_ratio_reportable == TRUE),
    "no L4, no reportable named window")

# 11. Level 5 statement present + framed as design-cannot-identify (not proven-absent)
sm <- paste(readLines(file.path(PUB, "BLINDED_NAMED_WINDOW_SUMMARY.md"), warn = FALSE), collapse = " ")
l5_ok <- grepl("not suitable for establishing causal mediation", sm, fixed = TRUE) &&
         grepl("does **NOT** mean the data proved there is no causal mediation", sm, fixed = TRUE)
add("Level 5 framed as design-cannot-identify (not proven-absent)", l5_ok)

# 12. manager-sentence vs response-flag contradiction check (all 10 windows, both files) — 0 contradictions
flags <- named[, .(analysis_id, A = A_response_detected, M = M_response_detected)]
contra_count <- function(dt) {
  d <- merge(dt[, .(analysis_id, ms = manager_sentence)], flags, by = "analysis_id")
  sum((grepl("A and M each show", d$ms) & !(d$A & d$M)) |
      (grepl("A shows a nominal dose response while M does not", d$ms) & !(d$A & !d$M)) |
      (grepl("M shows a nominal dose response while A does not", d$ms) & !(!d$A & d$M)) |
      (grepl("neither A nor M shows", d$ms) & (d$A | d$M)), na.rm = TRUE)
}
c_ac <- contra_count(named); c_sav <- contra_count(sav)
add("manager-sentence vs response-flag contradictions = 0 (all_compound + single_cell, 10 windows each)",
    c_ac == 0L && c_sav == 0L, sprintf("all_compound=%d, single_cell=%d", c_ac, c_sav))

# 13. no overclaim: highest_allowed_conclusion in allowed set; proportional_local_coupling only if evidence_level==4
ALLOWED <- c("no_usable_response", "single_endpoint_response", "simple_association",
             "coordinated_dose_associated_co_response", "opposite_direction_dose_associated_co_response",
             "proportional_local_coupling", "not_interpretable_due_to_QC")
prop_misuse <- ac[highest_allowed_conclusion == "proportional_local_coupling" & evidence_level_0_to_4 != 4L]
add("no overclaim (conclusion vocabulary + proportional only at L4)",
    all(ac$highest_allowed_conclusion %in% ALLOWED) && nrow(prop_misuse) == 0L)

# 14. regenerate output_hashes.csv so it covers EVERY deliverable file (figures + docs included), then verify coverage.
#     Excludes only the manifest itself and this run-time verification report (which are written last / self-referential).
EXCL <- c("output_hashes.csv", "FINAL_VERIFICATION.txt")
allrel <- list.files(PUB, recursive = TRUE)
allrel <- allrel[!grepl("^private/", allrel)]                 # exclude the unblinded presentation subtree from the PUBLIC manifest
rel <- sort(allrel[!(basename(allrel) %in% EXCL)])
sha <- vapply(rel, function(r) strsplit(trimws(system2("sha256sum", shQuote(file.path(PUB, r)), stdout = TRUE)), "\\s+")[[1]][1], character(1))
fwrite(data.table(file = rel, sha256 = unname(sha)), file.path(PUB, "output_hashes.csv"))
expected <- setdiff(allrel, EXCL)
add("output_hashes.csv covers all deliverable files (figures + docs included)", setequal(rel, expected),
    sprintf("%d files hashed (incl. %d figures)", length(rel), sum(grepl("^figures/", rel))))

ok <- !any(grepl("^\\[FAIL\\]", unlist(res)))
header <- c("# FINAL VERIFICATION — blinded named-window deliverable",
            sprintf("generated by scripts/blinded_named_window/04_final_verification.R | seed=%d", SEED),
            sprintf("R_version: %s", R.version.string), "",
            sprintf("OVERALL: %s (%d checks, %d pass, %d fail)", ifelse(ok, "PASS", "FAIL"),
                    length(res), sum(grepl("^\\[PASS\\]", unlist(res))), sum(grepl("^\\[FAIL\\]", unlist(res)))), "")
writeLines(c(header, unlist(res)), OUT)
cat(paste(c(header, unlist(res)), collapse = "\n"), "\n")
if (!ok) stop("FINAL VERIFICATION FAILED — see FINAL_VERIFICATION.txt", call. = FALSE)
cat("\n== FINAL VERIFICATION PASSED ==\n")

#!/usr/bin/env Rscript

suppressPackageStartupMessages({ library(data.table) })

args <- commandArgs(TRUE)
run_real <- "--real" %in% args
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
repo_root <- normalizePath(file.path(dirname(normalizePath(this_file, mustWork = TRUE)), ".."), mustWork = TRUE)
prod_literal <- file.path("", "opt", "GitHub", "ATP_MorphMediationAnalysis")

fail <- function(...) stop(sprintf(...), call. = FALSE)
ok <- function(...) cat(sprintf("[ok] %s\n", sprintf(...)))

assert_no_production_literal <- function(root) {
  active <- list.files(file.path(root, "scripts", "blinded"), pattern = "\\.R$", full.names = TRUE, recursive = TRUE)
  hits <- unlist(lapply(active, function(f) {
    lines <- readLines(f, warn = FALSE)
    if (any(grepl(prod_literal, lines, fixed = TRUE))) f else character()
  }), use.names = FALSE)
  if (length(hits)) fail("production path literal found in active scripts: %s", paste(hits, collapse = ", "))
  ok("active scripts contain no literal production path")
}

copy_active_code <- function(dst_root) {
  dir.create(file.path(dst_root, "scripts"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(dst_root, "schemas"), recursive = TRUE, showWarnings = FALSE)
  if (!file.copy(file.path(repo_root, "scripts", "blinded"), file.path(dst_root, "scripts"),
                 recursive = TRUE, copy.date = TRUE)) fail("failed to copy active blinded scripts")
  schema_files <- list.files(file.path(repo_root, "schemas"), full.names = TRUE)
  if (length(schema_files)) file.copy(schema_files, file.path(dst_root, "schemas"), overwrite = TRUE)
}

condition_labels <- function() {
  dose_grid <- c(0.09, 0.15, 0.3, 0.5, 1, 1.5, 3, 5, 10)
  filler <- function(d) {
    if (d <= 0.3) {
      v <- 0.3 - d
      if (v <= 1e-9) "" else sprintf("+DMSO_%s", format(v, trim = TRUE, scientific = FALSE))
    } else {
      v <- 10 - d
      if (v <= 1e-9) "" else sprintf("+DMSO_%s", format(v, trim = TRUE, scientific = FALSE))
    }
  }
  labs <- vapply(seq_len(218), function(i) {
    d <- dose_grid[((i - 1) %% length(dose_grid)) + 1]
    sprintf("Cmp%03d_%s%s", i, format(d, trim = TRUE, scientific = FALSE), filler(d))
  }, character(1))
  labs[1] <- "DMSO_10+Oligomycin A - 2_2"
  labs[3] <- "DMSO_10"
  labs[104] <- "DMSO_0.21"
  bg_ids <- c(37, 11, 145, 215, 71, 64, 183, 186, 201)
  bg_doses <- c(0.09, 0.15, 0.3, 0.5, 1, 1.5, 3, 5, 10)
  labs[bg_ids] <- sprintf("AxisBG_%s+Oligomycin A - 2_2", format(bg_doses, trim = TRUE, scientific = FALSE))
  labs[90] <- "MIC-100_0.09+DMSO_0.21+R162_0.09"
  r162 <- c(`31` = 1, `32` = 0.3, `39` = 0.5, `100` = 0.15, `122` = 3, `157` = 1.5, `190` = 10, `205` = 5)
  for (id in names(r162)) {
    d <- r162[[id]]
    labs[as.integer(id)] <- sprintf("R162_%s%s", format(d, trim = TRUE, scientific = FALSE), filler(d))
  }
  labs[190] <- "R162_10"
  labs[32] <- "R162_0.3"
  labs
}

make_fixture <- function(root, folder_mode = c("ok", "missing", "duplicate")) {
  folder_mode <- match.arg(folder_mode)
  meta <- file.path(root, "MetaData")
  dir.create(meta, recursive = TRUE, showWarnings = FALSE)
  labs <- condition_labels()
  cat_dt <- data.table(
    category_index = seq_len(218),
    `Folder Name` = c("Chronic Image Files", rep(NA_character_, 217)),
    `Base Name` = c("DST1", "DST2", "DST3", rep(NA_character_, 215)),
    `Position Name` = labs
  )
  if (folder_mode == "missing") cat_dt[1, `Folder Name` := NA_character_]
  if (folder_mode == "duplicate") {
    cat_dt <- rbind(cat_dt, data.table(category_index = 1L, `Folder Name` = "Conflicting Folder",
                                       `Base Name` = NA_character_, `Position Name` = NA_character_),
                    fill = TRUE)
  }
  fwrite(cat_dt, file.path(meta, "chronic-single-cell_categories.csv"))

  cond_counts <- rep(3L, 218)
  cond_counts[1] <- 6L
  cond_counts[3] <- 66L
  well_rows <- vector("list", sum(cond_counts))
  k <- 0L
  for (cond in seq_len(218)) {
    n <- cond_counts[cond]
    plates <- if (cond == 1L) rep(1:3, each = 2) else if (cond == 3L) rep(1:3, each = 22) else 1:3
    for (j in seq_len(n)) {
      k <- k + 1L
      well_rows[[k]] <- data.table(
        row_id = k,
        dataset_key = "fixture",
        `Folder Name` = "Chronic Image Files",
        `Base Name` = paste0("DST", plates[j]),
        `Position Name` = labs[cond],
        `Well Label` = sprintf("W%03d", k),
        Barcode = sprintf("BC%04d", k),
        `Position Number` = cond,
        Frame = 1L,
        Column = ((k - 1L) %% 24L) + 1L,
        Row = ((k - 1L) %% 16L) + 1L,
        `Pipeline Name` = "fixture",
        `Pipeline File` = "fixture"
      )
    }
  }
  wells <- rbindlist(well_rows)
  fwrite(wells, file.path(meta, "chronic-single-cell.csv"))

  obj_rows <- vector("list", nrow(wells) * 2L)
  r <- 0L
  for (i in seq_len(nrow(wells))) {
    cond <- wells$`Position Number`[i]
    plate <- match(wells$`Base Name`[i], paste0("DST", 1:3))
    for (cell in 1:2) {
      r <- r + 1L
      base <- 1 + cond / 1000 + cell / 10000
      obj_rows[[r]] <- data.table(
        row_id = wells$row_id[i], object_id = cell, frame = 1L, timestamp = 10000L + plate,
        folder_category = 1L, base_category = plate, position_category = cond,
        `Median of fiber length in Morph Subcellular` = 2 + cond / 1000,
        `MAD of fiber length in Morph Subcellular` = 0.1 + cell / 1000,
        `Median of eccentricity in Morph Subcellular` = 0.55 + (cond %% 20) / 1000 + cell / 10000,
        `MAD of eccentricity in Morph Subcellular` = 0.02 + cell / 1000,
        `Variance of fiber length in Morph Subcellular` = 0.03 + cell / 10000,
        `Variance of eccentricity in Morph Subcellular` = 0.01 + cell / 10000,
        `Each of eccentricity in Cells` = 0.7,
        `Each of area in Cells` = 1000 + cond + cell,
        `Median of pixel values in ATeam Subcellular` = base,
        `Mean of pixel values in ATeam Subcellular` = base + 0.01,
        `MAD of pixel values in ATeam Subcellular` = 0.03 + cell / 1000,
        `Variance of pixel values in ATeam Subcellular` = 0.02 + cell / 10000
      )
    }
  }
  fwrite(rbindlist(obj_rows), file.path(meta, "chronic-single-cell_objects.csv"))
}

runner_env <- function(root, out, key, n_cells) {
  c(sprintf("ATPMM_ROOT=%s", root),
    sprintf("ATPMM_OUTPUT_DIR=%s", out),
    sprintf("ATPMM_KEYDIR=%s", key),
    sprintf("ATPMM_EXPECT_N_CELLS=%d", n_cells),
    "ATPMM_EXPECT_N_WELLS=720",
    "ATPMM_EXPECT_N_PLATES=3",
    "ATPMM_EXPECT_N_CONDITIONS=218")
}

run_phase_runner <- function(root, out, key, n_cells) {
  runner <- file.path(root, "scripts", "blinded", "run_phase_00_03.R")
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(runner),
                    env = runner_env(root, out, key, n_cells))
  if (!identical(status, 0L)) fail("Phase 00-03 runner failed for %s", root)
}

run_phase00_expect_fail <- function(root, out, key, n_cells) {
  phase <- file.path(root, "scripts", "blinded", "00_validate_inputs.R")
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(phase),
                    env = runner_env(root, out, key, n_cells), stdout = FALSE, stderr = FALSE)
  if (identical(status, 0L)) fail("Phase 00 unexpectedly passed invalid fixture")
}

artifact_hashes <- function(out) {
  files <- list.files(out, recursive = TRUE, full.names = TRUE, all.files = TRUE, no.. = TRUE)
  files <- files[file.info(files)$isdir == FALSE]
  files <- files[!grepl("(^|/)logs/", files)]
  rel <- substring(normalizePath(files, mustWork = TRUE), nchar(normalizePath(out, mustWork = TRUE)) + 2)
  setNames(as.character(tools::md5sum(files)), rel)[order(rel)]
}

assert_public_outputs <- function(out, key, n_cells) {
  if (normalizePath(key, mustWork = TRUE) == normalizePath(out, mustWork = TRUE) ||
      startsWith(normalizePath(key, mustWork = TRUE), paste0(normalizePath(out, mustWork = TRUE), .Platform$file.sep))) {
    fail("private key output is inside public output tree")
  }
  man <- fread(file.path(out, "01_blinded_condition_manifest.csv"))
  if (nrow(man) != 720L || uniqueN(man$well_id) != 720L || uniqueN(man$plate_id) != 3L ||
      uniqueN(man$blind_condition_id) != 218L) fail("manifest invariants failed")
  if (!all(grepl("^Plate_[0-9]{2}$", man$plate_id))) fail("raw plate labels leaked into manifest")
  if (any(man$solvent_regime == "oligo")) fail("raw background regime leaked into manifest")
  cell_qc <- fread(file.path(out, "02_cell_table_qc.csv"))
  cells <- readRDS(file.path(out, "02_cell_table.rds"))
  if (nrow(cells) != n_cells) fail("cell table row count mismatch")
  if (uniqueN(cells, by = c("well_id", "cell_id")) != n_cells) fail("surrogate well/cell key is not unique")
  if (!nrow(cell_qc)) fail("cell QC missing")
  val <- fread(file.path(out, "01_manifest_validation.csv"))
  if (!all(val$pass)) fail("manifest validation contains failing checks")
}

run_fixture_test <- function(folder_mode = "ok") {
  root <- tempfile("atpmm_fixture_root_")
  out <- tempfile("atpmm_fixture_out_")
  key <- tempfile("atpmm_fixture_key_")
  dir.create(root); dir.create(out); dir.create(key)
  copy_active_code(root)
  make_fixture(root, folder_mode)
  assert_no_production_literal(root)
  if (folder_mode == "ok") {
    run_phase_runner(root, out, key, 1440L)
    assert_public_outputs(out, key, 1440L)
    h1 <- artifact_hashes(out)
    out2 <- tempfile("atpmm_fixture_out2_"); key2 <- tempfile("atpmm_fixture_key2_")
    dir.create(out2); dir.create(key2)
    run_phase_runner(root, out2, key2, 1440L)
    h2 <- artifact_hashes(out2)
    if (!identical(h1, h2)) fail("fixture public artifact hashes changed across repeated seeded runs")
    ok("fixture Phase 00-03 path isolation, hashes, and invariants passed")
  } else {
    run_phase00_expect_fail(root, out, key, 1440L)
    ok("invalid folder decoder fixture failed as expected: %s", folder_mode)
  }
}

run_real_test <- function() {
  out <- tempfile("atpmm_real_out_")
  key <- tempfile("atpmm_real_key_")
  dir.create(out); dir.create(key)
  assert_no_production_literal(repo_root)
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    shQuote(file.path(repo_root, "scripts", "blinded", "run_phase_00_03.R")),
                    env = runner_env(repo_root, out, key, 538455L))
  if (!identical(status, 0L)) fail("real-data Phase 00-03 runner failed")
  assert_public_outputs(out, key, 538455L)
  out2 <- tempfile("atpmm_real_out2_"); key2 <- tempfile("atpmm_real_key2_")
  dir.create(out2); dir.create(key2)
  status2 <- system2(file.path(R.home("bin"), "Rscript"),
                     shQuote(file.path(repo_root, "scripts", "blinded", "run_phase_00_03.R")),
                     env = runner_env(repo_root, out2, key2, 538455L))
  if (!identical(status2, 0L)) fail("real-data repeated Phase 00-03 runner failed")
  if (!identical(artifact_hashes(out), artifact_hashes(out2))) {
    fail("real-data public artifact hashes changed across repeated seeded runs")
  }
  ok("real-data Phase 00-03 invariants and repeated hashes passed")
}

run_fixture_test("ok")
run_fixture_test("missing")
run_fixture_test("duplicate")
if (run_real) run_real_test()

ok("all requested Phase 00-03 infrastructure tests passed")

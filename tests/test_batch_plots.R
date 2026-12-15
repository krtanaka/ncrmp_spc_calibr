test_batch_plots <- function() {
  data_script <- normalizePath("script/3_prepare_calibrated_data.R", mustWork = TRUE)
  env <- new.env(parent = globalenv())
  sys.source("script/functions.R", envir = env)
  test_dir <- tempfile("batch-plots-test-")
  dir.create(file.path(test_dir, "script"), recursive = TRUE)
  dir.create(file.path(test_dir, "output", "calibr_df"), recursive = TRUE)
  for (method in c("belt", "tow")) {
    dir.create(file.path(test_dir, "output", paste0("spc_", method, "_abund_MHI_GLMM")))
  }
  writeLines(c(
    "stopifnot(.data_job$var == 'abund', .data_job$region == 'MHI')",
    "if (.data_job$species == 'REFONLY') {",
    "  stopifnot(.data_job$factors$tow$GCF.SOURCE == 'Global',",
    "            .data_job$factors$tow$POS.GCF == 4)",
    "}",
    "if (.data_job$species == 'GOOD1') warning('example warning')",
    "writeLines(.data_job$species, file.path(.data_job$output_root, 'calibr_df', paste0(.data_job$species, '.txt')))"
  ), file.path(test_dir, "script", "3_prepare_calibrated_data.R"))
  belt <- data.frame(
    GROUP = c("GOOD1", "GOOD2", "REFONLY", "MISSING", "ZERO", "CONFLICT", "CONFLICT"),
    METHOD = c(rep("2_BLT", 6), "1_nSPC"),
    PRES.GCF = c(1, 1, 1, 1, 1, 1, 2), POS.GCF = c(1, 2, 1, 1, 0, 1, 1),
    GCF.SOURCE = "Group-specific"
  )
  tow <- data.frame(
    GROUP = c("GOOD1", "GOOD2", "REFONLY", "ZERO", "CONFLICT"),
    METHOD = c("2_TOW", "2_TOW", "1_nSPC", "2_TOW", "2_TOW"),
    PRES.GCF = 1, POS.GCF = c(1, 1, 4, 1, 1),
    GCF.SOURCE = c("Group-specific", "Group-specific", "Global",
                   "Group-specific", "Group-specific")
  )
  for (method in c("belt", "tow")) {
    directory <- file.path(test_dir, "output", paste0("spc_", method, "_abund_MHI_GLMM"))
    write.csv(get(method), file.path(directory, "summary_table.csv"), row.names = FALSE)
    saveRDS(setNames(rep(list(data.frame()), 7),
                     c("GOOD1", "GOOD2", "REFONLY", "MISSING", "ZERO", "CONFLICT", "INVENTORY")),
            file.path(directory, "reeffish_grouped.Rds"))
  }
  old_dir <- getwd()
  on.exit({
    setwd(old_dir)
    unlink(test_dir, recursive = TRUE)
  })
  setwd(test_dir)
  file.create("output/calibr_df/calibr_MISSING_abund_MHI.RData")

  parallel <- env$run_all_species_data("abund", "MHI", 2L)
  sequential <- env$run_all_species_data("abund", "MHI", 1L)
  stopifnot(identical(parallel, sequential),
            identical(parallel$species, c("CONFLICT", "GOOD1", "GOOD2", "INVENTORY",
                                          "MISSING", "REFONLY", "ZERO")),
            identical(parallel$status, c("skipped", "saved", "saved", "skipped",
                                         "skipped", "saved", "skipped")),
            grepl("conflicting factors", parallel$reason[1], fixed = TRUE),
            grepl("example warning", parallel$warnings[2], fixed = TRUE),
            grepl("factor missing", parallel$reason[4], fixed = TRUE),
            parallel$stale_output[5], parallel$tow_source[6] == "Global",
            grepl("invalid", parallel$reason[7], fixed = TRUE))

  bad <- tryCatch(env$run_all_species_data("abund", "MHI", 0L), error = identity)
  stopifnot(inherits(bad, "error"))
  writeLines("stop('worker failed')", "script/3_prepare_calibrated_data.R")
  connections_before <- nrow(showConnections())
  failed <- tryCatch(env$run_all_species_data("abund", "MHI", 2L), error = identity)
  stopifnot(inherits(failed, "error"),
            grepl("worker failed", conditionMessage(failed), fixed = TRUE),
            nrow(showConnections()) == connections_before)

  writeLines(c(
    "run_all_species_data <- function(var, region, workers, output_root) {",
    "  cat(paste(var, region, workers), '\\n', file = 'batch-ran.txt', append = TRUE)",
    "  data.frame(species = 'TEST', status = 'saved', stale_output = FALSE)",
    "}"
  ), "script/functions.R")
  script_lines <- readLines(data_script, warn = FALSE, encoding = "UTF-8")
  writeLines(script_lines, "script/3_prepare_calibrated_data.R", useBytes = TRUE)
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  status <- system2(rscript, "script/3_prepare_calibrated_data.R",
                    stdout = "all-stdout.log", stderr = "all-stderr.log")
  expected <- unlist(lapply(c("abund", "biom"), function(var) {
    paste(var, c("MHI", "SAMOA", "MARIAN", "NWHI", "PRIAs"), "2")
  }))
  stopifnot(status == 0L, identical(trimws(readLines("batch-ran.txt")), expected),
            length(list.files("output", pattern = "^data_preparation_.*\\.csv$")) == 10L)
  cat("GLMM factors, inventories, all regions and parallel cleanup checks passed.\n")
}

test_batch_plots()

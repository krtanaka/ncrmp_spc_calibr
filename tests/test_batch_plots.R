test_batch_plots <- function() {
  data_script <- normalizePath("script/3_prepare_calibrated_data.R", mustWork = TRUE)
  env <- new.env(parent = globalenv())
  sys.source("script/functions.R", envir = env)
  test_dir <- tempfile("batch-plots-test-")
  dir.create(file.path(test_dir, "script"), recursive = TRUE)
  dir.create(file.path(test_dir, "output", "plot"), recursive = TRUE)
  dir.create(file.path(test_dir, "output", "calibr_df"))
  for (method in c("belt", "tow")) {
    dir.create(file.path(test_dir, "output", paste0("spc_", method, "_abund_MHI_GLMM")))
  }
  writeLines(c(
    "stopifnot(.data_job$var == 'abund', .data_job$region == 'MHI')",
    "if (.data_job$species == 'GOOD1') warning('example warning')",
    "writeLines(.data_job$species, file.path('output', 'calibr_df', paste0(.data_job$species, '.txt')))"
  ), file.path(test_dir, "script", "3_prepare_calibrated_data.R"))
  belt <- data.frame(
    GROUP = c("GOOD1", "GOOD2", "MISSING", "ZERO"),
    METHOD = "2_BLT", PRES.GCF = 1, POS.GCF = c(1, 2, 1, 0)
  )
  tow <- data.frame(
    GROUP = c("GOOD1", "GOOD2", "MISSING", "ZERO"),
    METHOD = c("2_TOW", "2_TOW", "1_nSPC", "2_TOW"),
    PRES.GCF = 1, POS.GCF = 1
  )
  for (method in c("belt", "tow")) {
    write.csv(get(method), file.path(test_dir, "output",
              paste0("spc_", method, "_abund_MHI_GLMM"), "summary_table.csv"),
              row.names = FALSE)
  }
  old_dir <- getwd()
  on.exit({
    setwd(old_dir)
    unlink(test_dir, recursive = TRUE)
  })
  setwd(test_dir)

  parallel <- env$run_all_species_data("abund", "MHI", 2L)
  stopifnot(identical(parallel$species, c("GOOD1", "GOOD2", "MISSING", "ZERO")),
            identical(parallel$status, c("saved", "saved", "skipped", "skipped")),
            grepl("example warning", parallel$warnings[1], fixed = TRUE),
            grepl("tow", parallel$reason[3], fixed = TRUE),
            grepl("belt", parallel$reason[4], fixed = TRUE),
            identical(sort(list.files("output/calibr_df")), c("GOOD1.txt", "GOOD2.txt")),
            length(list.files("output/plot")) == 0L)
  sequential <- env$run_all_species_data("abund", "MHI", 1L)
  stopifnot(identical(parallel, sequential))

  bad <- tryCatch(env$run_all_species_data("abund", "MHI", 0L), error = identity)
  stopifnot(inherits(bad, "error"))
  writeLines("stop('worker failed')", "script/3_prepare_calibrated_data.R")
  connections_before <- nrow(showConnections())
  failed <- tryCatch(env$run_all_species_data("abund", "MHI", 2L), error = identity)
  stopifnot(inherits(failed, "error"),
            grepl("worker failed", conditionMessage(failed), fixed = TRUE),
            grepl("Data preparation failed for", conditionMessage(failed), fixed = TRUE),
            nrow(showConnections()) == connections_before)

  writeLines(c(
    "run_all_species_data <- function(var, region, workers) {",
    "  cat(paste(var, region, workers), '\\n', file = 'batch-ran.txt', append = TRUE)",
    "  data.frame(status = 'saved')",
    "}"
  ), "script/functions.R")
  script_lines <- readLines(data_script, warn = FALSE, encoding = "UTF-8")
  script_lines <- sub("^workers <- .*", "workers <- 2L", script_lines)
  writeLines(script_lines, "script/3_prepare_calibrated_data.R", useBytes = TRUE)
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") {
    "Rscript.exe"
  } else {
    "Rscript"
  })
  status <- system2(rscript, "script/3_prepare_calibrated_data.R",
                    stdout = "all-stdout.log", stderr = "all-stderr.log")
  stopifnot(status == 0L,
            identical(trimws(readLines("batch-ran.txt")),
                      paste("abund", c("MHI", "SAMOA", "MARIAN", "NWHI", "PRIAs"), "2")))
  cat("Data generation, all regions, parallel execution and cleanup checks passed.\n")
}

test_batch_plots()

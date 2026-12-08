test_coefficients <- function() {
  source_script <- normalizePath("script/2_coefficients.R", mustWork = TRUE)
  functions_file <- normalizePath("script/functions.R", mustWork = TRUE)
  input <- read.csv("output/spc_belt_abund_MHI_GLM/summary_table.csv")
  input <- input[input$GROUP %in% c("ABAB", "APVI"), ]
  stopifnot(all(c("ABAB", "APVI") %in% input$GROUP))
  no_secondary <- input[input$GROUP == "ABAB" & input$METHOD == "1_nSPC", ]
  no_secondary$GROUP <- "ONLY_REFERENCE"
  input <- rbind(input, no_secondary)

  test_dir <- tempfile("coefficients-test-")
  dir.create(file.path(test_dir, "output", "spc_belt_abund_MHI_GLM"),
             recursive = TRUE)
  dir.create(file.path(test_dir, "output", "plot"))
  dir.create(file.path(test_dir, "script"))
  script_lines <- readLines(source_script, warn = FALSE)
  script_lines <- sub("^species_selection <- .*", "species_selection <- NULL",
                      script_lines)
  script_lines <- sub("^workers <- .*", "workers <- 2L", script_lines)
  script <- file.path(test_dir, "script", "2_coefficients.R")
  writeLines(script_lines, script)
  stopifnot(file.copy(functions_file, file.path(test_dir, "script", "functions.R")))
  write.csv(input, file.path(test_dir, "output", "spc_belt_abund_MHI_GLM",
                             "summary_table.csv"), row.names = FALSE)
  old_dir <- getwd()
  on.exit({
    setwd(old_dir)
    unlink(test_dir, recursive = TRUE)
  })
  setwd(test_dir)

  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") {
    "Rscript.exe"
  } else {
    "Rscript"
  })
  run_script <- function(args = character()) {
    stdout <- "test-stdout.log"
    stderr <- "test-stderr.log"
    status <- system2(rscript, c(shQuote(script), args),
                      stdout = stdout, stderr = stderr)
    list(status = status, output = c(readLines(stdout), readLines(stderr)))
  }
  plots <- function() sort(basename(list.files("output/plot", full.names = TRUE)))

  result <- run_script("all")
  stopifnot(result$status == 0L,
            identical(plots(), c("coef_ABAB.png", "coef_APVI.png")),
            any(grepl("Skipping ONLY_REFERENCE:", result$output, fixed = TRUE)),
            any(grepl("[3/3]", result$output, fixed = TRUE)),
            any(grepl("Processing 3 species with [23] worker\\(s\\)",
                      result$output)))
  parallel_hashes <- tools::md5sum(file.path("output", "plot", plots()))

  unlink(file.path("output", "plot", plots()))
  result <- run_script()
  stopifnot(result$status == 0L, identical(plots(), "coef_APVI.png"))

  result <- run_script(c("all", "APVI"))
  stopifnot(result$status != 0L,
            any(grepl("'all' cannot be combined", result$output, fixed = TRUE)))
  result <- run_script("UNKNOWN")
  stopifnot(result$status != 0L,
            any(grepl("Unknown species: UNKNOWN", result$output, fixed = TRUE)))

  env <- new.env()
  sys.source(script, envir = env)
  selected <- c("ABAB", "APVI", "ONLY_REFERENCE", "APVI")
  result <- env$run_coefficient_plots(selected, env$all_coefficients, workers = 1L)
  stopifnot(identical(result$species, unique(selected)),
            identical(result$status, c("saved", "saved", "skipped")),
            all(file.exists(result$path[result$status == "saved"])),
            identical(tools::md5sum(names(parallel_hashes)), parallel_hashes))

  invalid <- tryCatch(
    env$run_coefficient_plots(selected, env$all_coefficients, workers = 0L),
    error = identity
  )
  stopifnot(inherits(invalid, "error"),
            grepl("workers must be", conditionMessage(invalid), fixed = TRUE))

  broken_coefficients <- env$all_coefficients
  broken_coefficients$gcf.pos <- NULL
  connections_before <- nrow(showConnections())
  failed <- tryCatch(
    env$run_coefficient_plots(selected, broken_coefficients, workers = 2L),
    error = identity
  )
  stopifnot(inherits(failed, "error"),
            nrow(showConnections()) == connections_before)
  cat("Coefficient selection, parallel plotting, progress and cleanup checks passed.\n")
}

test_coefficients()

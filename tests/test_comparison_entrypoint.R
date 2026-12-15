test_comparison_entrypoint <- function() {
  script_path <- normalizePath("script/2_compare_calibration_models.R", winslash = "/")
  test_dir <- tempfile("comparison-entrypoint-test-")
  dir.create(file.path(test_dir, "script"), recursive = TRUE)
  file.copy(script_path, file.path(test_dir, "script", "2_compare_calibration_models.R"))
  writeLines(c(
    "calibration_input_fingerprints <- function(...) c(input = 'fixture')",
    "spc_calibr <- function(...) list(spc_belt = 'belt', spc_tow = 'tow')"
  ), file.path(test_dir, "script", "functions.R"))
  writeLines(c(
    "compare_calibration_models <- function(data, workers, folds, samples, seed) {",
    "  list(selection = data.frame(species = 'TEST', model = 'GLM', reason = data,",
    "       presence = 0, positive = 1, factor_source = 'GLM'),",
    "       scores = data.frame(), fold_diagnostics = character(), seed = seed)",
    "}"
  ), file.path(test_dir, "script", "calibration_model_selection.R"))
  old_dir <- getwd()
  on.exit({
    setwd(old_dir)
    unlink(test_dir, recursive = TRUE)
  })
  setwd(test_dir)
  sys.source("script/2_compare_calibration_models.R", envir = new.env(parent = globalenv()))
  reports <- list.files("output/model_selection", pattern = "\\.csv$")
  stopifnot(length(reports) == 10L)
  result <- readRDS("output/model_selection/model_selection_abund_MHI.rds")
  report <- read.csv("output/model_selection/model_selection_abund_MHI.csv")
  stopifnot(identical(result$fingerprints, c(input = "fixture")),
            identical(result$var, "abund"), identical(result$region, "MHI"),
            identical(result$settings$folds, 5L),
            identical(report$survey, c("belt", "tow")),
            identical(report$reason, c("belt", "tow")))
  cat("Comparison entrypoint writes reports for both metrics and all regions.\n")
}

test_comparison_entrypoint()

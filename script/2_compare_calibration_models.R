# Compare the original Calibr GLM and GLMM before preparing calibrated data.
# Run from the project root. Matching comparison files are replaced.

user_profile <- Sys.getenv("USERPROFILE", unset = "")
if (nzchar(user_profile)) {
  calibr_library <- file.path(user_profile, "R-calibr-fixed")
  if (dir.exists(calibr_library)) .libPaths(c(calibr_library, .libPaths()))
}

library(dplyr)
library(Calibr)
source("script/functions.R", local = TRUE)
source("script/calibration_model_selection.R", local = TRUE)

variables <- c("abund", "biom")
regions <- c("MHI", "SAMOA", "MARIAN", "NWHI", "PRIAs")
workers <- 2L
folds <- 5L
bootstrap_samples <- 5L
seed <- 20261211L

glmm_source <- paste(deparse(body(getFromNamespace("gcf_glmm", "Calibr"))),
                     collapse = " ")
if (grepl('gsub(paste0(":1_",', glmm_source, fixed = TRUE)) {
  stop("Installed Calibr has a GLMM group-name bug; see README for the fix.",
       call. = FALSE)
}

calibr_groups <- NULL
method_filter <- NULL
comparison_dir <- file.path("output", "model_selection")
if (!dir.exists(comparison_dir) && !dir.create(comparison_dir, recursive = TRUE)) {
  stop("Cannot create comparison directory: ", comparison_dir, call. = FALSE)
}

for (var in variables) {
  for (region in regions) {
    message("\nPreparing ", var, " in ", region, ".")
    fingerprints <- calibration_input_fingerprints(var, region)
    prepared <- spc_calibr(var, region, "GLM", prepare_only = TRUE)
    comparisons <- list()
    for (method in c("belt", "tow")) {
      message("\nComparing ", method, " models.")
      comparisons[[method]] <- compare_calibration_models(
        prepared[[paste0("spc_", method)]], workers = workers, folds = folds,
        samples = bootstrap_samples, seed = seed
      )
    }
    if (!identical(fingerprints, calibration_input_fingerprints(var, region))) {
      stop("Calibration inputs changed during comparison; results were not saved.",
           call. = FALSE)
    }
    result <- list(
      version = 1L, var = var, region = region, fingerprints = fingerprints,
      settings = list(workers = workers, folds = folds,
                      bootstrap_samples = bootstrap_samples, seed = seed),
      packages = c(Calibr = as.character(packageVersion("Calibr")),
                   glmmTMB = as.character(packageVersion("glmmTMB")),
                   TMB = as.character(packageVersion("TMB"))),
      comparisons = comparisons
    )
    stem <- paste0("model_selection_", var, "_", region)
    saveRDS(result, file.path(comparison_dir, paste0(stem, ".rds")))
    report <- bind_rows(lapply(names(comparisons), function(method) {
      data <- comparisons[[method]]$selection
      data$survey <- method
      data
    }))
    write.csv(report, file.path(comparison_dir, paste0(stem, ".csv")), row.names = FALSE)
    message("Saved model selection for ", var, " in ", region, ".")
  }
}

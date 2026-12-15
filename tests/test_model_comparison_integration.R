library(dplyr)
profile <- Sys.getenv("USERPROFILE", unset = "")
if (nzchar(profile)) {
  library_path <- file.path(profile, "R-calibr-fixed")
  if (dir.exists(library_path)) .libPaths(c(library_path, .libPaths()))
}
source("script/calibration_model_selection.R")

set.seed(782)
observations <- expand.grid(
  REP = seq_len(12), METHOD = c("nSPC", "BLT"),
  BLOCK = paste0("B", seq_len(12)), GROUP = paste0("SPEC", seq_len(4)),
  stringsAsFactors = FALSE
)
block_effect <- rnorm(12, sd = 0.6)
group_effect <- c(-0.7, -0.2, 0.2, 0.7)
method_effect <- c(-0.8, -0.3, 0.3, 0.8)
group <- match(observations$GROUP, unique(observations$GROUP))
block <- match(observations$BLOCK, unique(observations$BLOCK))
eta <- group_effect[group] + block_effect[block] +
  (observations$METHOD == "BLT") * method_effect[group]
present <- rbinom(nrow(observations), 1, plogis(eta))
observations$PRESENCE <- present
observations$PRESENCE[present == 1 & observations$REP %% 2 == 0] <- 0.5
observations$DENSITY <- present * exp(eta + rnorm(nrow(observations), sd = 0.7))
observations$HOLDOUT <- paste(observations$BLOCK, observations$REP)

result <- compare_calibration_models(observations, workers = 1L, folds = 2L,
                                     samples = 2L)
repeat_result <- compare_calibration_models(observations, workers = 1L, folds = 2L,
                                            samples = 2L)
stopifnot(setequal(result$selection$species, unique(observations$GROUP)),
          all(result$selection$model %in% c("GLM", "GLMM") |
                is.na(result$selection$model)),
          nrow(result$scores) > 0L,
          identical(result$selection, repeat_result$selection),
          identical(result$scores, repeat_result$scores),
          all(is.finite(result$selection$positive[!is.na(result$selection$model)])),
          any(grepl("non-integer", result$selection$glm_diagnostic, fixed = TRUE)))
cat("Original Calibr held-out comparison checks passed.\n")

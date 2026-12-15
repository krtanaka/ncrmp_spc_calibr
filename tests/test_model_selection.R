library(dplyr)
source("script/calibration_model_selection.R")

holdout <- data.frame(HOLDOUT = rep(paste0("H", 1:10), each = 3))
folds <- assign_calibration_folds(holdout)
stopifnot(identical(folds, assign_calibration_folds(holdout)),
          all(vapply(split(folds, holdout$HOLDOUT),
                     function(x) length(unique(x)) == 1L, logical(1))))

observations <- data.frame(
  GROUP = "A", BLOCK = "B", METHOD = rep(c("nSPC", "BLT"), each = 2),
  DENSITY = c(0, 4, 0, 8), PRESENCE = c(0, 1, 0, 1)
)
factors <- data.frame(GROUP = "A", presence = log(2), positive = 2)
glm_score <- score_calibration_holdout(observations, factors, "GLM", observations)
glmm_score <- score_calibration_holdout(observations, factors, "GLMM", observations)
stopifnot(isTRUE(all.equal(glm_score$density_error, 2 / 3)),
          isTRUE(all.equal(glmm_score$density_error, 2 / 3)),
          isTRUE(all.equal(glm_score$presence_error, 1 / 6)),
          isTRUE(all.equal(glmm_score$positive_error, 0)))
unseen <- observations
unseen$BLOCK <- "new"
stopifnot(nrow(score_calibration_holdout(unseen, factors, "GLM", observations)) == 0L,
          nrow(score_calibration_holdout(
            observations, factors, "GLM",
            observations[observations$METHOD == "nSPC", ]
          )) == 0L)

errors <- data.frame(block = paste0("B", 1:10), glm = 2, glmm = 1)
selected <- choose_calibration_model(TRUE, TRUE, errors)
stopifnot(selected$model == "GLMM", selected$blocks == 10L,
          selected$reason == "held-out density error")

errors$glm <- 1
errors$glmm <- 2
selected <- choose_calibration_model(TRUE, TRUE, errors)
stopifnot(selected$model == "GLM", selected$reason == "held-out density error")

errors$glmm <- 1
selected <- choose_calibration_model(TRUE, TRUE, errors)
stopifnot(selected$model == "GLM", selected$reason == "comparison inconclusive")

selected <- choose_calibration_model(TRUE, TRUE, errors[1:9, ])
stopifnot(selected$model == "GLM", selected$blocks == 9L,
          selected$reason == "fewer than 10 comparable blocks")

stopifnot(choose_calibration_model(FALSE, TRUE, errors)$model == "GLMM",
          choose_calibration_model(FALSE, TRUE, errors)$blocks == 10L,
          choose_calibration_model(TRUE, FALSE, errors)$model == "GLM",
          is.na(choose_calibration_model(FALSE, FALSE, errors)$model))
bad <- errors
bad$block[2] <- bad$block[1]
stopifnot(inherits(tryCatch(choose_calibration_model(TRUE, TRUE, bad),
                            error = identity), "error"))

test_env <- new.env(parent = globalenv())
sys.source("script/calibration_model_selection.R", envir = test_env)
test_env$diagnose_calibration_glmm <- function(data) list(valid = TRUE, diagnostic = "")
test_env$getFromNamespace <- function(name, ns) {
  stopifnot(name == "gcf_glmm", ns == "Calibr")
  function(...) {
    makeCluster(detectCores() - 1L)
    stop("simulated Calibr worker failure")
  }
}
connections_before <- nrow(showConnections())
failed <- test_env$fit_original_calibr(
  data.frame(BLOCK = "B", REP = 1, GROUP = "A",
             METHOD = c("nSPC", "BLT"), DENSITY = 1, PRESENCE = 1),
  "GLMM", workers = 1L, samples = 2L
)
stopifnot(grepl("simulated Calibr worker failure", failed$error, fixed = TRUE),
          nrow(showConnections()) == connections_before)
cat("Model-selection decision checks passed.\n")

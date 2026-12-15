test_reproducible_calibration <- function() {
  library(Calibr)
  source("script/calibration_run_support.R", local = TRUE)
  set.seed(782)
  data <- expand.grid(
    REP = seq_len(12), METHOD = c("nSPC", "BLT"),
    BLOCK = paste0("B", seq_len(8)), GROUP = paste0("SPEC", seq_len(4)),
    stringsAsFactors = FALSE
  )
  block <- match(data$BLOCK, unique(data$BLOCK))
  group <- match(data$GROUP, unique(data$GROUP))
  eta <- c(-0.7, -0.2, 0.2, 0.7)[group] +
    rnorm(8, sd = 0.6)[block] +
    (data$METHOD == "BLT") * c(-0.8, -0.3, 0.3, 0.8)[group]
  data$PRESENCE <- rbinom(nrow(data), 1, plogis(eta))
  data$DENSITY <- data$PRESENCE * exp(eta + rnorm(nrow(data), sd = 0.7))
  glm <- run_calibr_bounded(data, "GLM", 1L)
  stopifnot(setequal(unique(glm$SUMMARY$GROUP), unique(data$GROUP)))
  seed <- calibration_seed("abund", "MHI", "GLMM", "spc_belt")
  set.seed(seed)
  first <- run_calibr_bounded(data, "GLMM", 1L, n_sample = 2L)
  set.seed(seed)
  second <- run_calibr_bounded(data, "GLMM", 1L, n_sample = 2L)
  stopifnot(identical(first$SUMMARY, second$SUMMARY),
            setequal(unique(first$SUMMARY$GROUP), unique(data$GROUP)),
            all(first$SUMMARY$GCF.SOURCE == "Group-specific"),
            seed != calibration_seed("abund", "MHI", "GLMM", "spc_tow"))

  before <- nrow(showConnections(all = FALSE))
  bad <- data
  bad$PRESENCE <- 2
  failure <- try(run_calibr_bounded(bad, "GLMM", 1L, n_sample = 2L),
                 silent = TRUE)
  stopifnot(inherits(failure, "try-error"),
            nrow(showConnections(all = FALSE)) == before)
  cat("Seeded Calibr GLMM and worker cleanup checks passed.\n")
}

test_reproducible_calibration()

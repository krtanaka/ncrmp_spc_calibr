test_calibr_glmm_groups <- function() {
  user_profile <- Sys.getenv("USERPROFILE", unset = "")
  if (nzchar(user_profile)) {
    calibr_library <- file.path(user_profile, "R-calibr-fixed")
    if (dir.exists(calibr_library)) {
      .libPaths(c(calibr_library, .libPaths()))
      Sys.setenv(R_LIBS_USER = calibr_library)
    }
  }

  set.seed(782)
  data <- expand.grid(
    REP = seq_len(12), METHOD = c("1_nSPC", "2_BLT"),
    BLOCK = paste0("B", seq_len(8)), GROUP = paste0("SPEC", seq_len(4)),
    stringsAsFactors = FALSE
  )
  block_effect <- rnorm(8, sd = 0.6)
  group_effect <- c(-0.7, -0.2, 0.2, 0.7)
  method_effect <- c(-0.8, -0.3, 0.3, 0.8)
  group <- match(data$GROUP, unique(data$GROUP))
  block <- match(data$BLOCK, unique(data$BLOCK))
  secondary <- data$METHOD == "2_BLT"
  eta <- group_effect[group] + block_effect[block] + secondary * method_effect[group]
  data$PRESENCE <- rbinom(nrow(data), 1, plogis(eta))
  data$DENSITY <- data$PRESENCE * exp(eta + rnorm(nrow(data), sd = 0.7))

  glmm <- getFromNamespace("gcf_glmm", "Calibr")
  test_env <- new.env(parent = environment(glmm))
  test_env$detectCores <- function(...) 2L
  environment(glmm) <- test_env
  result <- glmm(data, std_method = "1_nSPC", n_sample = 2L)

  stopifnot(setequal(rownames(result$GCFs), c("Global", unique(data$GROUP))),
            setequal(unique(result$SUMMARY$GROUP), unique(data$GROUP)),
            all(result$SUMMARY$GCF.SOURCE == "Group-specific"),
            all(is.finite(result$SUMMARY$PRES.GCF)),
            all(is.finite(result$SUMMARY$POS.GCF)))
  cat("GLMM group-specific calibration checks passed.\n")
}

test_calibr_glmm_groups()

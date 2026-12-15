capture_calibration_fit <- function(fit) {
  warnings <- character()
  value <- tryCatch(
    withCallingHandlers(fit(), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) e
  )
  list(value = if (inherits(value, "error")) NULL else value,
       error = if (inherits(value, "error")) conditionMessage(value) else "",
       warnings = paste(unique(warnings), collapse = "; "))
}

diagnose_calibration_glm <- function(data) {
  groups <- split(data, data$GROUP)
  do.call(rbind, lapply(groups, function(group) {
    result <- capture_calibration_fit(function() {
      positive <- group[group$DENSITY > 0, , drop = FALSE]
      if (nrow(positive) <= 10L || length(unique(positive$METHOD)) != 2L) {
        stop("Insufficient positive observations in both methods.")
      }
      for (name in c("METHOD", "BLOCK")) {
        group[[name]] <- factor(group[[name]])
        positive[[name]] <- factor(positive[[name]])
      }
      contrasts(group$METHOD) <- c(0, 1)
      contrasts(group$BLOCK) <- "contr.sum"
      contrasts(positive$METHOD) <- c(0, 1)
      contrasts(positive$BLOCK) <- "contr.sum"
      presence <- stats::glm(PRESENCE ~ METHOD + BLOCK, family = binomial(),
                             data = group)
      density <- stats::glm(log(DENSITY) ~ METHOD + BLOCK, data = positive)
      if (!presence$converged || !density$converged ||
          any(!is.finite(stats::coef(presence))) ||
          any(!is.finite(stats::coef(density))) ||
          any(!is.finite(summary(presence)$coefficients)) ||
          any(!is.finite(summary(density)$coefficients))) {
        stop("GLM did not converge or has non-finite coefficients.")
      }
      TRUE
    })
    separated <- grepl("fitted probabilities numerically 0 or 1", result$warnings,
                       fixed = TRUE)
    data.frame(GROUP = group$GROUP[1L], valid = !is.null(result$value) && !separated,
               diagnostic = paste(c(result$error, result$warnings)[
                 nzchar(c(result$error, result$warnings))], collapse = "; "))
  }))
}

diagnose_calibration_glmm <- function(data) {
  result <- capture_calibration_fit(function() {
    counts <- table(data$GROUP[data$DENSITY > 0])
    data <- data[data$GROUP %in% names(counts[counts >= 10L]), , drop = FALSE]
    if (!nrow(data) || length(unique(data$METHOD)) != 2L) {
      stop("Insufficient observations for the GLMM.")
    }
    data$GROUP <- factor(data$GROUP)
    data$METHOD <- factor(data$METHOD)
    data$BLOCK <- factor(data$BLOCK)
    presence <- glmmTMB::glmmTMB(PRESENCE ~ (1 | BLOCK/GROUP) + (1 | METHOD/GROUP),
                                 family = binomial(), data = data)
    density <- glmmTMB::glmmTMB(log(DENSITY) ~ (1 | BLOCK/GROUP) + (1 | METHOD/GROUP),
                                data = data[data$DENSITY > 0, , drop = FALSE])
    if (presence$fit$convergence != 0L || density$fit$convergence != 0L ||
        !isTRUE(presence$sdr$pdHess) || !isTRUE(density$sdr$pdHess)) {
      stop("GLMM did not converge or has a non-positive-definite Hessian.")
    }
    TRUE
  })
  list(valid = !is.null(result$value),
       diagnostic = paste(c(result$error, result$warnings)[
         nzchar(c(result$error, result$warnings))], collapse = "; "))
}

fit_original_calibr <- function(data, model, workers = 1L, samples = 5L) {
  if (!model %in% c("GLM", "GLMM") ||
      length(unique(data$METHOD)) != 2L || !("nSPC" %in% data$METHOD)) {
    stop("Calibration fitting requires nSPC and one secondary method.",
         call. = FALSE)
  }
  data$METHOD <- ifelse(data$METHOD == "nSPC", "1_nSPC", paste0("2_", data$METHOD))
  data <- data[, c("BLOCK", "REP", "GROUP", "METHOD", "DENSITY", "PRESENCE"),
               drop = FALSE]
  diagnostics <- if (model == "GLM") diagnose_calibration_glm(data) else
    diagnose_calibration_glmm(data)
  if (model == "GLMM" && !diagnostics$valid) {
    return(list(factors = data.frame(GROUP = character(), presence = numeric(),
                                     positive = numeric(), source = character()),
                diagnostics = diagnostics, error = "", warnings = ""))
  }
  fitted <- capture_calibration_fit(function() {
    if (model == "GLM") {
      getFromNamespace("gcf_glm", "Calibr")(data, std_method = "1_nSPC",
                                             do_parallel = FALSE)
    } else {
      glmm <- getFromNamespace("gcf_glmm", "Calibr")
      fit_env <- new.env(parent = environment(glmm))
      fit_env$detectCores <- function(...) as.integer(workers) + 1L
      cluster <- NULL
      fit_env$makeCluster <- function(...) {
        cluster <<- parallel::makeCluster(...)
        cluster
      }
      fit_env$stopCluster <- function(cl) {
        parallel::stopCluster(cl)
        cluster <<- NULL
      }
      on.exit(if (!is.null(cluster)) parallel::stopCluster(cluster), add = TRUE)
      environment(glmm) <- fit_env
      old_libs <- Sys.getenv("R_LIBS", unset = NA_character_)
      on.exit(if (is.na(old_libs)) Sys.unsetenv("R_LIBS") else
                Sys.setenv(R_LIBS = old_libs), add = TRUE)
      Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
      glmm(data, std_method = "1_nSPC", n_sample = samples)$SUMMARY
    }
  })
  if (is.null(fitted$value)) {
    return(list(factors = data.frame(GROUP = character(), presence = numeric(),
                                     positive = numeric(), source = character()),
                diagnostics = diagnostics, error = fitted$error,
                warnings = fitted$warnings))
  }
  summary <- as.data.frame(fitted$value)
  factors <- if (model == "GLM") c("GCF.PRES", "GCF.POS") else
    c("PRES.GCF", "POS.GCF")
  if (!all(c("GROUP", "METHOD", factors) %in% names(summary))) {
    stop("Calibr returned an unexpected ", model, " summary.", call. = FALSE)
  }
  summary <- summary[summary$METHOD != "1_nSPC", , drop = FALSE]
  if (anyDuplicated(summary$GROUP)) {
    stop("Calibr returned duplicate ", model, " factors.", call. = FALSE)
  }
  values <- data.frame(
    GROUP = as.character(summary$GROUP),
    presence = as.numeric(as.character(summary[[factors[1L]]])),
    positive = as.numeric(as.character(summary[[factors[2L]]])),
    source = if (model == "GLMM") as.character(summary$GCF.SOURCE) else "GLM"
  )
  list(factors = values, diagnostics = diagnostics, error = fitted$error,
       warnings = fitted$warnings)
}

valid_calibration_factors <- function(fit, model) {
  factors <- fit$factors
  factors <- factors[is.finite(factors$presence) & is.finite(factors$positive) &
                       factors$positive > 0, , drop = FALSE]
  if (model == "GLM") {
    factors <- factors[factors$GROUP %in%
                         fit$diagnostics$GROUP[fit$diagnostics$valid], , drop = FALSE]
  } else if (!fit$diagnostics$valid) {
    factors <- factors[FALSE, , drop = FALSE]
  }
  factors
}

fit_selection_model <- function(data, model, workers, samples) {
  result <- tryCatch(fit_original_calibr(data, model, workers, samples),
                     error = function(e) e)
  if (inherits(result, "error")) {
    return(list(factors = data.frame(GROUP = character(), presence = numeric(),
                                     positive = numeric(), source = character()),
                diagnostics = if (model == "GLM") {
                  data.frame(GROUP = character(), valid = logical(),
                             diagnostic = character())
                } else {
                  list(valid = FALSE, diagnostic = conditionMessage(result))
                },
                error = conditionMessage(result), warnings = ""))
  }
  result
}

compare_calibration_models <- function(data, workers = 1L, folds = 5L,
                                       samples = 5L, seed = 20261211L) {
  required <- c("GROUP", "BLOCK", "REP", "METHOD", "DENSITY", "PRESENCE", "HOLDOUT")
  if (!is.data.frame(data) || !all(required %in% names(data)) ||
      anyNA(data[, required]) || any(!is.finite(data$DENSITY)) ||
      any(data$DENSITY < 0) || any(!is.finite(data$PRESENCE)) ||
      any(data$PRESENCE < 0 | data$PRESENCE > 1) ||
      length(unique(data$METHOD)) != 2L || !("nSPC" %in% data$METHOD) ||
      length(workers) != 1L || !is.numeric(workers) || !is.finite(workers) ||
      workers < 1 || workers != floor(workers) ||
      length(samples) != 1L || !is.numeric(samples) || !is.finite(samples) ||
      samples < 2 || samples != floor(samples)) {
    stop("Invalid model-comparison data or settings.", call. = FALSE)
  }
  groups <- sort(unique(data$GROUP))
  set.seed(seed)
  message("Fitting full-data GLM and GLMM.")
  full <- list(
    GLM = fit_selection_model(data, "GLM", workers, samples),
    GLMM = fit_selection_model(data, "GLMM", workers, samples)
  )
  valid <- lapply(names(full), function(model) valid_calibration_factors(full[[model]], model))
  names(valid) <- names(full)
  assignments <- tryCatch(assign_calibration_folds(data, folds, seed),
                          error = function(e) e)
  fold_errors <- character()
  scores <- list()
  if (inherits(assignments, "error")) {
    fold_errors <- conditionMessage(assignments)
  } else {
    for (fold in seq_len(folds)) {
      message("Comparing held-out fold ", fold, " of ", folds, ".")
      train <- data[assignments != fold, , drop = FALSE]
      test <- data[assignments == fold, , drop = FALSE]
      for (model in c("GLM", "GLMM")) {
        fitted <- fit_selection_model(train, model, workers, samples)
        if (nzchar(fitted$error)) {
          fold_errors <- c(fold_errors, paste("fold", fold, model, fitted$error))
        }
        if (nzchar(fitted$warnings)) {
          fold_errors <- c(fold_errors, paste("fold", fold, model, fitted$warnings))
        }
        if (model == "GLMM" && nzchar(fitted$diagnostics$diagnostic)) {
          fold_errors <- c(fold_errors,
                           paste("fold", fold, model, fitted$diagnostics$diagnostic))
        } else if (model == "GLM") {
          invalid <- fitted$diagnostics[!fitted$diagnostics$valid, , drop = FALSE]
          if (nrow(invalid)) {
            fold_errors <- c(fold_errors, paste("fold", fold, model, invalid$GROUP,
                                               invalid$diagnostic))
          }
        }
        usable <- valid_calibration_factors(fitted, model)
        if (nrow(usable)) {
          score <- score_calibration_holdout(test, usable, model, train)
          if (nrow(score)) {
            score$fold <- fold
            score$model <- model
            scores[[length(scores) + 1L]] <- score
          }
        }
      }
    }
  }
  score_table <- dplyr::bind_rows(scores)
  paired <- if (nrow(score_table)) {
    glm <- score_table %>% dplyr::filter(model == "GLM") %>%
      dplyr::select(GROUP, BLOCK, fold, glm = density_error)
    glmm <- score_table %>% dplyr::filter(model == "GLMM") %>%
      dplyr::select(GROUP, BLOCK, fold, glmm = density_error)
    dplyr::inner_join(glm, glmm, by = c("GROUP", "BLOCK", "fold")) %>%
      dplyr::group_by(GROUP, BLOCK) %>%
      dplyr::summarise(glm = mean(glm), glmm = mean(glmm), .groups = "drop")
  } else {
    data.frame(GROUP = character(), BLOCK = character(), glm = numeric(),
               glmm = numeric())
  }
  selections <- lapply(groups, function(group) {
    glm <- valid$GLM[valid$GLM$GROUP == group, , drop = FALSE]
    glmm <- valid$GLMM[valid$GLMM$GROUP == group, , drop = FALSE]
    errors <- paired[paired$GROUP == group, , drop = FALSE]
    errors <- data.frame(block = errors$BLOCK, glm = errors$glm, glmm = errors$glmm)
    choice <- choose_calibration_model(nrow(glm) == 1L, nrow(glmm) == 1L,
                                       errors, seed = seed)
    chosen <- if (is.na(choice$model)) NULL else if (choice$model == "GLM") glm else glmm
    diag_glm <- full$GLM$diagnostics
    diag_glm <- diag_glm$diagnostic[diag_glm$GROUP == group]
    data.frame(
      species = group, model = choice$model, reason = choice$reason,
      presence = if (is.null(chosen)) NA_real_ else chosen$presence,
      positive = if (is.null(chosen)) NA_real_ else chosen$positive,
      factor_source = if (is.null(chosen)) NA_character_ else chosen$source,
      comparable_blocks = choice$blocks, interval_lower = choice$lower,
      interval_upper = choice$upper,
      glm_error = if (nrow(errors)) mean(errors$glm) else NA_real_,
      glmm_error = if (nrow(errors)) mean(errors$glmm) else NA_real_,
      glm_diagnostic = paste(c(full$GLM$error, full$GLM$warnings, diag_glm)[
        nzchar(c(full$GLM$error, full$GLM$warnings, diag_glm))], collapse = "; "),
      glmm_diagnostic = paste(c(full$GLMM$error, full$GLMM$warnings,
                                full$GLMM$diagnostics$diagnostic)[
        nzchar(c(full$GLMM$error, full$GLMM$warnings,
                 full$GLMM$diagnostics$diagnostic))], collapse = "; ")
    )
  })
  list(selection = do.call(rbind, selections), scores = score_table,
       fold_diagnostics = unique(fold_errors), seed = seed)
}

assign_calibration_folds <- function(data, folds = 5L, seed = 20261211L) {
  if (!is.data.frame(data) || !"HOLDOUT" %in% names(data) ||
      anyNA(data$HOLDOUT) || any(!nzchar(data$HOLDOUT)) ||
      length(folds) != 1L || !is.numeric(folds) || !is.finite(folds) ||
      folds < 2 || folds != floor(folds)) {
    stop("Invalid calibration holdout inputs.", call. = FALSE)
  }
  units <- sort(unique(data$HOLDOUT))
  if (length(units) < folds) {
    stop("Not enough independent holdout units for the requested folds.",
         call. = FALSE)
  }
  set.seed(seed)
  units <- sample(units)
  assignments <- rep(seq_len(folds), length.out = length(units))
  assignments[match(data$HOLDOUT, units)]
}

score_calibration_holdout <- function(data, factors, model, training) {
  if (length(model) != 1L || is.na(model) || !model %in% c("GLM", "GLMM") ||
      !is.data.frame(data) || !is.data.frame(factors) ||
      !is.data.frame(training) ||
      !all(c("GROUP", "BLOCK", "METHOD") %in% names(training)) ||
      anyNA(training[, c("GROUP", "BLOCK", "METHOD")]) ||
      !all(c("GROUP", "BLOCK", "METHOD", "DENSITY", "PRESENCE") %in% names(data)) ||
      !all(c("GROUP", "presence", "positive") %in% names(factors)) ||
      anyDuplicated(factors$GROUP) || anyNA(data$GROUP) ||
      anyNA(data$BLOCK) || anyNA(data$METHOD) ||
      !is.numeric(data$DENSITY) || any(!is.finite(data$DENSITY)) ||
      any(data$DENSITY < 0) || !is.numeric(data$PRESENCE) ||
      any(!is.finite(data$PRESENCE)) ||
      any(data$PRESENCE < 0 | data$PRESENCE > 1)) {
    stop("Invalid held-out calibration inputs.", call. = FALSE)
  }
  training_blocks <- training %>%
    dplyr::group_by(GROUP, BLOCK) %>%
    dplyr::summarise(comparable = any(METHOD == "nSPC") && any(METHOD != "nSPC"),
                     .groups = "drop") %>%
    dplyr::filter(comparable) %>%
    dplyr::select(GROUP, BLOCK)
  data <- dplyr::semi_join(data, training_blocks, by = c("GROUP", "BLOCK"))
  estimates <- data %>%
    dplyr::group_by(GROUP, BLOCK, METHOD) %>%
    dplyr::summarise(
      observed_presence = mean(PRESENCE),
      observed_positive = if (any(DENSITY > 0)) mean(DENSITY[DENSITY > 0]) else 0,
      .groups = "drop"
    )
  reference <- estimates %>%
    dplyr::filter(METHOD == "nSPC") %>%
    dplyr::transmute(GROUP, BLOCK, reference_presence = observed_presence,
                     reference_positive = observed_positive)
  secondary <- estimates %>%
    dplyr::filter(METHOD != "nSPC") %>%
    dplyr::inner_join(reference, by = c("GROUP", "BLOCK")) %>%
    dplyr::inner_join(factors, by = "GROUP") %>%
    dplyr::filter(is.finite(presence), is.finite(positive), positive > 0)
  shift <- if (model == "GLM") -1 else 1
  secondary %>%
    dplyr::mutate(
      calibrated_presence = stats::plogis(stats::qlogis(observed_presence) +
                                           shift * presence),
      calibrated_positive = observed_positive / positive,
      density_error = abs(calibrated_presence * calibrated_positive -
                            reference_presence * reference_positive),
      presence_error = abs(calibrated_presence - reference_presence),
      positive_error = abs(calibrated_positive - reference_positive)
    ) %>%
    dplyr::select(GROUP, BLOCK, density_error, presence_error, positive_error)
}

choose_calibration_model <- function(glm_valid, glmm_valid, block_errors,
                                     seed = 20261211L, samples = 1000L) {
  if (!is.logical(glm_valid) || length(glm_valid) != 1L || is.na(glm_valid) ||
      !is.logical(glmm_valid) || length(glmm_valid) != 1L || is.na(glmm_valid) ||
      !is.data.frame(block_errors) ||
      !all(c("block", "glm", "glmm") %in% names(block_errors)) ||
      anyNA(block_errors$block) || anyDuplicated(block_errors$block) ||
      !is.numeric(block_errors$glm) || !is.numeric(block_errors$glmm) ||
      length(samples) != 1L || !is.numeric(samples) || !is.finite(samples) ||
      samples < 1 || samples != floor(samples)) {
    stop("Invalid model-selection inputs.", call. = FALSE)
  }
  errors <- block_errors[is.finite(block_errors$glm) &
                           is.finite(block_errors$glmm), , drop = FALSE]
  blocks <- nrow(errors)
  if (!glm_valid && !glmm_valid) {
    return(list(model = NA_character_, reason = "neither model passed checks",
                blocks = blocks, lower = NA_real_, upper = NA_real_))
  }
  if (!glm_valid || !glmm_valid) {
    return(list(model = if (glm_valid) "GLM" else "GLMM",
                reason = "only one model passed checks",
                blocks = blocks, lower = NA_real_, upper = NA_real_))
  }
  if (blocks < 10L) {
    return(list(model = "GLM", reason = "fewer than 10 comparable blocks",
                blocks = blocks, lower = NA_real_, upper = NA_real_))
  }
  differences <- errors$glmm - errors$glm
  set.seed(seed)
  estimates <- replicate(samples, mean(sample(differences, blocks, replace = TRUE)))
  interval <- unname(quantile(estimates, c(0.025, 0.975)))
  model <- if (interval[2L] < 0) "GLMM" else "GLM"
  reason <- if (interval[1L] > 0 || interval[2L] < 0) {
    "held-out density error"
  } else {
    "comparison inconclusive"
  }
  list(model = model, reason = reason, blocks = blocks,
       lower = interval[1L], upper = interval[2L])
}

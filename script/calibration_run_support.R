calibration_seed <- function(var, region, model, method) {
  2026L +
    match(var, c("abund", "biom")) * 1000L +
    match(region, c("MHI", "SAMOA", "MARIAN", "NWHI", "PRIAs")) * 100L +
    match(model, c("GLM", "GLMM")) * 10L +
    match(method, c("spc_belt", "spc_tow"))
}

run_calibr_bounded <- function(set, model, workers, n_sample = 5L) {
  clusters <- list()
  make_cluster <- function(...) {
    cluster <- parallel::makeCluster(workers)
    clusters[[length(clusters) + 1L]] <<- cluster
    cluster
  }
  stop_cluster <- function(cluster) {
    parallel::stopCluster(cluster)
    clusters <<- Filter(function(item) !identical(item, cluster), clusters)
  }
  apply_with_warnings <- function(X, FUN, ..., cl) {
    results <- pbapply::pblapply(X, function(x, ...) {
      warnings <- character()
      value <- withCallingHandlers(FUN(x, ...), warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
      list(value = value, warnings = warnings)
    }, ..., cl = cl)
    warnings <- unique(unlist(lapply(results, `[[`, "warnings"), use.names = FALSE))
    for (message in warnings) warning("Calibr worker: ", message, call. = FALSE)
    lapply(results, `[[`, "value")
  }
  on.exit({
    for (cluster in clusters) parallel::stopCluster(cluster)
  }, add = TRUE)

  namespace <- asNamespace("Calibr")
  fit <- get("run_calibr", envir = namespace)
  fit_env <- new.env(parent = namespace)
  for (name in c("gcf_glm", "gcf_glmm")) {
    helper <- get(name, envir = namespace)
    helper_env <- new.env(parent = namespace)
    helper_env$detectCores <- function(...) workers + 1L
    helper_env$makeCluster <- make_cluster
    helper_env$stopCluster <- stop_cluster
    helper_env$pblapply <- apply_with_warnings
    environment(helper) <- helper_env
    fit_env[[name]] <- helper
  }
  environment(fit) <- fit_env
  fit(set, std_method = "nSPC", stat_model = model, n_sample = n_sample)
}

calibration_provenance <- function(var, region, model, method, seed, workers,
                                   warnings, groups) {
  paths <- c(
    file.path("data", paste0("belt.site.", var, ".size.20002009.", region, ".rds")),
    file.path("data", paste0("tow.segment.", var, ".size.20002017.", region, ".rds")),
    file.path("data", "tanaka_2026", "site_summary_SPECIES_I.parquet"),
    file.path("script", "1_run_calibr.R"),
    file.path("script", "functions.R"),
    file.path("script", "calibration_run_support.R"),
    file.path("script", "calibr_glmm_group_names.patch"),
    "renv.lock"
  )
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop("Missing provenance inputs: ", paste(missing, collapse = ", "))
  packages <- c("Calibr", "glmmTMB", "TMB", "arrow", "data.table", "dplyr", "tidyr")
  list(
    metric = var, region = region, model = model, method = method,
    groups = groups, seed = seed, workers = workers, warnings = warnings,
    input_and_script_md5 = tools::md5sum(paths),
    r_version = R.version.string,
    platform = R.version$platform,
    package_versions = vapply(packages, function(p) as.character(packageVersion(p)), ""),
    session = capture.output(sessionInfo())
  )
}

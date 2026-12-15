# install.packages("devtools")
# library(devtools)
# install_github("marcnadon/Calibr")

# # Marc's example
# SET <- SMALL_UNPAIR
# results <- run_calibr(SET,std_method="nSPC",stat_model="GLM")
# export_results(results)

if (!nzchar(Sys.getenv("RENV_PROJECT"))) {
  stop("Start R from the project root with renv enabled; see README setup.",
       call. = FALSE)
}
lock <- renv::lockfile_read("renv.lock")
if (as.character(getRversion()) != lock$R$Version) {
  stop("This workflow requires R ", lock$R$Version, "; see README setup.",
       call. = FALSE)
}
invisible(withCallingHandlers(loadNamespace("glmmTMB"), warning = function(w) {
  if (grepl("version mismatch", conditionMessage(w), ignore.case = TRUE)) {
    stop("TMB/glmmTMB version mismatch: ", conditionMessage(w), call. = FALSE)
  }
}))
for (package in c("Calibr", "TMB", "glmmTMB", "arrow", "data.table",
                  "dplyr", "tidyr", "ggplot2")) {
  if (!requireNamespace(package, quietly = TRUE) ||
      as.character(packageVersion(package)) != lock$Packages[[package]]$Version) {
    stop("Missing or different locked package version: ", package,
         "; see README setup.", call. = FALSE)
  }
}
library(data.table)
library(Calibr)
library(dplyr)
library(tidyr)
library(ggplot2)

source("script/functions.R", local = TRUE)
source("script/calibration_run_support.R", local = TRUE)

worker_setting <- Sys.getenv("CALIBR_WORKERS", "2")
if (!grepl("^[1-9][0-9]*$", worker_setting)) {
  stop("CALIBR_WORKERS must be a positive whole number.", call. = FALSE)
}
calibr_workers <- suppressWarnings(as.integer(worker_setting))
if (is.na(calibr_workers)) stop("CALIBR_WORKERS is too large.", call. = FALSE)

calibr_args <- commandArgs(trailingOnly = TRUE)
if (length(calibr_args) > 5L) {
  stop("Usage: 1_run_calibr.R [GROUP [METRIC [REGION [MODEL [METHOD]]]]]",
       call. = FALSE)
}
calibr_groups <- if (length(calibr_args)) calibr_args[[1]] else NULL
metric_filter <- if (length(calibr_args) >= 2L) calibr_args[[2]] else NULL
region_filter <- if (length(calibr_args) >= 3L) calibr_args[[3]] else NULL
model_filter <- if (length(calibr_args) >= 4L) calibr_args[[4]] else NULL
method_filter <- if (length(calibr_args) >= 5L) calibr_args[[5]] else NULL
output_root <- Sys.getenv("CALIBR_OUTPUT_DIR", unset = "output")
if (!dir.exists(output_root)) {
  stop("Calibration output directory does not exist: ", output_root, call. = FALSE)
}
if (!is.null(metric_filter) && !metric_filter %in% c("abund", "biom")) {
  stop("Unsupported metric: ", metric_filter, call. = FALSE)
}
if (!is.null(region_filter) &&
    !region_filter %in% c("MHI", "MARIAN", "NWHI", "PRIAs", "SAMOA")) {
  stop("Unsupported region: ", region_filter, call. = FALSE)
}
if (!is.null(model_filter) && !model_filter %in% c("GLM", "GLMM")) {
  stop("Unsupported model: ", model_filter, call. = FALSE)
}
if (!is.null(method_filter) && !method_filter %in% c("belt", "tow")) {
  stop("Unsupported method: ", method_filter, call. = FALSE)
}
if (is.null(model_filter) || model_filter == "GLMM") {
  glmm_source <- paste(deparse(body(getFromNamespace("gcf_glmm", "Calibr"))),
                       collapse = " ")
  if (grepl('gsub(paste0(":1_",', glmm_source, fixed = TRUE)) {
    stop("Installed Calibr has a GLMM group-name bug; see README for the fix.",
         call. = FALSE)
  }
}

run_calibration("abund", "MHI", "GLM")
run_calibration("abund", "MHI", "GLMM")
run_calibration("biom", "MHI", "GLM")
run_calibration("biom", "MHI", "GLMM")

run_calibration("abund", "SAMOA", "GLM")
run_calibration("abund", "SAMOA", "GLMM")
run_calibration("biom", "SAMOA", "GLM")
run_calibration("biom", "SAMOA", "GLMM")

run_calibration("abund", "MARIAN", "GLM")
run_calibration("abund", "MARIAN", "GLMM")
run_calibration("biom", "MARIAN", "GLM")
run_calibration("biom", "MARIAN", "GLMM")

run_calibration("abund", "NWHI", "GLM")
run_calibration("abund", "NWHI", "GLMM")
run_calibration("biom", "NWHI", "GLM")
run_calibration("biom", "NWHI", "GLMM")

run_calibration("abund", "PRIAs", "GLM")
run_calibration("abund", "PRIAs", "GLMM")
run_calibration("biom", "PRIAs", "GLM")
run_calibration("biom", "PRIAs", "GLMM")

# install.packages("devtools")
# library(devtools)
# install_github("marcnadon/Calibr")

# # Marc's example
# SET <- SMALL_UNPAIR
# results <- run_calibr(SET,std_method="nSPC",stat_model="GLM")
# export_results(results)

local({
  user_profile <- Sys.getenv("USERPROFILE", unset = "")
  if (nzchar(user_profile)) {
    calibr_library <- file.path(user_profile, "R-calibr-fixed")
    if (dir.exists(calibr_library)) {
      .libPaths(c(calibr_library, .libPaths()))
    }
  }
})

require(data.table) 
require(Calibr)
library(dplyr)
library(tidyr)
library(ggplot2)

rm(list = ls())

source("script/functions.R", local = TRUE)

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

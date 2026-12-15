test_calibration_library <- function() {
  project <- normalizePath(getwd(), winslash = "/")
  stopifnot(identical(normalizePath(Sys.getenv("RENV_PROJECT"), winslash = "/"),
                      project))
  lib <- normalizePath(renv::paths$library(), winslash = "/")
  installed <- system.file(package = "Calibr")
  stopifnot(identical(dirname(installed), lib))
  source <- paste(deparse(body(getFromNamespace("gcf_glmm", "Calibr"))),
                  collapse = " ")
  stopifnot(!grepl('gsub(paste0(":1_",', source, fixed = TRUE))
  cat("Patched Calibr is loaded from the project library.\n")
}

test_calibration_library()

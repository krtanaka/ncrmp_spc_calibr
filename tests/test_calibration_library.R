test_calibration_library <- function() {
  setup <- parse("script/1_run_calibr.R")[[1L]]
  original_paths <- .libPaths()
  original_profile <- Sys.getenv("USERPROFILE", unset = NA_character_)
  test_home <- tempfile("calibr-library-test-")
  test_library <- file.path(test_home, "R-calibr-fixed")
  dir.create(test_library, recursive = TRUE)
  on.exit({
    .libPaths(original_paths)
    if (is.na(original_profile)) {
      Sys.unsetenv("USERPROFILE")
    } else {
      Sys.setenv(USERPROFILE = original_profile)
    }
    unlink(test_home, recursive = TRUE)
  })

  Sys.setenv(USERPROFILE = test_home)
  eval(setup, envir = new.env(parent = baseenv()))
  stopifnot(identical(normalizePath(.libPaths()[1L]),
                      normalizePath(test_library)))

  .libPaths(original_paths)
  Sys.setenv(USERPROFILE = file.path(test_home, "missing"))
  eval(setup, envir = new.env(parent = baseenv()))
  stopifnot(identical(.libPaths(), original_paths))
  cat("Calibration library startup checks passed.\n")
}

test_calibration_library()

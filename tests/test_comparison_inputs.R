test_comparison_inputs <- function() {
  library(dplyr)
  env <- new.env(parent = globalenv())
  sys.source("script/functions.R", envir = env)
  test_dir <- tempfile("calibr-input-test-")
  dir.create(file.path(test_dir, "data"), recursive = TRUE)
  old_dir <- getwd()
  on.exit({
    setwd(old_dir)
    unlink(test_dir, recursive = TRUE)
  })
  setwd(test_dir)

  date <- as.POSIXct("2020-01-01", tz = "UTC")
  belt <- data.frame(
    SITEVISITID = c(1L, 2L), SPECIES = "TEST", SIZE_10cm = "(20,30]",
    abund.site = c(6, 0), biom.site = c(12, 0), METHOD = "BLT", OBS_YEAR = 2020L,
    ISLAND = "Island", REEF_ZONE = "Forereef", DEPTH_BIN = "Mid",
    LATITUDE = c(1, 2), LONGITUDE = 3, DATE_ = date, n.transect = 3L
  )
  tow <- data.frame(
    TOWID = 1L, SEGMENTID = 1:2, SPECIES = "TEST", SIZE_10cm = "(20,30]",
    abund.segment = c(8, 0), biom.segment = c(16, 0), METHOD = "TOW", OBS_YEAR = 2020L,
    ISLAND = "Island", REEF_ZONE = "Forereef", DEPTH = 10,
    CENTROIDLAT = c(1, 2), CENTROIDLON = 3, DATE_ = date
  )
  saveRDS(belt, "data/belt.site.abund.size.20002009.MHI.rds")
  saveRDS(tow, "data/tow.segment.abund.size.20002017.MHI.rds")
  saveRDS(belt, "data/belt.site.biom.size.20002009.MHI.rds")
  saveRDS(tow, "data/tow.segment.biom.size.20002017.MHI.rds")
  env$read_nspc_summary <- function(...) {
    data.frame(
      METHOD = "nSPC", ISLAND = "Island", REEF_ZONE = "Forereef",
      DEPTH_BIN = "Mid", DATE_ = date, LATITUDE = 1, LONGITUDE = 3,
      FISH_GROUP = "TEST", PRESENT = 1L, DENSITY_M2 = 1, BIOMASS_G_M2 = 10
    )
  }
  env$run_calibr <- function(...) stop("Unexpected model fit.")
  env$calibr_groups <- NULL
  env$method_filter <- NULL
  prepared <- env$spc_calibr("abund", "MHI", "GLM", prepare_only = TRUE)
  belt_rows <- prepared$spc_belt[prepared$spc_belt$METHOD == "BLT", ]
  tow_rows <- prepared$spc_tow[prepared$spc_tow$METHOD == "TOW", ]
  stopifnot(identical(names(prepared), c("spc_belt", "spc_tow")),
            isTRUE(all.equal(belt_rows$PRESENCE, c(1 / 3, 0))),
            identical(tow_rows$PRESENCE, c(0.5, 0)),
            identical(belt_rows$DENSITY, c(2, 0)),
            identical(tow_rows$DENSITY, c(4, 0)),
            identical(unique(prepared$spc_belt$HOLDOUT),
                      unique(prepared$spc_tow$HOLDOUT)))
  biomass <- env$spc_calibr("biom", "MHI", "GLM", prepare_only = TRUE)
  stopifnot(all(biomass$spc_belt$DENSITY[biomass$spc_belt$METHOD == "nSPC"] == 10),
            all(biomass$spc_tow$DENSITY[biomass$spc_tow$METHOD == "nSPC"] == 10),
            identical(biomass$spc_belt$DENSITY[biomass$spc_belt$METHOD == "BLT"],
                      c(4, 0)),
            identical(biomass$spc_tow$DENSITY[biomass$spc_tow$METHOD == "TOW"],
                      c(8, 0)))
  dir.create("output")
  env$output_root <- "output"
  calls <- list()
  env$run_calibr <- function(data, ...) {
    calls[[length(calls) + 1L]] <<- data
    data
  }
  env$export_results <- function(...) NULL
  env$spc_calibr("abund", "MHI", "GLM")
  stopifnot(length(calls) == 2L,
            identical(calls[[1L]], prepared$spc_belt[, names(calls[[1L]])]),
            identical(calls[[2L]], prepared$spc_tow[, names(calls[[2L]])]))
  cat("Comparison inputs preserve Calibr preparation and holdout groups.\n")
}

test_comparison_inputs()

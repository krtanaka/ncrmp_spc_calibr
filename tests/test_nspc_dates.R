test_nspc_dates <- function() {
  library(dplyr)
  source("script/functions.R", local = TRUE)
  test_dir <- tempfile("nspc-date-")
  dir.create(file.path(test_dir, "data", "tanaka_2026"), recursive = TRUE)
  old_dir <- getwd()
  on.exit({
    setwd(old_dir)
    unlink(test_dir, recursive = TRUE)
  })
  setwd(test_dir)
  data <- data.frame(
    SITEVISITID = 1, METHOD = "nSPC", REGION = "SAMOA", ISLAND = "Island",
    SEC_NAME = "Sector", REEF_ZONE = "Forereef", DEPTH_BIN = "Mid",
    OBS_YEAR = 2026L, DATE_ = as.POSIXct("0026-03-15", tz = "UTC"),
    LATITUDE = 1, LONGITUDE = 2, FISH_GROUP = "TEST", PRESENT = 1,
    DENSITY_M2 = 0.1, BIOMASS_G_M2 = 2, MEAN_DEPTH_M = 10
  )
  path <- "data/tanaka_2026/site_summary_SPECIES_I.parquet"
  arrow::write_parquet(data, path)
  result <- read_nspc_summary("I", "SAMOA")
  stopifnot(format(result$DATE_, "%Y-%m-%d", tz = "UTC") == "2026-03-15",
            result$DENSITY_M2 == 0.1, result$BIOMASS_G_M2 == 2)
  data$OBS_YEAR <- 2025L
  arrow::write_parquet(data, path)
  stopifnot(inherits(try(read_nspc_summary("I", "SAMOA"), silent = TRUE),
                     "try-error"))
  cat("SPC year correction and mismatch checks passed.\n")
}

test_nspc_dates()

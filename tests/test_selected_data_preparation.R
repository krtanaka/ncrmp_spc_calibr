test_selected_data_preparation <- function() {
  script_path <- normalizePath("script/3_prepare_calibrated_data.R", winslash = "/")
  functions_path <- normalizePath("script/functions.R", winslash = "/")
  env <- new.env(parent = globalenv())
  sys.source(functions_path, envir = env)
  test_dir <- tempfile("selected-data-test-")
  dir.create(file.path(test_dir, "script"), recursive = TRUE)
  dir.create(file.path(test_dir, "data"))
  dir.create(file.path(test_dir, "output", "calibr_df"), recursive = TRUE)
  file.copy(script_path, file.path(test_dir, "script", "3_prepare_calibrated_data.R"))
  writeLines(c(
    sprintf("source(%s, local = TRUE)", deparse(functions_path)),
    "read_nspc_summary <- function(...) readRDS('data/spc.rds')"
  ), file.path(test_dir, "script", "functions.R"))
  old_dir <- getwd()
  on.exit({
    setwd(old_dir)
    unlink(test_dir, recursive = TRUE)
  })
  setwd(test_dir)

  date <- as.POSIXct("2020-01-01", tz = "UTC")
  belt <- data.frame(SPECIES = "TEST", ISLAND = "Island", DEPTH = 10,
                     METHOD = "BLT", DATE_ = date, LATITUDE = 1, LONGITUDE = 3,
                     abund.site = 6, biom.site = 12)
  tow <- data.frame(SPECIES = "TEST", ISLAND = "Island", DEPTH = 10,
                    METHOD = "TOW", DATE_ = date, CENTROIDLAT = 1,
                    CENTROIDLON = 3, SIZE_10cm = "(20,30]", abund.segment = 8,
                    biom.segment = 16)
  spc <- data.frame(ISLAND = "Island", MEAN_DEPTH_M = 10, METHOD = "nSPC",
                    DATE_ = date, LATITUDE = 1, LONGITUDE = 3,
                    FISH_GROUP = "TEST", DENSITY_M2 = 1, BIOMASS_G_M2 = 2,
                    PRESENT = 1)
  saveRDS(belt, "data/belt.site.abund.size.20002009.MHI.rds")
  saveRDS(tow, "data/tow.segment.abund.size.20002017.MHI.rds")
  saveRDS(belt, "data/belt.site.biom.size.20002009.MHI.rds")
  saveRDS(tow, "data/tow.segment.biom.size.20002017.MHI.rds")
  saveRDS(spc, "data/spc.rds")
  belt_factor <- data.frame(PRES.GCF = log(2), POS.GCF = 2,
                            GCF.SOURCE = "Group-specific")
  tow_factor <- data.frame(PRES.GCF = log(3), POS.GCF = 4,
                           GCF.SOURCE = "Global")
  job <- list(var = "abund", region = "MHI", species = "TEST",
              script = normalizePath("script/3_prepare_calibrated_data.R"),
              output_root = "output",
              factors = list(belt = belt_factor, tow = tow_factor))
  result <- env$run_species_data_job(job)
  saved <- new.env(parent = emptyenv())
  load("output/calibr_df/calibr_TEST_abund_MHI.RData", envir = saved)
  stopifnot(result$status == "saved",
            identical(saved$calibration_factors, job$factors),
            result$belt_source == "Group-specific", result$tow_source == "Global",
            isTRUE(all.equal(saved$df$density[saved$df$method == "BLT"], 300)),
            isTRUE(all.equal(saved$df$density[saved$df$method == "TOW"], 200)),
            all(c("region", "island", "depth", "date_", "latitude", "longitude",
                  "species", "presence", "density", "method", "year", "month", "day") %in%
                  names(saved$df)))
  job$var <- "biom"
  result <- env$run_species_data_job(job)
  load("output/calibr_df/calibr_TEST_biom_MHI.RData", envir = saved)
  stopifnot(result$status == "saved",
            isTRUE(all.equal(saved$df$density[saved$df$method == "BLT"], 600)),
            isTRUE(all.equal(saved$df$density[saved$df$method == "TOW"], 400)),
            isTRUE(all.equal(saved$df$density[saved$df$method == "nSPC"], 200)))
  cat("Selected models and factors persist in downstream-compatible data.\n")
}

test_selected_data_preparation()

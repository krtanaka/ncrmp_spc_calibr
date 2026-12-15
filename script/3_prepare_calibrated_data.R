# Generate calibrated datasets for all species and regions.
# Run from the project root. Matching files in output/calibr_df are replaced.

library(readr)
library(lubridate)
library(dplyr)
library(boot)
source("script/functions.R", local = TRUE)

# Choose measurements and the number of parallel workers.
variables <- c("abund", "biom")
workers <- 2L  # Use 1 for sequential processing.
output_root <- Sys.getenv("CALIBR_OUTPUT_DIR", unset = "output")

# Run all regions. Progress and skipped species appear in the Console.
if (!exists(".data_job", inherits = FALSE)) {
  regions <- c("MHI", "SAMOA", "MARIAN", "NWHI", "PRIAs")
  batch_results <- list()
  for (var in variables) {
    for (region in regions) {
      message("\n", var, " - ", region)
      result <- run_all_species_data(var, region, workers, output_root)
      report_path <- file.path(output_root,
                               paste0("data_preparation_", var, "_", region, ".csv"))
      write.csv(result, report_path, row.names = FALSE)
      stale <- result$species[result$stale_output]
      if (length(stale)) {
        warning("Skipped species retain older datasets: ",
                paste(stale, collapse = ", "), call. = FALSE)
      }
      batch_results[[paste(var, region, sep = "_")]] <- result
    }
  }
  batch_results <- bind_rows(batch_results, .id = "dataset")
  print(table(batch_results$status))
}

# Prepare and save one species within each worker.
if (exists(".data_job", inherits = FALSE)) {
  var <- .data_job$var
  region <- .data_job$region
  species <- .data_job$species
  region_tag <- region
  calibration_factors <- .data_job$factors
  calibr_belt_pres <- calibration_factors$belt$PRES.GCF
  calibr_tow_pres <- calibration_factors$tow$PRES.GCF
  calibr_belt_pos <- calibration_factors$belt$POS.GCF
  calibr_tow_pos <- calibration_factors$tow$POS.GCF

  # Prepare belt transect observations.
  belt_data <- readRDS(paste0("data/belt.site.", var, ".size.20002009.", region, ".rds"))
  belt <- belt_data %>%
    filter(SPECIES == species) %>%
    group_by(ISLAND, DEPTH, METHOD, DATE_, LATITUDE, LONGITUDE, SPECIES) %>%
    summarise(DENSITY = sum(!!sym(paste0(var, ".site"))), .groups = "drop") %>%
    mutate(PRESENCE = inv.logit(logit(DENSITY > 0) - calibr_belt_pres),
           DENSITY = DENSITY / calibr_belt_pos)

  if (dim(belt)[1] == 0) {
    belt <- belt_data %>%
      group_by(ISLAND, DEPTH, METHOD, DATE_, LATITUDE, LONGITUDE) %>%
      summarise(SPECIES = species) %>%
      mutate(DENSITY = 0, PRESENCE = 0)
  }

  # Prepare towed diver observations.
  tow_data <- readRDS(paste0("data/tow.segment.", var, ".size.20002017.", region, ".rds")) %>%
    filter(CENTROIDLON != 0 & SIZE_10cm != "(40,50]")
  tow <- tow_data %>%
    filter(SPECIES == species) %>%
    mutate(LONGITUDE = CENTROIDLON, LATITUDE = CENTROIDLAT) %>%
    group_by(ISLAND, DEPTH, METHOD, DATE_, LATITUDE, LONGITUDE, SPECIES) %>%
    summarise(DENSITY = sum(!!sym(paste0(var, ".segment"))), .groups = "drop") %>%
    mutate(PRESENCE = inv.logit(logit(DENSITY > 0) - calibr_tow_pres),
           DENSITY = DENSITY / calibr_tow_pos)

  if (dim(tow)[1] == 0) {
    tow <- tow_data %>%
      mutate(LONGITUDE = CENTROIDLON, LATITUDE = CENTROIDLAT) %>%
      group_by(ISLAND, DEPTH, METHOD, DATE_, LATITUDE, LONGITUDE) %>%
      summarise(SPECIES = species) %>%
      mutate(DENSITY = 0, PRESENCE = 0)
  }

  # Prepare stationary point count observations.
  spc_density <- if (var == "abund") "DENSITY_M2" else "BIOMASS_G_M2"
  spc_data <- read_nspc_summary(
    "I", region,
    columns = c("ISLAND", "METHOD", "DATE_", "LATITUDE", "LONGITUDE",
                "FISH_GROUP", "MEAN_DEPTH_M", "PRESENT", spc_density)
  )
  spc <- spc_data %>%
    filter(FISH_GROUP == species) %>%
    transmute(
      ISLAND, DEPTH = MEAN_DEPTH_M, METHOD, DATE_, LATITUDE, LONGITUDE,
      SPECIES = FISH_GROUP, DENSITY = .data[[spc_density]],
      PRESENCE = as.integer(PRESENT)
    )

  if (dim(spc)[1] == 0) {
    spc <- spc_data %>%
      distinct(ISLAND, DEPTH = MEAN_DEPTH_M, METHOD, DATE_, LATITUDE, LONGITUDE) %>%
      mutate(SPECIES = species, DENSITY = 0, PRESENCE = 0)
  }

  # Combine and save the calibrated observations.
  df = rbind(spc, belt, tow)
  df$region = region

  df = df %>% rename_all(tolower)

  df_tow_blt <- df %>%
    filter(method != "nSPC") %>%
    mutate(density = density * presence)

  df_spc = df %>% filter(method == "nSPC")

  df_nSPC_BLT_TOW = rbind(df_spc, df_tow_blt) %>%
    group_by(region, island, depth, date_, latitude, longitude, species) %>%
    summarize(presence = mean(presence, na.rm = T),
              density = mean(density, na.rm = T)) %>%
    mutate(method = "nSPC_BLT_TOW")

  df <- rbind(df_spc, df_tow_blt, df_nSPC_BLT_TOW) %>%
    mutate(year = year(date_),
           month = month(date_),
           day = day(date_),
           longitude = ifelse(longitude < 0, longitude + 360, longitude),
           density = density * 100)

  output_file <- file.path(.data_job$output_root, "calibr_df",
                           paste0("calibr_", species, "_", var, "_", region_tag, ".RData"))
  save(df, calibration_factors, file = output_file)
}

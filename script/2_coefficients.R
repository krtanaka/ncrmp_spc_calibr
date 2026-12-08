# 1. Load packages and settings ----
library(dplyr)
library(ggplot2)
library(readr)
library(tidyr)
library(readr)
library(tidyverse)
library(patchwork)

source("script/functions.R", local = TRUE)
species_selection <- "all" # NULL: default list; "all": every group; or c("APVI", "CAME")
workers <- 8L # Use 1 for sequential execution.

# METHOD: Sampling method used.

# GCF.PRES: Gear calibration factor for presence-absence data.

# Convert probability of observation of secondary method following this equation: 
# Prob_M1 = inv.logit(logit(Prob_M2) - GCF.PRES))

# GCF.PRES_2.5: Lower bound of 95% probability interval of GCF.PRES.
# GCF.PRES_97.5: Upper bound of 95% probability interval of GCF.PRES.
# GCF.POS: Gear calibration factor for positive-only data. 

# Convert abundance metric of positive-only data for secondary method following this equation: 
# Abund_M1 = Abund_M2 / GCF.POS

# GCF.POS_2.5: Lower bound of 95% probability interval of GCF.PRES.
# GCF.POS_97.5: Upper bound of 95% probability interval of GCF.PRES.

# PRES: Probability of observing a specific species for each method in the provided dataset.
# PRES.CAL: Calibrated probability of observing a species by method (used as a check on the success of the standardization procedure).

# POS: Abundance of a specific species for each method.
# POS.CAL: Calibrated abundance of a specific species for each method (used as a check on the success of the standardization procedure).

# OPUE: Observation Per Unit Effort obtained by multiplying prob. of sighting and abundance (PRES x POS) in provided data set.
# OPUE.CAL: Observation Per Unit Effort obtained by multiplying calibrated prob. of sighting and abundance (PRES.CAL x POS.CAL) in provided data set.

# 2. Read calibration summaries ----
folders <- list.dirs(path = "output", full.names = T, recursive = F)
folders <- folders[grepl("^spc_(belt|tow)_", basename(folders))]

df_list <- vector("list", length(folders))
for (i in seq_along(folders)) {
  file_path <- file.path(folders[i], "summary_table.csv")
  if (file.exists(file_path)) {
    df_list[[i]] <- read.csv(file_path)
  } else {
    message(paste("File not found:", file_path))
  }
}

names(df_list) <- basename(folders)
all_coefficients <- bind_rows(df_list, .id = "folder") %>%
  separate(folder, into = c("spc", "belt_tow", "var", "region", "model"), sep = "_") %>%
  rename_all(tolower)

# 3. Select species ----
species = c(
  "APXA",
  "APVI",
  "ACLI",
  "ACNC",
  "CAME",
  "CEAR",
  "MOGR",
  "NALI",
  "SCSC",
  "LUFU",
  "LUKA",
  "CEAR")

requested_species <- if (interactive()) {
  species_selection
} else {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args)) args else species_selection
}
if ("all" %in% requested_species) {
  if (length(requested_species) != 1L) {
    stop("'all' cannot be combined with species codes.", call. = FALSE)
  }
  species <- all_coefficients %>%
    filter(model == "GLM", !is.na(group), nzchar(group)) %>%
    pull(group) %>%
    unique() %>%
    sort()
  if (!length(species)) {
    stop("No species found in GLM calibration summaries.", call. = FALSE)
  }
} else if (length(requested_species)) {
  unknown_species <- setdiff(requested_species, species)
  if (length(unknown_species)) {
    stop("Unknown species: ", paste(unknown_species, collapse = ", "))
  }
  species <- unique(requested_species)
}

# 4. Run plots and inspect results ----
plot_results <- run_coefficient_plots(species, all_coefficients, workers)
print(table(plot_results$status))

library(dplyr)
library(ggplot2)
library(readr)
library(tidyr)
library(readr)
library(tidyverse)
library(patchwork)

# 1. RStudio settings ----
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

read_summary_table <- function(folder_path) {
  file_path <- file.path(folder_path, "summary_table.csv")
  if (file.exists(file_path)) {
    df <- read.csv(file_path)
    return(df)
  } else {
    message(paste("File not found:", file_path))
    return(NULL)
  }
}

df_list <- lapply(folders, read_summary_table)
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

# 4. Define plotting and parallel runner ----
plot_coefficient <- function(job) {
  species <- job$species
  species_coefficients <- job$coefficients
  pres_coefficients <- species_coefficients %>%
    filter(is.finite(gcf.pres))
  pos_coefficients <- species_coefficients %>%
    filter(is.finite(gcf.pos))

  if (!nrow(pres_coefficients) || !nrow(pos_coefficients)) {
    return(data.frame(species = species, status = "skipped", path = NA_character_))
  }

  p1 <- pres_coefficients %>%
    ggplot(aes(region, gcf.pres, color = var)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50",
               inherit.aes = FALSE) +
    geom_point(position = position_dodge(width = 0.3), size = 2) +
    geom_errorbar(aes(ymin = gcf.pres_2.5, ymax = gcf.pres_95),
                  position = position_dodge(width = 0.3), width = 0,
                  show.legend = FALSE) +
    facet_wrap(~belt_tow, scales = "free") + 
    scale_color_discrete(species) +
    labs(x = "", y = "Presence factor (logit scale)") +
    theme(legend.position = "top")
  
  p2 <- pos_coefficients %>%
    ggplot(aes(region, gcf.pos, color = var)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50",
               inherit.aes = FALSE) +
    geom_point(position = position_dodge(width = 0.3), size = 2, show.legend = F) +
    geom_errorbar(aes(ymin = gcf.pos_2.5, ymax = gcf.pos_95),
                  position = position_dodge(width = 0.3), width = 0,
                  show.legend = FALSE) +
    facet_wrap(~belt_tow, scales = "free") + 
    scale_color_discrete(species) +
    labs(x = "", y = "Positive-only abundance factor")
  
  combined <- p1 / p2 +
    plot_annotation(
      title = paste("Gear calibration factors:", species),
      subtitle = paste(
        "BLT/TOW estimates are standardized to nSPC within each region.",
        "Colors distinguish abundance and biomass."
      ),
      caption = paste(
        "Presence: subtract GCF.PRES on the logit scale.",
        "Positive-only abundance: divide by GCF.POS.",
        "Points are GLM estimates; bars show 95% intervals.",
        "Dashed lines mark no adjustment (0 for presence, 1 for abundance)."
      ),
      theme = theme(
        plot.title = element_text(face = "bold", size = 15),
        plot.subtitle = element_text(size = 10.5, colour = "grey30"),
        plot.caption = element_text(size = 9, colour = "grey40", hjust = 0)
      )
    )
  
  ggsave(job$path,
         plot = combined, height = 10, width = 10, units = "in")

  data.frame(species = species, status = "saved", path = job$path)
}

run_coefficient_plots <- function(species, all_coefficients, workers = 1L) {
  if (!is.numeric(workers) || length(workers) != 1L || is.na(workers) ||
      !is.finite(workers) || workers < 1 || workers != floor(workers)) {
    stop("workers must be a positive whole number.", call. = FALSE)
  }
  species <- unique(species)
  if (!length(species)) {
    stop("No species selected for coefficient plots.", call. = FALSE)
  }
  workers <- as.integer(min(workers, length(species)))
  output_dir <- normalizePath("output/plot", mustWork = TRUE)
  coefficients <- all_coefficients %>%
    filter(model == "GLM", method != "1_nSPC")
  jobs <- lapply(species, function(group) {
    list(species = group,
         coefficients = coefficients[coefficients$group == group, ],
         path = file.path(output_dir, paste0("coef_", group, ".png")))
  })

  cluster <- NULL
  if (workers > 1L) {
    cluster <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterEvalQ(cluster, {
      suppressPackageStartupMessages({
        library(dplyr)
        library(ggplot2)
        library(patchwork)
      })
      NULL
    })
  }

  message("Processing ", length(jobs), " species with ", workers, " worker(s).")
  progress <- txtProgressBar(min = 0, max = length(jobs), style = 3)
  on.exit(close(progress), add = TRUE)
  results <- vector("list", length(jobs))
  for (start in seq.int(1L, length(jobs), by = workers)) {
    indices <- seq.int(start, min(start + workers - 1L, length(jobs)))
    batch <- if (is.null(cluster)) {
      lapply(jobs[indices], plot_coefficient)
    } else {
      parallel::parLapply(cluster, jobs[indices], plot_coefficient)
    }
    results[indices] <- batch
    for (i in seq_along(batch)) {
      result <- batch[[i]]
      if (result$status == "skipped") {
        message("[", indices[i], "/", length(jobs), "] Skipping ", result$species,
                ": no finite presence and positive-only coefficients.")
      } else {
        message("[", indices[i], "/", length(jobs), "] Saved ", result$species)
      }
    }
    setTxtProgressBar(progress, max(indices))
    flush.console()
  }
  bind_rows(results)
}

# 5. Run plots and inspect results ----
plot_results <- run_coefficient_plots(species, all_coefficients, workers)
print(table(plot_results$status))

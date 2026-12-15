read_nspc_summary <- function(obs_set, region = NULL, columns = NULL) {
  if (!obs_set %in% c("I", "IUN")) {
    stop("Supported nSPC observation sets are I and IUN.", call. = FALSE)
  }

  path <- file.path(
    "data", "tanaka_2026",
    paste0("site_summary_SPECIES_", obs_set, ".parquet")
  )
  if (!file.exists(path)) {
    stop("Missing nSPC summary input: ", path, call. = FALSE)
  }

  dataset <- arrow::open_dataset(path, format = "parquet")
  available <- dataset$schema$names
  required <- c(
    "SITEVISITID", "METHOD", "REGION", "ISLAND", "SEC_NAME",
    "REEF_ZONE", "DEPTH_BIN", "OBS_YEAR", "DATE_", "LATITUDE",
    "LONGITUDE", "FISH_GROUP", "PRESENT", "DENSITY_M2",
    "BIOMASS_G_M2", "MEAN_DEPTH_M"
  )
  missing <- setdiff(required, available)
  if (length(missing)) {
    stop("Missing columns in ", path, ": ", paste(missing, collapse = ", "),
         call. = FALSE)
  }

  requested_columns <- if (is.null(columns)) required else columns
  missing <- setdiff(requested_columns, available)
  if (length(missing)) {
    stop("Missing requested columns in ", path, ": ",
         paste(missing, collapse = ", "), call. = FALSE)
  }

  read_columns <- unique(c(requested_columns, "OBS_YEAR", "DATE_"))
  query <- dataset
  if (!is.null(region)) {
    query <- dplyr::filter(query, REGION == !!region)
  }
  query <- dplyr::select(query, dplyr::all_of(read_columns))
  result <- dplyr::collect(query)

  if (!nrow(result)) {
    stop("No nSPC summary rows found for ", obs_set,
         if (!is.null(region)) paste0(" in ", region), call. = FALSE)
  }

  required_values <- intersect(
    c("SITEVISITID", "OBS_YEAR", "FISH_GROUP", "METHOD", "REGION",
      "ISLAND", "REEF_ZONE", "DEPTH_BIN", "DATE_", "LATITUDE",
      "LONGITUDE", "MEAN_DEPTH_M", "PRESENT", "DENSITY_M2",
      "BIOMASS_G_M2"),
    names(result)
  )
  for (column in required_values) {
    values <- result[[column]]
    if (anyNA(values)) {
      stop("Missing values in ", column, " in ", path, call. = FALSE)
    }
    if (column %in% c("SITEVISITID", "OBS_YEAR", "LATITUDE", "LONGITUDE",
                      "MEAN_DEPTH_M", "DENSITY_M2", "BIOMASS_G_M2") &&
        any(!is.finite(values))) {
      stop("Non-finite values in ", column, " in ", path, call. = FALSE)
    }
    if (is.character(values) && any(!nzchar(trimws(values)))) {
      stop("Empty values in ", column, " in ", path, call. = FALSE)
    }
  }

  date_parts <- as.POSIXlt(result$DATE_, tz = "UTC")
  date_year <- date_parts$year + 1900L
  mismatch <- date_year != result$OBS_YEAR
  if (any(mismatch)) {
    recoverable <- date_year[mismatch] == 26L &
      result$OBS_YEAR[mismatch] == 2026L
    if (any(!recoverable)) {
      stop("DATE_ year does not match OBS_YEAR in ", path, call. = FALSE)
    }
    date_parts$year[mismatch] <- result$OBS_YEAR[mismatch] - 1900L
    result$DATE_ <- as.POSIXct(date_parts, tz = "UTC")
  }

  if ("PRESENT" %in% names(result) &&
      any(!result$PRESENT %in% c(0, 1))) {
    stop("Invalid presence values in ", path, call. = FALSE)
  }
  for (column in intersect(c("DENSITY_M2", "BIOMASS_G_M2"), names(result))) {
    if (any(result[[column]] < 0)) {
      stop("Negative values in ", column, " in ", path, call. = FALSE)
    }
  }

  internal_columns <- setdiff(c("OBS_YEAR", "DATE_"), requested_columns)
  result[internal_columns] <- NULL
  result
}

check_rows <- function(dat, invalid, label) {
  if (any(invalid)) {
    stop(label, ": ", sum(invalid), " invalid rows; example SITEVISITID(s): ",
         paste(head(unique(dat$SITEVISITID[invalid]), 5), collapse = ", "),
         call. = FALSE)
  }
}

preserve_factor <- function(values, reference) {
  values <- as.character(values)
  new_levels <- sort(setdiff(unique(values[!is.na(values)]), levels(reference)))
  factor(values, levels = c(levels(reference), new_levels),
         ordered = is.ordered(reference))
}

spc_calibr = function(var, region, model, groups = calibr_groups,
                      prepare_only = FALSE) {
  if (!var %in% c("abund", "biom")) stop("Unsupported metric: ", var)
  if (!region %in% c("MHI", "MARIAN", "NWHI", "PRIAs", "SAMOA")) {
    stop("Unsupported region: ", region)
  }
  if (!model %in% c("GLM", "GLMM")) stop("Unsupported model: ", model)

  # belt transect data
  belt <- readRDS(paste0("data/belt.site.", var, ".size.20002009.", region, ".rds")) %>%
    filter(SIZE_10cm != "(0,10]" & SIZE_10cm != "(10,20]") %>%
    group_by(SITEVISITID, SPECIES, METHOD, OBS_YEAR, ISLAND, REEF_ZONE, DEPTH_BIN, LATITUDE, LONGITUDE, DATE_, n.transect) %>%
    summarise(DENSITY = sum(!!sym(paste0(var, ".site")))) %>%
    mutate(PRESENCE = as.integer(DENSITY > 0),
           BLOCK = paste(ISLAND, DEPTH_BIN, REEF_ZONE, sep = "."),
           # BLOCK = paste(OBS_YEAR, ISLAND, DEPTH_BIN, REEF_ZONE, sep = "."),
           GROUP = SPECIES
    ) %>%
    mutate(
      DENSITY = DENSITY/n.transect,
      PRESENCE = PRESENCE/n.transect,
    ) %>%
    ungroup() %>%
    select(DATE_, LATITUDE, LONGITUDE, ISLAND, BLOCK, GROUP, METHOD, DENSITY, PRESENCE)

  # towed diver data
  tow = readRDS(paste0("data/tow.segment.", var, ".size.20002017.", region, ".rds")) %>%
    subset(CENTROIDLON != 0 & SIZE_10cm != "(40,50]") %>%
    mutate(DEPTH_BIN = case_when(
      DEPTH >= 0  & DEPTH <= 6 ~ "Shallow",
      DEPTH > 6  & DEPTH <= 18 ~ "Mid",
      DEPTH > 18 ~ "Deep",
      TRUE ~ ""),
      LONGITUDE = CENTROIDLON,
      LATITUDE = CENTROIDLAT) %>%
    group_by(TOWID, SEGMENTID, SPECIES, METHOD, OBS_YEAR, ISLAND, REEF_ZONE, DEPTH_BIN, LATITUDE, LONGITUDE, DATE_) %>%
    summarise(DENSITY = sum(!!sym(paste0(var, ".segment")))) %>%
    mutate(
      PRESENCE = as.integer(DENSITY > 0),
      BLOCK = paste(ISLAND, DEPTH_BIN, REEF_ZONE, sep = "."),
      # BLOCK = paste(OBS_YEAR, ISLAND, DEPTH_BIN, REEF_ZONE, sep = "."),
      GROUP = SPECIES
    ) %>%
    ungroup() %>%
    group_by(TOWID) %>%
    mutate(
      unique_segment_count = n_distinct(SEGMENTID),
      DENSITY = DENSITY/unique_segment_count,
      PRESENCE = PRESENCE/unique_segment_count) %>%
    ungroup() %>%
    select(DATE_, LATITUDE, LONGITUDE, ISLAND, BLOCK, GROUP, METHOD, DENSITY, PRESENCE)

  # Use the I-only summary because it is the calibration reference dataset.
  spc_density <- if (var == "abund") "DENSITY_M2" else "BIOMASS_G_M2"
  spc <- read_nspc_summary(
    "I", region,
    columns = c("METHOD", "ISLAND", "REEF_ZONE", "DEPTH_BIN", "DATE_",
                "LATITUDE", "LONGITUDE", "FISH_GROUP", "PRESENT",
                spc_density)
  ) %>%
    transmute(
      DATE_, LATITUDE, LONGITUDE, ISLAND,
      BLOCK = paste(ISLAND, DEPTH_BIN, REEF_ZONE, sep = "."),
      GROUP = FISH_GROUP, METHOD,
      DENSITY = .data[[spc_density]],
      PRESENCE = as.numeric(PRESENT)
    )

  calibr = c("spc_belt", "spc_tow")
  if (!is.null(method_filter)) {
    calibr <- paste0("spc_", method_filter)
  }

  prepared <- list()
  for (c in 1:length(calibr)) {

    # c = 2

    if (calibr[c] == "spc_belt") set = rbind(spc, belt)
    if (calibr[c] == "spc_tow") set = rbind(spc, tow)

    if (!is.null(groups)) {
      set <- set %>% filter(GROUP %in% groups)
      if (!nrow(set)) {
        stop("No calibration records found for: ",
             paste(groups, collapse = ", "), call. = FALSE)
      }
    }

    if (prepare_only) {
      island <- trimws(as.character(set$ISLAND))
      if (anyNA(island) || any(!nzchar(island)) || anyNA(set$DATE_)) {
        stop("Cannot assign holdout units: island or date is missing.", call. = FALSE)
      }
      holdout <- paste(island, as.Date(set$DATE_), sep = "|")
    }
    set$REP <- sprintf("%04d", as.numeric(factor(paste(set$LATITUDE, set$LONGITUDE, set$DATE_, sep = "_"))))
    set$REP = as.integer(set$REP)
    set = set[,c("BLOCK", "REP", "GROUP", "METHOD", "DENSITY", "PRESENCE")]
    set[] <- lapply(set, trimws)
    set$DENSITY = as.numeric(set$DENSITY)
    set$PRESENCE = as.numeric(set$PRESENCE)

    if (prepare_only) {
      set$HOLDOUT <- holdout
      prepared[[calibr[c]]] <- set
      next
    }

    warnings <- character()
    if (exists("calibr_workers", inherits = TRUE)) {
      seed <- calibration_seed(var, region, model, calibr[c])
      set.seed(seed)
      results <- withCallingHandlers(
        run_calibr_bounded(set, model, calibr_workers),
        warning = function(w) warnings <<- c(warnings, conditionMessage(w))
      )
    } else {
      results <- run_calibr(set, std_method = "nSPC", stat_model = model)
    }

    outdir <- file.path(output_root, paste0(calibr[c], "_", var, "_", region, "_", model))
    if (!file.exists(outdir)) dir.create(outdir)
    if (is.null(groups)) {
      export_results(results, outdir = outdir)
    } else {
      local({
        temp_dir <- tempfile("calibr-export-")
        dir.create(temp_dir)
        on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
        export_results(results, outdir = temp_dir)

        for (filename in c("summary_table.csv", "REP_summary.csv")) {
          old_path <- file.path(outdir, filename)
          new_path <- file.path(temp_dir, filename)
          if (!file.exists(old_path) || !file.exists(new_path)) {
            stop("Missing calibration export: ", old_path, " or ", new_path,
                 call. = FALSE)
          }

          old_lines <- readLines(old_path)
          new_lines <- readLines(new_path)
          if (!identical(old_lines[1], new_lines[1])) {
            stop("Mismatched headers in calibration export: ", filename,
                 call. = FALSE)
          }

          for (group in groups) {
            old_rows <- which(startsWith(old_lines, paste0('"', group, '",')))
            new_rows <- which(startsWith(new_lines, paste0('"', group, '",')))
            if (!length(old_rows) || !length(new_rows)) {
              stop("Missing calibration rows for ", group, " in ", filename,
                   call. = FALSE)
            }
            if (length(old_rows) == length(new_rows)) {
              old_lines[old_rows] <- new_lines[new_rows]
            } else {
              first_old_row <- min(old_rows)
              insert_at <- if (first_old_row > 1L) {
                sum(!startsWith(old_lines[seq_len(first_old_row - 1L)],
                                paste0('"', group, '",')))
              } else {
                0L
              }
              old_lines <- old_lines[-old_rows]
              old_lines <- append(old_lines, new_lines[new_rows], after = insert_at)
            }
          }
          writeLines(old_lines, old_path, useBytes = TRUE)
        }

        old_path <- file.path(outdir, "reeffish_grouped.Rds")
        new_path <- file.path(temp_dir, "reeffish_grouped.Rds")
        if (!file.exists(old_path) || !file.exists(new_path)) {
          stop("Missing grouped calibration export: ", old_path, " or ", new_path,
               call. = FALSE)
        }
        old_results <- readRDS(old_path)
        new_results <- readRDS(new_path)
        for (group in groups) {
          if (is.null(new_results[[group]])) {
            stop("Missing grouped calibration results for ", group, call. = FALSE)
          }
          old_results[[group]] <- new_results[[group]]
        }
        saveRDS(old_results, old_path)
      })
    }

    if (exists("calibr_workers", inherits = TRUE)) {
      provenance <- calibration_provenance(var, region, model, calibr[c], seed,
                                           calibr_workers, warnings, groups)
      provenance_path <- if (is.null(groups)) "run_provenance.rds" else
        paste0("run_provenance_", paste(groups, collapse = "_"), ".rds")
      saveRDS(provenance, file.path(outdir, provenance_path))
    }

  }

  if (prepare_only) return(prepared)
}

run_calibration <- function(var, region, model) {
  if (!is.null(metric_filter) && var != metric_filter) return(invisible(NULL))
  if (!is.null(region_filter) && region != region_filter) return(invisible(NULL))
  if (!is.null(model_filter) && model != model_filter) return(invisible(NULL))
  spc_calibr(var, region, model)
}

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

prep_map_bins <- function(pdat) {
  cap <- quantile(pdat$density, 0.99, na.rm = TRUE)
  pdat <- pdat %>% mutate(density_c = pmin(density, cap))
  brks <- signif(quantile(pdat$density_c, c(.10, .25, .50, .75, .90, .98), na.rm = TRUE), 2)
  brks <- sort(unique(c(0, pmin(brks, cap), cap)))
  if (length(brks) < 3) brks <- sort(unique(c(0, pretty(c(0, cap), n = 4), cap)))
  accuracy <- 10^floor(log10(min(diff(brks))))

  bin_labs <- paste0(
    scales::number(brks[-length(brks)], accuracy = accuracy), "–",
    scales::number(brks[-1], accuracy = accuracy)
  )

  pdat$density_bin <- cut(pdat$density_c, breaks = brks, include.lowest = TRUE, labels = bin_labs)
  lv <- levels(pdat$density_bin)

  list(
    dat = pdat,
    levels = lv,
    fill_vals = setNames(viridisLite::magma(length(lv), direction = -1), lv),
    size_vals = setNames(seq(2.2, 9.2, length.out = length(lv)), lv),
    cap = cap
  )
}

facet_dims <- function(n_panels, ncol, panel_w = 3.7, panel_h = 2.8) {
  nrow <- ceiling(n_panels / ncol)
  c(width = max(6, 2 + panel_w * ncol), height = max(4.8, 1.8 + panel_h * nrow))
}

longitude_labels <- function(x) {
  values <- ifelse(x > 180, 360 - x, x)
  paste0(scales::label_number()(values), ifelse(x > 180, "°W", "°E"))
}

coast_for_extent <- function(xlim, ylim) {
  previous_s2 <- sf::sf_use_s2()
  on.exit(suppressMessages(sf::sf_use_s2(previous_s2)))
  suppressMessages(sf::sf_use_s2(FALSE))
  intervals <- list(c(max(0, xlim[1]), min(180, xlim[2])),
                    c(max(180, xlim[1]), min(360, xlim[2])))
  pieces <- lapply(seq_along(intervals), function(i) {
    interval <- intervals[[i]]
    if (interval[1] >= interval[2]) return(NULL)
    if (i == 2L) interval <- interval - 360
    bbox <- sf::st_bbox(c(xmin = interval[1], ymin = ylim[1],
                          xmax = interval[2], ymax = ylim[2]),
                        crs = sf::st_crs(4326))
    clipped <- suppressMessages(sf::st_crop(coast, bbox))
    if (!length(clipped)) return(NULL)
    polygons <- if (inherits(clipped, c("sfc_GEOMETRY", "sfc_GEOMETRYCOLLECTION"))) {
      sf::st_collection_extract(clipped, "POLYGON")
    } else {
      clipped
    }
    if (!length(polygons)) return(NULL)
    polygons <- sf::st_cast(polygons, "MULTIPOLYGON")
    coords <- as.data.frame(sf::st_coordinates(polygons))
    coords %>% transmute(
      longitude = ifelse(X < 0, X + 360, X), latitude = Y,
      group = paste(i, L3, L2, sep = "-"),
      subgroup = paste(i, L3, L2, L1, sep = "-")
    )
  })
  if (all(vapply(pieces, is.null, logical(1)))) {
    return(data.frame(longitude = numeric(), latitude = numeric(),
                      group = character(), subgroup = character()))
  }
  bind_rows(pieces)
}

coast_by_island <- function(data) {
  if (anyNA(data$island) || any(!nzchar(data$island)) ||
      any(!is.finite(data$longitude)) || any(!is.finite(data$latitude))) {
    stop("Island maps require valid island names and coordinates.", call. = FALSE)
  }
  pieces <- lapply(sort(unique(data$island)), function(island_name) {
    sites <- data %>% filter(island == island_name)
    x <- range(sites$longitude)
    y <- range(sites$latitude)
    land <- coast_for_extent(x + c(-1, 1) * max(diff(x) * 0.1, 0.02),
                             y + c(-1, 1) * max(diff(y) * 0.1, 0.02))
    land$island <- rep(island_name, nrow(land))
    land
  })
  bind_rows(pieces)
}

calibration_input_fingerprints <- function(var, region) {
  paths <- c(
    file.path("data", paste0("belt.site.", var, ".size.20002009.", region, ".rds")),
    file.path("data", paste0("tow.segment.", var, ".size.20002017.", region, ".rds")),
    file.path("data", "tanaka_2026", "site_summary_SPECIES_I.parquet"),
    file.path("script", "functions.R"),
    file.path("script", "calibration_model_selection.R")
  )
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    stop("Missing calibration comparison input: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  tools::md5sum(paths)
}

run_species_data_job <- function(job) {
  env <- new.env(parent = globalenv())
  env$.data_job <- job
  warnings <- character()
  tryCatch(
    withCallingHandlers(
      sys.source(job$script, envir = env),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      stop("Data preparation failed for ", job$species, " in ", job$region,
           ": ", conditionMessage(e),
           call. = FALSE)
    }
  )
  data.frame(species = job$species, status = "saved", reason = "",
             belt_source = job$factors$belt$GCF.SOURCE,
             tow_source = job$factors$tow$GCF.SOURCE,
             warnings = paste(unique(warnings), collapse = "\n"))
}

calibr_glmm_factor <- function(summary, group, method) {
  rows <- summary[summary$GROUP == group, , drop = FALSE]
  if (!nrow(rows)) return(list(factor = NULL, reason = "factor missing"))
  methods <- c("1_nSPC", if (method == "belt") "2_BLT" else "2_TOW")
  if (any(!rows$METHOD %in% methods) || anyDuplicated(rows$METHOD)) {
    return(list(factor = NULL, reason = "unexpected or duplicate method rows"))
  }
  fields <- c("PRES.GCF", "POS.GCF", "GCF.SOURCE")
  if (nrow(rows) > 1L &&
      any(vapply(rows[fields], function(x) length(unique(x)) != 1L, logical(1)))) {
    return(list(factor = NULL, reason = "conflicting factors"))
  }
  factor <- rows[1L, fields, drop = FALSE]
  if (!is.numeric(factor$PRES.GCF) || !is.numeric(factor$POS.GCF) ||
      !is.finite(factor$PRES.GCF) || !is.finite(factor$POS.GCF) ||
      factor$POS.GCF <= 0 || is.na(factor$GCF.SOURCE) ||
      !nzchar(factor$GCF.SOURCE)) {
    return(list(factor = NULL, reason = "factor missing or invalid"))
  }
  list(factor = factor, reason = "")
}

run_all_species_data <- function(var, region, workers = 2L,
                                 output_root = "output") {
  if (length(var) != 1L || is.na(var) || !var %in% c("abund", "biom")) {
    stop("Choose 'abund' or 'biom' for var.", call. = FALSE)
  }
  if (length(region) != 1L || is.na(region) ||
      !region %in% c("MHI", "MARIAN", "NWHI", "PRIAs", "SAMOA")) {
    stop("Choose a supported region.", call. = FALSE)
  }
  if (!is.numeric(workers) || length(workers) != 1L || is.na(workers) ||
      !is.finite(workers) || workers < 1 || workers != floor(workers)) {
    stop("workers must be a positive whole number.", call. = FALSE)
  }
  script <- normalizePath("script/3_prepare_calibrated_data.R", mustWork = TRUE)
  data_dir <- file.path(output_root, "calibr_df")
  if (!dir.exists(data_dir) && !dir.create(data_dir, recursive = TRUE)) {
    stop("Cannot create output directory: ", data_dir, call. = FALSE)
  }
  summaries <- lapply(c("belt", "tow"), function(method) {
    directory <- file.path(output_root, paste0("spc_", method, "_", var, "_",
                                               region, "_GLMM"))
    path <- file.path(directory, "summary_table.csv")
    data <- read.csv(path, stringsAsFactors = FALSE)
    if (!all(c("GROUP", "METHOD", "PRES.GCF", "POS.GCF", "GCF.SOURCE") %in%
             names(data))) {
      stop("Missing GLMM summary columns in ", path, call. = FALSE)
    }
    inventory <- readRDS(file.path(directory, "reeffish_grouped.Rds"))
    if (!is.list(inventory) || is.null(names(inventory))) {
      stop("Invalid group inventory in ", directory, call. = FALSE)
    }
    list(data = data, species = union(as.character(data$GROUP), names(inventory)))
  })
  names(summaries) <- c("belt", "tow")
  species <- sort(unique(unlist(lapply(summaries, function(x) x$species))))
  if (!length(species) || anyNA(species) ||
      any(!grepl("^[A-Za-z0-9_]+$", species))) {
    stop("Invalid or missing group names in GLMM summaries.", call. = FALSE)
  }
  jobs <- lapply(species, function(group) {
    reasons <- character()
    factors <- list()
    for (method in names(summaries)) {
      result <- calibr_glmm_factor(summaries[[method]]$data, group, method)
      if (nzchar(result$reason)) {
        reasons <- c(reasons, paste(method, result$reason))
      } else {
        factors[[method]] <- result$factor
      }
    }
    list(species = group, var = var, region = region, script = script,
         factors = factors, output_root = output_root,
         reason = paste(reasons, collapse = "; "))
  })
  workers <- as.integer(min(workers, length(jobs)))
  cluster <- NULL
  if (workers > 1L) {
    cluster <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
  }
  message("Processing ", length(jobs), " species with ", workers, " worker(s).")
  progress <- txtProgressBar(min = 0, max = length(jobs), style = 3)
  on.exit(close(progress), add = TRUE)
  results <- vector("list", length(jobs))
  for (start in seq.int(1L, length(jobs), by = workers)) {
    indices <- seq.int(start, min(start + workers - 1L, length(jobs)))
    batch <- jobs[indices]
    ready <- which(vapply(batch, function(job) !nzchar(job$reason), logical(1)))
    batch_results <- lapply(batch, function(job) {
      data.frame(species = job$species, status = "skipped", reason = job$reason,
                 belt_source = if (is.null(job$factors$belt)) NA_character_ else
                   job$factors$belt$GCF.SOURCE,
                 tow_source = if (is.null(job$factors$tow)) NA_character_ else
                   job$factors$tow$GCF.SOURCE,
                 warnings = "")
    })
    if (length(ready)) {
      completed <- if (is.null(cluster)) {
        lapply(batch[ready], run_species_data_job)
      } else {
        parallel::parLapply(cluster, batch[ready], run_species_data_job)
      }
      batch_results[ready] <- completed
    }
    results[indices] <- batch_results
    for (i in seq_along(batch_results)) {
      result <- batch_results[[i]]
      message("[", indices[i], "/", length(jobs), "] ", result$status, " ",
              result$species, if (nzchar(result$reason)) paste0(": ", result$reason))
      if (nzchar(result$warnings)) {
        message("Warnings for ", result$species, ":\n", result$warnings)
      }
    }
    setTxtProgressBar(progress, max(indices))
    flush.console()
  }
  result <- do.call(rbind, results)
  result$stale_output <- result$status == "skipped" & file.exists(
    file.path(data_dir,
              paste0("calibr_", result$species, "_", var, "_", region, ".RData"))
  )
  result
}

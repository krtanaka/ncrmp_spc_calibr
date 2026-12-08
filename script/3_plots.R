# Open the project in RStudio, then run this script from the top.
# Change the three choices below to select the fish, region, and measurement.
# Run the setup and data preparation sections before making the plots.
# You can then run the plot sections in order, or choose the ones you need.
# To make a different set of plots, change and run the choices, then run
# data preparation again. Plots are saved in output/plot; matching files are replaced.

# 1. Load packages and data tools ------------------------------------------
# Clear objects from the RStudio environment.
rm(list = ls())

library(readr)
library(lubridate)
library(colorRamps)
library(ggplot2)
library(dplyr)
library(boot)
library(scales)
library(patchwork)

source("script/nspc_summary.R")

# 2. Choose what to plot ---------------------------------------------------
var <- "abund"     # "abund" for abundance, or "biom" for biomass
region <- "SAMOA"    # "MHI", "MARIAN", "NWHI", "PRIAs", or "SAMOA"
species <- "APVI"  # Choose one code from the list below

# Species codes:
# ACLI, ACNC, APVI, APXA, CAIG, CALU, CAME, CEAR, LERU
# LUBO, LUFU, LUKA, MOGR, NALI, NAUN, SCLY, SCSC, VALO

if (length(var) != 1L || is.na(var) || !var %in% c("abund", "biom")) {
  stop("Choose 'abund' or 'biom' for var.", call. = FALSE)
}
if (length(region) != 1L || is.na(region) ||
    !region %in% c("MHI", "MARIAN", "NWHI", "PRIAs", "SAMOA")) {
  stop("Choose one region from the list above.", call. = FALSE)
}
if (length(species) != 1L || is.na(species) ||
    !species %in% c("ACLI", "ACNC", "APVI", "APXA", "CAIG", "CALU",
                    "CAME", "CEAR", "LERU", "LUBO", "LUFU", "LUKA",
                    "MOGR", "NALI", "NAUN", "SCLY", "SCSC", "VALO")) {
  stop("Choose one species code from the list above.", call. = FALSE)
}
# -------------------------------------------------------------------------
# 3. Set up the plots (run this section before preparing the data)
# -------------------------------------------------------------------------

region_labs <- c(
  MHI = "Main Hawaiian Islands",
  MARIAN = "Mariana Archipelago",
  NWHI = "Northwestern Hawaiian Islands",
  PRIAs = "Pacific Remote Island Areas",
  SAMOA = "American Samoa"
)

taxa_labs <- c(
  APVI = "Aprion virescens (Uku)"
)

method_labs <- c(
  nSPC = "Stationary Point Count",
  BLT = "Belt transect",
  TOW = "Towed diver",
  nSPC_BLT_TOW = "Calibrated composite"
)

theme_pub <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 18, margin = margin(b = 4)),
    plot.subtitle = element_text(size = 11.5, colour = "grey30", lineheight = 1.15, margin = margin(b = 10)),
    plot.caption = element_text(size = 9.5, colour = "grey40", hjust = 0, margin = margin(t = 10)),
    axis.title = element_text(size = 12.5),
    axis.text = element_text(size = 10.5, colour = "grey30"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey86", linewidth = 0.35),
    strip.background = element_rect(fill = "grey94", colour = NA),
    strip.text = element_text(face = "bold"),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    legend.key = element_blank(),
    legend.box.margin = margin(0, 0, 0, 8),
    plot.margin = margin(12, 16, 12, 12)
  )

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
    fill_vals = setNames(viridis::magma(length(lv), direction = -1), lv),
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

coast_path <- "data/ne_10m_land.zip"
if (!file.exists(coast_path)) {
  stop("Missing Natural Earth coastline data: ", coast_path, call. = FALSE)
}
coast <- sf::st_geometry(sf::st_read(
  paste0("/vsizip/", normalizePath(coast_path, winslash = "/", mustWork = TRUE),
         "/ne_10m_land.shp"), quiet = TRUE
))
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

# 4. Prepare the data for the choices above --------------------------------
region_tag <- region

calibr_belt = read_csv(paste0("output/spc_belt_", var, "_", region, "_GLMM/summary_table.csv")) %>%
  filter(GROUP == species) %>%
  filter(METHOD != "1_nSPC")

calibr_tow = read_csv(paste0("output/spc_tow_", var, "_", region, "_GLMM/summary_table.csv")) %>%
  filter(GROUP == species) %>%
  filter(METHOD != "1_nSPC")

calibr_tow_pres = calibr_tow$PRES.GCF
calibr_belt_pres = calibr_belt$PRES.GCF

calibr_tow_pos = calibr_tow$POS.GCF
calibr_belt_pos = calibr_belt$POS.GCF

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

save(df, file = paste0("output/calibr_df/calibr_", species, "_", var, "_", region_tag, ".RData"))

if (var == "abund") unit <- expression("Individuals (n) per 100" ~ m^2)
if (var == "biom") unit <- expression("Biomass (g) per 100" ~ m^2)

title_text <- if (species %in% names(taxa_labs)) taxa_labs[[species]] else species
region_text <- unname(region_labs[region])
year_text <- paste0(min(df$year, na.rm = TRUE), "–", max(df$year, na.rm = TRUE))

# MAP A: individual survey observations by island -------------------------

surveys <- df %>% filter(method != "nSPC_BLT_TOW")
methods <- c("BLT", "nSPC", "TOW")
unknown_methods <- setdiff(unique(surveys$method), methods)
if (length(unknown_methods)) {
  stop("Unknown map A survey methods: ", paste(unknown_methods, collapse = ", "),
       call. = FALSE)
}
if (!nrow(surveys) || any(!is.finite(surveys$longitude)) ||
    any(!is.finite(surveys$latitude)) || any(!is.finite(surveys$density)) ||
    any(surveys$density < 0) || anyNA(surveys$island) ||
    any(!nzchar(surveys$island))) {
  stop("Map A requires valid survey coordinates, islands and non-negative densities.",
       call. = FALSE)
}
positive <- surveys %>% filter(density > 0)
if (!nrow(positive)) stop("No positive survey observations for map A.", call. = FALSE)
pm <- prep_map_bins(positive)
island_land <- coast_by_island(surveys)

p <- ggplot() +
  geom_polygon(data = island_land, aes(longitude, latitude, group = group, subgroup = subgroup),
               fill = "grey85", colour = "grey60", linewidth = 0.25, rule = "evenodd") +
  geom_blank(data = surveys, aes(longitude, latitude)) +
  geom_point(data = pm$dat, aes(longitude, latitude, size = density_bin, fill = method),
             shape = 21, alpha = 0.85, colour = "white", stroke = 0.5) +
  scale_fill_manual(values = c(BLT = "#0072B2", nSPC = "#E69F00", TOW = "#009E73"),
                    limits = methods, labels = method_labs[methods],
                    name = "Survey method", drop = FALSE) +
  scale_size_manual(values = setNames(seq(1.8, 6.5, length.out = length(pm$levels)), pm$levels),
                    limits = pm$levels, name = unit, drop = FALSE) +
  scale_x_continuous(labels = longitude_labels) +
  facet_wrap(~island, scales = "free", ncol = 3) +
  labs(title = if (species == "APVI") expression(italic(Aprion~virescens)~"(Uku)") else title_text,
       subtitle = paste0(region_text, " | Positive survey observations, ", year_text),
       x = "Longitude", y = "Latitude",
       caption = "Each point is one observation. Size is capped at the 99th percentile; zeros are not shown.") +
  theme_pub

dims <- facet_dims(n_distinct(surveys$island), min(3, n_distinct(surveys$island)))
ggsave(filename = paste0("output/plot/map_a_", species, "_", var, "_", region_tag, ".png"), plot = p,
       width = dims["width"], height = dims["height"], units = "in", dpi = 300, bg = "white")

# MAP B: regional overview (run this before map C) -------------------------

pdat <- df %>%
  filter(density > 0, method == "nSPC_BLT_TOW") %>%
  mutate(longitude = round(longitude, 1), latitude = round(latitude, 1)) %>%
  group_by(island, longitude, latitude) %>%
  summarise(density = mean(density, na.rm = TRUE), .groups = "drop")
if (!nrow(pdat)) stop("No positive composite observations for map B.", call. = FALSE)
pm <- prep_map_bins(pdat)
pdat <- pm$dat
xlim <- range(pdat$longitude) + c(-1, 1) * max(diff(range(pdat$longitude)) * 0.06, 0.002)
ylim <- range(pdat$latitude) + c(-1, 1) * max(diff(range(pdat$latitude)) * 0.08, 0.002)
region_land <- coast_for_extent(xlim, ylim)

regional_map <- ggplot() +
  geom_polygon(data = region_land, aes(longitude, latitude, group = group, subgroup = subgroup),
               fill = "grey85", colour = "grey60", linewidth = 0.25, rule = "evenodd") +
  geom_point(data = pdat, aes(longitude, latitude, size = density_bin, fill = density_bin),
             shape = 21, colour = "grey20", alpha = 0.8) +
  scale_fill_manual(values = pm$fill_vals, name = unit, drop = FALSE) +
  scale_size_manual(values = pm$size_vals, name = unit, drop = FALSE) +
  guides(size = "none") +
  scale_x_continuous(labels = longitude_labels) +
  coord_equal(xlim = xlim, ylim = ylim, expand = FALSE) +
  labs(title = title_text, subtitle = paste0(region_text, " | Regional overview, ", year_text),
       x = "Longitude", y = "Latitude",
       caption = "Mean positive composite observations in 0.1-degree cells; values are capped at the 99th percentile.") +
  theme_pub

# MAP C: composite by island (also saves map B) ----------------------------

pdat <- df %>%
  filter(method == "nSPC_BLT_TOW") %>%
  group_by(island, longitude, latitude) %>%
  summarise(density = mean(density), .groups = "drop")
if (!nrow(pdat) || any(!is.finite(pdat$density)) || !any(pdat$density > 0)) {
  stop("Island map requires finite composite observations and positive values.", call. = FALSE)
}
pm <- prep_map_bins(pdat %>% filter(density > 0))
island_land <- coast_by_island(pdat)

island_map <- ggplot() +
  geom_polygon(data = island_land, aes(longitude, latitude, group = group, subgroup = subgroup),
               fill = "grey85", colour = "grey60", linewidth = 0.25, rule = "evenodd") +
  geom_point(data = pdat %>% filter(density == 0), aes(longitude, latitude),
             shape = 21, fill = "white", colour = "grey20", size = 1.2) +
  geom_point(data = pm$dat, aes(longitude, latitude, size = density_bin, fill = density_bin),
             shape = 21, colour = "grey20", alpha = 0.9) +
  scale_fill_manual(values = pm$fill_vals, name = unit, drop = FALSE) +
  scale_size_manual(values = pm$size_vals * 0.55, name = unit, drop = FALSE) +
  guides(size = "none") +
  scale_x_continuous(labels = longitude_labels) +
  facet_wrap(~island, scales = "free", ncol = 3) +
  labs(title = title_text, subtitle = paste0(region_text, " | Mean at surveyed locations, ", year_text),
       x = "Longitude", y = "Latitude",
       caption = "Means include zeros (white points). Positive values are capped at the 99th percentile.") +
  theme_pub

dims <- facet_dims(n_distinct(pdat$island), min(3, n_distinct(pdat$island)), 4.1, 3.7)
ggsave(filename = paste0("output/plot/map_c_", species, "_", var, "_", region_tag, ".png"), plot = island_map,
       width = dims["width"], height = dims["height"], units = "in", dpi = 300, bg = "white")
map_b <- regional_map / island_map
ggsave(filename = paste0("output/plot/map_b_", species, "_", var, "_", region_tag, ".png"), plot = map_b,
       width = max(13, dims["width"]), height = 6 + dims["height"],
       units = "in", dpi = 300, bg = "white")

# MAP D: survey method and year --------------------------------------------

pdat <- df %>%
  filter(density > 0) %>%
  mutate(longitude = round(longitude, 1), latitude = round(latitude, 1)) %>%
  group_by(method, longitude, latitude, year) %>%
  summarise(density = mean(density), .groups = "drop")
if (!nrow(pdat)) stop("No positive observations for map D.", call. = FALSE)
unknown_methods <- setdiff(unique(pdat$method), names(method_labs))
if (length(unknown_methods)) {
  stop("Unknown map D survey methods: ", paste(unknown_methods, collapse = ", "),
       call. = FALSE)
}
pm <- prep_map_bins(pdat)
pdat <- pm$dat %>% mutate(method = factor(method, levels = names(method_labs),
                                          labels = method_labs))
xlim <- range(pdat$longitude) + c(-1, 1) * max(diff(range(pdat$longitude)) * 0.05, 0.002)
ylim <- range(pdat$latitude) + c(-1, 1) * max(diff(range(pdat$latitude)) * 0.05, 0.002)
region_land <- coast_for_extent(xlim, ylim)

p <- ggplot() +
  geom_polygon(data = region_land, aes(longitude, latitude, group = group, subgroup = subgroup),
               fill = "grey85", colour = "grey60", linewidth = 0.25, rule = "evenodd") +
  geom_point(data = pdat, aes(longitude, latitude, size = density_bin, fill = density_bin),
             shape = 21, colour = "grey20", alpha = 0.8) +
  scale_fill_manual(values = pm$fill_vals, name = unit, drop = FALSE) +
  scale_size_manual(values = pm$size_vals * 0.6, name = unit, drop = FALSE) +
  guides(size = "none") +
  scale_x_continuous(labels = longitude_labels) +
  coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
  facet_wrap(vars(method, year), ncol = 3) +
  labs(title = title_text, subtitle = paste0(region_text, " | Survey method and year, ", year_text),
       x = "Longitude", y = "Latitude",
       caption = "Mean positive observations in 0.1-degree cells; values are capped at the 99th percentile.") +
  theme_pub

n_panels <- n_distinct(pdat$method, pdat$year)
panel_height <- min(2.8, 48 / ceiling(n_panels / 3))
dims <- facet_dims(n_panels, 3, panel_h = panel_height)
ggsave(filename = paste0("output/plot/map_d_", species, "_", var, "_", region_tag, ".png"), plot = p,
       width = dims["width"], height = dims["height"], units = "in", dpi = 300, bg = "white")

# -----------------------------------------------------------------------
# DEPTH (creates p; run p to see it in RStudio)
# -----------------------------------------------------------------------

p = df %>%
  filter(method == "nSPC_BLT_TOW") %>%
  mutate(depth = round(depth, 1)) %>%
  group_by(method, region, depth) %>%
  summarise(density = mean(density, na.rm = TRUE), .groups = "drop") %>%
  ggplot(aes(depth, density)) +
  geom_point(aes(fill = density), shape = 21, alpha = 0.85,
             size = 3, show.legend = FALSE, colour = "grey20") +
  scale_fill_gradientn(colours = matlab.like(100), trans = "sqrt") +
  labs(
    title = title_text,
    subtitle = paste0(region_text, " | Calibrated ", ifelse(var == "abund", "abundance", "biomass"),
                      " by depth, ", year_text),
    x = "Depth (m)", y = unit
  ) +
  facet_grid(~region) +
  theme_pub

# -----------------------------------------------------------------------
# TS A: survey-specific temporal series
# -----------------------------------------------------------------------

pdat <- df %>%
  filter(method != "nSPC_BLT_TOW") %>%
  group_by(year, method, region) %>%
  summarise(mean_density = mean(density),
            se_density = sd(density)/sqrt(n()),
            .groups = "drop")

n_regions <- length(unique(pdat$region))
ncol_ts <- min(2, n_regions)

p = pdat %>%
  ggplot(aes(x = year, y = mean_density, color = method, group = method)) +
  geom_errorbar(aes(ymin = pmax(0, mean_density - se_density),
                    ymax = mean_density + se_density),
                width = 0, show.legend = FALSE) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.5) +
  scale_color_discrete(labels = method_labs[c("nSPC", "BLT", "TOW")], name = NULL) +
  scale_x_continuous(breaks = sort(unique(pdat$year))) +
  labs(
    title = title_text,
    subtitle = paste0(region_text, " | Survey-specific calibrated ",
                      ifelse(var == "abund", "abundance", "biomass"), ", ", year_text),
    x = NULL, y = unit
  ) +
  facet_wrap(~region, scales = "free_y", ncol = ncol_ts,
             labeller = labeller(region = region_labs)) +
  theme_pub +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

dims <- facet_dims(n_regions, ncol_ts, 4.8, 3.5)

ggsave(
  p, file = paste0("output/plot/ts_a_", species, "_", var, "_", region_tag, ".png"),
  height = dims["height"], width = dims["width"],
  units = "in", dpi = 300, bg = "white"
)

# -----------------------------------------------------------------------
# TS B: pooled temporal series
# -----------------------------------------------------------------------

pdat <- df %>%
  filter(method != "nSPC_BLT_TOW") %>%
  group_by(year, region) %>%
  summarise(mean_density = mean(density),
            se_density = sd(density)/sqrt(n()),
            .groups = "drop")

n_regions <- length(unique(pdat$region))
ncol_ts <- min(2, n_regions)

p = pdat %>%
  ggplot(aes(x = year, y = mean_density)) +
  geom_errorbar(aes(ymin = pmax(0, mean_density - se_density),
                    ymax = mean_density + se_density),
                width = 0, colour = "grey35") +
  geom_line(linewidth = 0.7, colour = "grey45") +
  geom_point(size = 3, shape = 21, fill = "white", colour = "grey20") +
  scale_x_continuous(breaks = sort(unique(pdat$year))) +
  labs(
    title = title_text,
    subtitle = paste0(region_text, " | Mean calibrated ",
                      ifelse(var == "abund", "abundance", "biomass"), ", ", year_text),
    x = NULL, y = unit,
    caption = "Annual mean across available calibrated survey observations."
  ) +
  facet_wrap(~region, scales = "free_y", ncol = ncol_ts,
             labeller = labeller(region = region_labs)) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

dims <- facet_dims(n_regions, ncol_ts, 4.8, 3.5)

ggsave(
  p, file = paste0("output/plot/ts_b_", species, "_", var, "_", region_tag, ".png"),
  height = dims["height"], width = dims["width"],
  units = "in", dpi = 300, bg = "white"
)

# -----------------------------------------------------------------------
# TS C: island-level temporal series
# -----------------------------------------------------------------------

dfi = df %>%
  filter(method != "nSPC_BLT_TOW") %>%
  group_by(year, island) %>%
  summarise(mean_density = mean(density),
            se_density = sd(density)/sqrt(n()),
            .groups = "drop") %>%
  na.omit()

n_islands <- length(unique(dfi$island))
ncol_ts_c <- min(3, n_islands)

p = dfi %>%
  ggplot(aes(x = year, y = mean_density)) +
  geom_errorbar(aes(ymin = pmax(0, mean_density - se_density),
                    ymax = mean_density + se_density),
                width = 0, colour = "grey35") +
  geom_line(linewidth = 0.65, colour = "grey45") +
  geom_point(size = 2.8, shape = 21, fill = "white", colour = "grey20") +
  scale_x_continuous(breaks = sort(unique(dfi$year))) +
  labs(
    title = title_text,
    subtitle = paste0(region_text, " | Island-level calibrated ",
                      ifelse(var == "abund", "abundance", "biomass"), ", ", year_text),
    x = NULL, y = unit
  ) +
  facet_wrap(~island, scales = "free_y", ncol = ncol_ts_c) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

dims <- facet_dims(n_islands, ncol_ts_c, 3.8, 3.0)

ggsave(
  p, file = paste0("output/plot/ts_c_", species, "_", var, "_", region_tag, ".png"),
  height = dims["height"], width = dims["width"],
  units = "in", dpi = 300, bg = "white"
)

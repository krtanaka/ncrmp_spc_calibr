# Choose one species, region, and measurement, then run the plot sections.
# First generate calibrated datasets with 3_prepare_calibrated_data.R.

# 1. Load packages and functions ------------------------------------------
library(colorRamps)
library(ggplot2)
library(dplyr)
library(scales)
library(patchwork)
source("script/functions.R", local = TRUE)

# 2. Choose a dataset -----------------------------------------------------
var <- "abund"     # "abund" or "biom"
region <- "SAMOA"  # "MHI", "MARIAN", "NWHI", "PRIAs", or "SAMOA"
species <- "APVI"  # Species code

if (length(var) != 1L || is.na(var) || !var %in% c("abund", "biom")) {
  stop("Choose abund or biom for var.", call. = FALSE)
}
if (length(region) != 1L || is.na(region) ||
    !region %in% c("MHI", "MARIAN", "NWHI", "PRIAs", "SAMOA")) {
  stop("Choose a supported region.", call. = FALSE)
}
if (length(species) != 1L || is.na(species) ||
    !grepl("^[A-Za-z0-9_]+$", species)) {
  stop("Choose a valid species code.", call. = FALSE)
}

# 3. Load calibrated data -------------------------------------------------
data_path <- file.path("output", "calibr_df",
                       paste0("calibr_", species, "_", var, "_", region, ".RData"))
if (!file.exists(data_path)) {
  stop("Missing calibrated data: ", data_path,
       ". Run 3_prepare_calibrated_data.R first.", call. = FALSE)
}

data_env <- new.env(parent = emptyenv())

loaded <- load(data_path, envir = data_env)

if (!"df" %in% loaded || !is.data.frame(data_env$df)) {
  stop("Calibrated data must contain a data frame named df: ", data_path,
       call. = FALSE)
}

df <- data_env$df

required <- c("island", "depth", "method", "date_", "latitude", "longitude",
              "species", "density", "presence", "region", "year")

if (!all(required %in% names(df)) || !nrow(df) ||
    anyNA(df$species) || anyNA(df$region) ||
    any(df$species != species) || any(df$region != region)) {
  stop("Invalid or mismatched calibrated data: ", data_path, call. = FALSE)
}

region_tag <- region

# 4. Set up plots ---------------------------------------------------------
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

coast_path <- "data/ne_10m_land.zip"

if (!file.exists(coast_path)) {
  stop("Missing Natural Earth coastline data: ", coast_path, call. = FALSE)
}

coast <- sf::st_geometry(sf::st_read(
  paste0("/vsizip/", normalizePath(coast_path, winslash = "/", mustWork = TRUE),
         "/ne_10m_land.shp"), quiet = TRUE
))

if (var == "abund") unit <- expression("Individuals (n) per 100" ~ m^2)
if (var == "biom") unit <- expression("Biomass (g) per 100" ~ m^2)

title_text <- if (species %in% names(taxa_labs)) taxa_labs[[species]] else species
region_text <- unname(region_labs[region])
year_text <- paste0(min(df$year, na.rm = TRUE), "\u2013", max(df$year, na.rm = TRUE))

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

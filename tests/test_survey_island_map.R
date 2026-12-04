library(dplyr)
library(ggplot2)
library(patchwork)

definitions <- parse("script/3_plots.R")
required <- c("method_labs", "theme_pub", "prep_map_bins",
              "longitude_labels", "survey_island_map")
for (expr in definitions) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      as.character(expr[[2]]) %in% required) {
    eval(expr)
  }
}

requested_extents <- list()
island_satellite <- function(xlim, ylim) {
  requested_extents[[length(requested_extents) + 1L]] <<- list(xlim = xlim, ylim = ylim)
  list(annotation_raster(matrix("navy", 2, 2), xlim[1], xlim[2], ylim[1], ylim[2]))
}
data <- data.frame(
  island = c(rep("A", 6), "B"),
  method = c("BLT", "BLT", "nSPC", "TOW", "BLT", "nSPC_BLT_TOW", "nSPC"),
  longitude = c(189.001, 189.001, 189.035, 189.06, 189.9, 189.2, 190),
  latitude = c(-14.01, -14.01, -14.025, -14.04, -14.9, -14.2, -15),
  density = c(0.2, 0.6, 1, 4, 0, 9, 0)
)
plot <- survey_island_map(data, "Test", "Abundance", "Individuals per 100 m2")
point_panels <- function(plot) {
  result <- list()
  if (any(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomPoint"), logical(1)))) {
    result <- list(plot)
  }
  if (inherits(plot, "patchwork")) {
    for (child in plot$patches$plots) {
      result <- c(result, point_panels(child))
    }
  }
  result
}
panels <- point_panels(plot)
stopifnot(length(panels) == 2L, length(requested_extents) == 2L)
records <- bind_rows(lapply(panels, function(panel) {
  layer <- Filter(function(layer) inherits(layer$geom, "GeomPoint"), panel$layers)[[1]]
  layer$data
}))
expected <- data %>% filter(density > 0, method != "nSPC_BLT_TOW")
stopifnot(nrow(records) == 4L,
          identical(records$longitude, expected$longitude),
          identical(records$latitude, expected$latitude),
          identical(records$density, expected$density))
stopifnot(max(requested_extents[[1]]$xlim) < 189.1,
          min(requested_extents[[1]]$ylim) > -14.1)
size_scales <- lapply(panels, function(panel) panel$scales$get_scales("size"))
stopifnot(identical(size_scales[[1]]$limits, size_scales[[2]]$limits),
          identical(size_scales[[1]]$palette(length(size_scales[[1]]$limits)),
                    size_scales[[2]]$palette(length(size_scales[[2]]$limits))))
empty_panel <- panels[[which(vapply(panels, function(panel) {
  layer <- Filter(function(layer) inherits(layer$geom, "GeomPoint"), panel$layers)[[1]]
  nrow(layer$data) == 0L
}, logical(1)))]]
stopifnot(any(vapply(empty_panel$layers, function(layer) inherits(layer$geom, "GeomText"), logical(1))))
for (panel in panels) ggplot_build(panel)

error <- tryCatch({
  survey_island_map(transform(data, density = 0), "Test", "Biomass", "g per 100 m2")
  NULL
}, error = identity)
stopifnot(inherits(error, "error"),
          grepl("No positive survey observations", conditionMessage(error), fixed = TRUE))
cat("Survey island map tests passed.\n")

library(dplyr)
library(ggplot2)
library(patchwork)

definitions <- parse("script/3_plots.R")
required <- c("method_labs", "theme_pub", "prep_map_bins", "facet_dims",
              "longitude_labels", "coast_by_island")
for (expr in definitions) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) &&
      as.character(expr[[2]]) %in% required) {
    eval(expr)
  }
}

coast_for_extent <- function(xlim, ylim) {
  data.frame(longitude = c(xlim[1], xlim[2], xlim[2], xlim[1]),
             latitude = c(ylim[1], ylim[1], ylim[2], ylim[2]),
             group = "land", subgroup = "land")
}
saved <- character()
ggsave <- function(filename, plot, ...) {
  saved <<- c(saved, filename)
  ggplotGrob(plot)
}

df <- data.frame(
  island = c("A", "A", "A", "B", "A", "A", "B"),
  method = c("BLT", "BLT", "TOW", "nSPC", "nSPC_BLT_TOW", "nSPC_BLT_TOW", "nSPC_BLT_TOW"),
  longitude = c(189, 189, 189.1, 190, 189, 189, 190),
  latitude = c(-14, -14, -14.1, -15, -14, -14, -15),
  density = c(1, 3, 2, 0, 0, 4, 0),
  year = c(2020, 2021, 2020, 2020, 2020, 2021, 2020)
)
species <- "TEST"
var <- "abund"
region_tag <- "TEST"
title_text <- "Test"
region_text <- "Test region"
year_text <- "2020–2021"
unit <- "Individuals per 100 m2"

lines <- readLines("script/3_plots.R")
map_a <- grep("^# MAP A:", lines)
map_b <- grep("^# MAP B:", lines)
map_c <- grep("^# MAP C:", lines)
map_d <- grep("^# MAP D:", lines)
depth <- grep("^# DEPTH", lines)

eval(parse(text = lines[map_a:(map_b - 1L)]))
points <- p$layers[[3]]$data
stopifnot(nrow(points) == 3L, identical(points$density, c(1, 3, 2)),
          identical(sort(unique(ggplot_build(p)$layout$layout$island)), c("A", "B")))
original_df <- df
df$density <- 0
error <- tryCatch({ eval(parse(text = lines[map_a:(map_b - 1L)])); NULL }, error = identity)
stopifnot(inherits(error, "error"),
          grepl("No positive survey observations", conditionMessage(error), fixed = TRUE))
df <- original_df

eval(parse(text = lines[map_b:(map_c - 1L)]))
eval(parse(text = lines[map_c:(map_d - 1L)]))
stopifnot(nrow(pdat) == 2L,
          pdat$density[pdat$island == "A"] == 2,
          pdat$density[pdat$island == "B"] == 0,
          nrow(island_map$layers[[2]]$data) == 1L)
eval(parse(text = lines[map_d:(depth - 2L)]))
stopifnot(nrow(pdat) == 4L, all(pdat$density > 0),
          length(unique(ggplot_build(p)$layout$layout$PANEL)) == 4L,
          length(saved) == 4L)

df <- expand.grid(method = c("BLT", "nSPC", "TOW"), year = 2000:2025,
                  stringsAsFactors = FALSE)
df$longitude <- 189 + seq_len(nrow(df)) / 1000
df$latitude <- -14
df$density <- seq_len(nrow(df))
ggsave <- function(filename, plot, width, height, ...) {
  saved_height <<- height
}
eval(parse(text = lines[map_d:(depth - 2L)]))
stopifnot(n_distinct(pdat$method, pdat$year) == 78L, saved_height <= 50)
cat("Coastline map tests passed.\n")

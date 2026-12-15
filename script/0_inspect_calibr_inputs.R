# Preview the exact columns passed to Calibr without fitting any models.
library(data.table)
library(dplyr)
source("script/functions.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: 0_inspect_calibr_inputs.R METRIC REGION", call. = FALSE)
}
calibr_groups <- NULL
method_filter <- NULL
prepared <- spc_calibr(args[1], args[2], "GLM", prepare_only = TRUE)
for (method in names(prepared)) {
  input <- prepared[[method]][, c("BLOCK", "REP", "GROUP", "METHOD",
                                  "DENSITY", "PRESENCE")]
  cat("\n", method, ": ", nrow(input), " rows, ",
      length(unique(input$GROUP)), " groups\n", sep = "")
  print(head(input, 10))
}

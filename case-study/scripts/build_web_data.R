#!/usr/bin/env Rscript

# Rebuild the browser data bundle from saved result tables without rerunning
# the expensive imputation and permutation analyses.

arguments <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", arguments[grep("^--file=", arguments)])
case_dir <- dirname(dirname(normalizePath(script_path)))
setwd(case_dir)
.libPaths(c(normalizePath("r-library", winslash = "/"), .libPaths()))

summary_path <- "results/reproduction_summary.json"
summary_data <- jsonlite::fromJSON(
  summary_path,
  simplifyVector = FALSE
)

pca_sites <- read.csv(
  "results/pca_scores.csv",
  check.names = FALSE
)
summary_data$pca$sites <- pca_sites[
  ,
  c("sample_id", "Cultivar", "Maturity5", "RendVendable", "PC1", "PC2")
]

high_yielders <- read.csv(
  "results/high_yielders_audit.csv",
  check.names = FALSE
)
clr_names <- paste0("clr_", c("N", "P", "K", "Ca", "Mg", "Fv"))

median_by_group <- function(data) {
  aggregate(
    data[, clr_names],
    by = list(
      Cultivar = data$Cultivar,
      Maturity5 = as.character(data$Maturity5)
    ),
    FUN = median
  )
}

pre_medians <- median_by_group(high_yielders)
post_medians <- median_by_group(
  high_yielders[high_yielders$outlier_keep == 1, ]
)
write.csv(
  pre_medians,
  "results/high_yield_medians_pre_outlier.csv",
  row.names = FALSE
)
write.csv(
  post_medians,
  "results/high_yield_medians_post_outlier.csv",
  row.names = FALSE
)

analytical_data <- read.csv(
  "results/analytical_analysis_set.csv",
  check.names = FALSE
)
cutoffs <- unique(
  analytical_data[
    !is.na(analytical_data$Cultivar),
    c("Cultivar", "rv_cut")
  ]
)
names(cutoffs)[names(cutoffs) == "rv_cut"] <- "yield_cutoff"

summary_data$cultivarCentroids <- post_medians
summary_data$cultivarCentroidsPreOutlier <- pre_medians
summary_data$yieldCutoffs <- cutoffs

jsonlite::write_json(
  summary_data,
  summary_path,
  auto_unbox = TRUE,
  pretty = TRUE,
  na = "null",
  digits = 10
)

web_data_path <- "../assets/case-study/data.js"
dir.create(dirname(web_data_path), recursive = TRUE, showWarnings = FALSE)
cat(
  "window.CASE_STUDY_DATA = ",
  jsonlite::toJSON(
    summary_data,
    auto_unbox = TRUE,
    na = "null",
    digits = 8
  ),
  ";\n",
  sep = "",
  file = web_data_path
)
cat("Built", web_data_path, "\n")

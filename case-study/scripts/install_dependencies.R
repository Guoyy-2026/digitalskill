#!/usr/bin/env Rscript

arguments <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", arguments[grep("^--file=", arguments)])
case_dir <- dirname(dirname(normalizePath(script_path)))
setwd(case_dir)

local_lib <- normalizePath("r-library", winslash = "/", mustWork = FALSE)
dir.create(local_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(local_lib, .libPaths()))

packages <- c(
  "vegan",
  "robCompositions",
  "mvoutlier",
  "dbscan",
  "compositions",
  "jsonlite"
)

mirror <- Sys.getenv(
  "CRAN_MIRROR",
  unset = "https://cloud.r-project.org"
)

install.packages(
  packages,
  lib = local_lib,
  repos = mirror,
  dependencies = NA
)

installed <- intersect(
  packages,
  rownames(installed.packages(lib.loc = local_lib))
)
missing <- setdiff(packages, installed)
if (length(missing)) {
  stop("Failed to install: ", paste(missing, collapse = ", "))
}

cat("Installed into", local_lib, ":\n")
cat(paste(installed, collapse = ", "), "\n")

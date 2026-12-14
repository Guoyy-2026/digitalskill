#!/usr/bin/env Rscript

# Export the official vegan demonstration data used by the skill workflow.
# This is a software demonstration, not an orchard nutrient dataset.

args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[[1]] else "soil_tree_nutrient_demo/data"
dir.create(output, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("vegan", quietly = TRUE)) {
  stop("Install vegan before exporting the official demonstration data.")
}

data(dune, package = "vegan", envir = environment())
data(dune.env, package = "vegan", envir = environment())
data(varespec, package = "vegan", envir = environment())
data(varechem, package = "vegan", envir = environment())

sample_id <- sprintf("site_%02d", seq_len(nrow(dune)))
environment_labels <- dune.env
# CSV readers may otherwise coerce numeric-looking ordered labels to numbers.
environment_labels$Moisture <- paste0("Moisture_", as.character(dune.env$Moisture))
environment_labels$Manure <- paste0("Manure_", as.character(dune.env$Manure))
demo <- cbind(
  sample_id = sample_id,
  environment_labels,
  dune
)

utils::write.csv(
  demo,
  file.path(output, "dune_skill_workflow_demo.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

utils::write.csv(
  cbind(sample_id = sprintf("site_%02d", seq_len(nrow(varechem))), varechem),
  file.path(output, "varechem_official_demo.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

manifest <- data.frame(
  object = c("dune", "dune.env", "varespec", "varechem"),
  source = "vegan package built-in data",
  role_in_demo = c(
    "30-column multivariate response stand-in",
    "A1 soil-horizon thickness plus Moisture, Management, Use and Manure; numeric-looking ordinal labels have prefixes to preserve factor type in CSV",
    "24-sample abundance matrix used by official decostand/vegdist/cca/envfit examples",
    "24-sample environmental chemistry matrix used by official cca/envfit examples"
  ),
  stringsAsFactors = FALSE
)
utils::write.csv(
  manifest,
  file.path(output, "dataset_manifest.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

cat("Exported official vegan demonstration data to:", output, "\n")

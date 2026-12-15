#!/usr/bin/env Rscript

# Independent reproduction of Coulibali, Cambouris & Parent (2020),
# "Cultivar-specific nutritional status of potato (Solanum tuberosum L.) crops",
# PLOS ONE, DOI 10.1371/journal.pone.0230458.
#
# The script reproduces the published preprocessing and core ionome analyses,
# then applies the self-built soil-tree-nutrient-analysis Skill guardrails for
# an additional PERMANOVA + dispersion assessment by maturity class.

options(stringsAsFactors = FALSE, warn = 1)

arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- arguments[grep("^--file=", arguments)]
script_path <- sub("^--file=", "", script_argument)
case_dir <- dirname(dirname(normalizePath(script_path)))
setwd(case_dir)

local_lib <- normalizePath("r-library", winslash = "/", mustWork = FALSE)
if (dir.exists(local_lib)) {
  .libPaths(c(local_lib, .libPaths()))
}

required_packages <- c(
  "vegan",
  "robCompositions",
  "mvoutlier",
  "dbscan",
  "compositions",
  "jsonlite"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing R packages: ",
    paste(missing_packages, collapse = ", "),
    ". Run case-study/scripts/install_dependencies.R first."
  )
}

results_dir <- "results"
figures_dir <- file.path(results_dir, "figures")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

raw_data <- read.csv(
  "data/pone.0230458.s001.csv",
  check.names = FALSE,
  na.strings = c("NA", "")
)

author_root <- "source/author-repro/output"
author_complete <- read.csv(
  file.path(author_root, "leaf_complete.csv"),
  check.names = FALSE
)
author_clr <- read.csv(
  file.path(author_root, "leaf_clr.csv"),
  check.names = FALSE
)
author_leaf <- read.csv(
  file.path(author_root, "leaf_clust_df.csv"),
  check.names = FALSE
)
author_hy_medians <- read.csv(
  file.path(author_root, "highyielders_medianclr.csv"),
  check.names = FALSE
)
author_tn_means <- read.csv(
  file.path(author_root, "provisional_meanNorms.csv"),
  check.names = FALSE
)
author_train <- read.csv(
  file.path(author_root, "train_df.csv"),
  check.names = FALSE
)
author_test <- read.csv(
  file.path(author_root, "test_df.csv"),
  check.names = FALSE
)

macro_raw <- c(
  "AnalyseFoliaireN",
  "AnalyseFoliaireP",
  "AnalyseFoliaireK",
  "AnalyseFoliaireCa",
  "AnalyseFoliaireMg"
)
nutrients <- c("N", "P", "K", "Ca", "Mg")
component_names <- c(nutrients, "Fv")
clr_names <- paste0("clr_", component_names)

write_result_csv <- function(data, filename) {
  utils::write.csv(
    data,
    file.path(results_dir, filename),
    row.names = FALSE,
    na = ""
  )
}

max_numeric_difference <- function(first, second) {
  first_matrix <- as.matrix(first)
  second_matrix <- as.matrix(second)
  common_columns <- intersect(colnames(first_matrix), colnames(second_matrix))
  valid <- stats::complete.cases(
    first_matrix[, common_columns, drop = FALSE]
  ) & stats::complete.cases(
    second_matrix[, common_columns, drop = FALSE]
  )
  max(
    abs(
      first_matrix[valid, common_columns, drop = FALSE] -
        second_matrix[valid, common_columns, drop = FALSE]
    ),
    na.rm = TRUE
  )
}

# ---------------------------------------------------------------------------
# 1. Data audit and the original Aitchison-KNN imputation
# ---------------------------------------------------------------------------

missing_count <- rowSums(is.na(raw_data[, macro_raw]))
missing_audit <- as.data.frame(
  table(factor(missing_count, levels = 0:5)),
  stringsAsFactors = FALSE
)
names(missing_audit) <- c("missing_components", "row_count")

imputation_rows <- missing_count <= 3
set.seed(628125)
imputation_fit <- robCompositions::impKNNa(
  as.matrix(raw_data[imputation_rows, macro_raw]),
  metric = "Aitchison",
  k = 6,
  primitive = TRUE,
  normknn = TRUE,
  adj = "median"
)

imputed <- raw_data[, macro_raw]
imputed[imputation_rows, ] <- imputation_fit$xImp
names(imputed) <- paste0(nutrients, "_imp")

write.csv(
  imputed,
  file.path(results_dir, "reproduced_leaf_complete.csv"),
  row.names = FALSE,
  na = ""
)
imputation_max_difference <- max_numeric_difference(imputed, author_complete)

# ---------------------------------------------------------------------------
# 2. Filling value and centered log-ratio transformation
# ---------------------------------------------------------------------------

components <- cbind(
  imputed,
  Fv_imp = 100 - rowSums(imputed[, paste0(nutrients, "_imp")])
)
names(components) <- component_names

clr_values <- as.matrix(
  unclass(
    compositions::clr(
      compositions::acomp(as.matrix(components))
    )
  )
)
colnames(clr_values) <- clr_names

clr_max_difference <- max_numeric_difference(clr_values, author_clr)

# Independent check that the Skill's vegan rclr implementation agrees with
# the published CLR coordinates when all six components are strictly positive.
valid_components <- imputation_rows &
  apply(
    as.matrix(components),
    1,
    function(values) all(is.finite(values) & values > 0)
  )
rclr_published <- vegan::decostand(
  as.matrix(components[valid_components, ]),
  method = "rclr",
  impute = TRUE
)
rclr_clr_max_difference <- max(
  abs(rclr_published - clr_values[valid_components, ]),
  na.rm = TRUE
)

# ---------------------------------------------------------------------------
# 3. Rebuild the processed leaf table and published yield classes
# ---------------------------------------------------------------------------

metadata_columns <- c(
  "NoEssai",
  "NoBloc",
  "NoTraitement",
  "Annee",
  "LatDD",
  "LonDD",
  "AnalyseFoliaireStade",
  "Cultivar",
  "Maturity5",
  "RendVendable",
  "RendPetit",
  "RendMoy",
  "RendGros"
)
leaf_data <- cbind(
  raw_data[, metadata_columns],
  leaf_countNA = missing_count,
  as.data.frame(components),
  as.data.frame(clr_values)
)
leaf_data <- leaf_data[imputation_rows, ]
rownames(leaf_data) <- NULL

leaf_data$Maturity5[
  !is.na(leaf_data$Cultivar) & leaf_data$Cultivar == "Mystere"
] <- "late"
leaf_data$Maturity5[
  !is.na(leaf_data$Cultivar) & leaf_data$Cultivar == "Vivaldi"
] <- "early mid-season"

maturity_levels <- c(
  "early",
  "early mid-season",
  "mid-season",
  "mid-season late",
  "late"
)
leaf_data$Maturity5 <- ordered(leaf_data$Maturity5, levels = maturity_levels)

cultivar_group <- as.character(leaf_data$Cultivar)
cultivar_group[is.na(cultivar_group)] <- "(Missing)"
cut_lookup <- tapply(
  leaf_data$RendVendable,
  cultivar_group,
  stats::quantile,
  probs = 0.65,
  na.rm = TRUE,
  names = FALSE,
  type = 7
)
leaf_data$rv_cut <- unname(cut_lookup[cultivar_group])
leaf_data$yieldClass <- ifelse(
  !is.na(leaf_data$RendVendable) & !is.na(leaf_data$rv_cut),
  ifelse(leaf_data$RendVendable >= leaf_data$rv_cut, "HY", "LY"),
  NA_character_
)
leaf_data$sample_id <- paste(
  leaf_data$NoEssai,
  leaf_data$NoBloc,
  leaf_data$NoTraitement,
  sep = "-"
)

leaf_clr_max_difference <- max_numeric_difference(
  leaf_data[, clr_names],
  author_leaf[, clr_names]
)

mean_yield <- tapply(
  leaf_data$RendVendable,
  leaf_data$yieldClass,
  mean,
  na.rm = TRUE
)

complete_ionome <- stats::complete.cases(
  leaf_data[, c(clr_names, "Cultivar", "Maturity5", "RendVendable")]
)
flowering_10pct <- (
  !is.na(leaf_data$AnalyseFoliaireStade) &
    leaf_data$AnalyseFoliaireStade == "10% fleur"
)
not_trial_2 <- as.character(leaf_data$NoEssai) != "2"

# ---------------------------------------------------------------------------
# 4. High yielders, published medians and multivariate outlier auditing
# ---------------------------------------------------------------------------

high_yielders <- leaf_data[
  complete_ionome & flowering_10pct & not_trial_2 &
    leaf_data$yieldClass == "HY",
]
rownames(high_yielders) <- NULL

high_yielders$outlier_keep <- 1L
for (cultivar_name in unique(high_yielders$Cultivar)) {
  cultivar_rows <- which(high_yielders$Cultivar == cultivar_name)
  if (length(cultivar_rows) < 20L) next
  outlier_test <- mvoutlier::sign1(
    as.matrix(high_yielders[cultivar_rows, clr_names]),
    qcrit = 0.975
  )
  high_yielders$outlier_keep[cultivar_rows] <- outlier_test$wfinal01
}

high_yielders_clean <- high_yielders[high_yielders$outlier_keep == 1, ]
rownames(high_yielders_clean) <- NULL

high_yielders_pre_outlier <- nrow(high_yielders)
outlier_count <- sum(high_yielders$outlier_keep == 0)
high_yielders_post_outlier <- nrow(high_yielders_clean)

write_result_csv(high_yielders, "high_yielders_audit.csv")

median_by_group <- function(data) {
  aggregate(
    data[, clr_names],
    by = list(
      Cultivar = data$Cultivar,
      Maturity5 = as.character(data$Maturity5)
    ),
    FUN = stats::median
  )
}
pre_outlier_medians <- median_by_group(high_yielders)
post_outlier_medians <- median_by_group(high_yielders_clean)
write_result_csv(
  pre_outlier_medians,
  "high_yield_medians_pre_outlier.csv"
)
write_result_csv(
  post_outlier_medians,
  "high_yield_medians_post_outlier.csv"
)

comparison_columns <- c("clr_N", "clr_P", "clr_K", "clr_Ca", "clr_Mg", "clr_Fv")
median_comparison <- merge(
  pre_outlier_medians[, c("Cultivar", comparison_columns)],
  author_hy_medians[, c("Cultivar", comparison_columns)],
  by = "Cultivar",
  suffixes = c("_reproduced", "_published")
)
median_differences <- vapply(
  comparison_columns,
  function(column) {
    max(
      abs(
        median_comparison[[paste0(column, "_reproduced")]] -
          median_comparison[[paste0(column, "_published")]]
      ),
      na.rm = TRUE
    )
  },
  numeric(1)
)

post_centroids <- aggregate(
  high_yielders_clean[, clr_names],
  by = list(Cultivar = high_yielders_clean$Cultivar),
  FUN = stats::median
)

# ---------------------------------------------------------------------------
# 5. DBSCAN and PCA in CLR coordinates
# ---------------------------------------------------------------------------

set.seed(5773)
density_clusters <- dbscan::dbscan(
  as.matrix(post_centroids[, clr_names]),
  eps = 0.3,
  minPts = 5
)
cluster_counts <- as.data.frame(table(density_clusters$cluster))
names(cluster_counts) <- c("cluster", "cultivar_count")
write_result_csv(cluster_counts, "dbscan_cluster_counts.csv")

pca_model <- vegan::rda(high_yielders_clean[, clr_names])
pca_eigenvalues <- vegan::eigenvals(pca_model)
pca_variance <- data.frame(
  axis = paste0("PC", seq_along(pca_eigenvalues)),
  eigenvalue = as.numeric(pca_eigenvalues),
  proportion = as.numeric(pca_eigenvalues) / sum(pca_eigenvalues),
  cumulative = cumsum(as.numeric(pca_eigenvalues) / sum(pca_eigenvalues))
)
write_result_csv(pca_variance, "pca_variance.csv")

pca_sites <- as.data.frame(
  vegan::scores(pca_model, choices = c(1, 2), display = "sites")
)
pca_sites$sample_id <- high_yielders_clean$sample_id
pca_sites$Cultivar <- high_yielders_clean$Cultivar
pca_sites$Maturity5 <- as.character(high_yielders_clean$Maturity5)
pca_sites$RendVendable <- high_yielders_clean$RendVendable
write_result_csv(pca_sites, "pca_scores.csv")

pca_loadings <- as.data.frame(
  vegan::scores(pca_model, choices = c(1, 2), display = "species")
)
pca_loadings$component <- rownames(pca_loadings)
rownames(pca_loadings) <- NULL
write_result_csv(pca_loadings, "pca_loadings.csv")

loading_correlations <- stats::cor(pca_loadings[, c("PC1", "PC2")])
write_result_csv(
  data.frame(
    variable = rownames(loading_correlations),
    PC1 = loading_correlations[, 1],
    PC2 = loading_correlations[, 2]
  ),
  "pca_loading_axis_correlations.csv"
)

# ---------------------------------------------------------------------------
# 6. Self-built Skill extension: PERMANOVA and dispersion by maturity
# ---------------------------------------------------------------------------

analytical_data <- leaf_data[
  complete_ionome & flowering_10pct & not_trial_2 &
    leaf_data$yieldClass %in% c("HY", "LY"),
]
rownames(analytical_data) <- NULL
write_result_csv(
  analytical_data[
    ,
    c(
      "sample_id",
      "NoEssai",
      "NoBloc",
      "NoTraitement",
      "Annee",
      "Cultivar",
      "Maturity5",
      "AnalyseFoliaireStade",
      "RendVendable",
      "rv_cut",
      "yieldClass",
      component_names,
      clr_names
    )
  ],
  "analytical_analysis_set.csv"
)

skill_centroids <- post_outlier_medians
centroid_components <- exp(as.matrix(skill_centroids[, clr_names]))
centroid_components <- sweep(
  centroid_components,
  1,
  rowSums(centroid_components),
  "/"
)
skill_distance <- vegan::vegdist(
  centroid_components,
  method = "robust.aitchison"
)
skill_euclidean <- stats::dist(
  as.matrix(skill_centroids[, clr_names]),
  method = "euclidean"
)
distance_max_difference <- max(abs(as.numeric(skill_distance - skill_euclidean)))

set.seed(20261214)
permanova_model <- vegan::adonis2(
  skill_distance ~ Maturity5,
  data = skill_centroids,
  permutations = 999,
  by = "terms"
)
permanova_table <- as.data.frame(permanova_model)
permanova_table$term <- rownames(permanova_table)
rownames(permanova_table) <- NULL
names(permanova_table)[names(permanova_table) == "Pr(>F)"] <- "p_value"
write_result_csv(permanova_table, "skill_permanova_maturity.csv")

set.seed(20261214)
dispersion_model <- vegan::betadisper(
  skill_distance,
  skill_centroids$Maturity5,
  type = "median"
)
dispersion_test <- vegan::permutest(
  dispersion_model,
  permutations = 999
)
dispersion_table <- as.data.frame(dispersion_test$tab)
dispersion_table$term <- rownames(dispersion_table)
rownames(dispersion_table) <- NULL
names(dispersion_table)[
  names(dispersion_table) %in% c("Pr(>F)", "Pr(>F) " )
] <- "p_value"
write_result_csv(dispersion_table, "skill_dispersion_maturity.csv")

dispersion_sites <- data.frame(
  sample_id = skill_centroids$Cultivar,
  Maturity5 = as.character(skill_centroids$Maturity5),
  distance_to_median = dispersion_model$distances
)
write_result_csv(dispersion_sites, "skill_dispersion_distances.csv")

# ---------------------------------------------------------------------------
# 7. Published true-negative reference and perturbation example
# ---------------------------------------------------------------------------

true_negatives <- author_train[
  author_train$yieldClass == "HY" & author_train$pred_yield == "HY",
]

tn_means_reproduced <- aggregate(
  true_negatives[, clr_names],
  by = list(Cultivar = true_negatives$Cultivar),
  FUN = mean
)
tn_mean_comparison <- merge(
  tn_means_reproduced,
  author_tn_means,
  by = "Cultivar",
  suffixes = c("_reproduced", "_published")
)
tn_mean_differences <- vapply(
  clr_names,
  function(column) {
    max(
      abs(
        tn_mean_comparison[[paste0(column, "_reproduced")]] -
          tn_mean_comparison[[paste0(column, "_published")]]
      ),
      na.rm = TRUE
    )
  },
  numeric(1)
)

reference_cultivars <- unique(true_negatives$Cultivar)
train_audit <- author_train[
  author_train$Cultivar %in% reference_cultivars,
]

distance_to_reference <- function(data) {
  output <- data.frame(
    distance = rep(NA_real_, nrow(data)),
    reference_row = rep(NA_integer_, nrow(data))
  )
  for (i in seq_len(nrow(data))) {
    cultivar_name <- data$Cultivar[i]
    reference_matrix <- as.matrix(
      true_negatives[
        true_negatives$Cultivar == cultivar_name,
        clr_names,
      ]
    )
    observed <- as.numeric(data[i, clr_names])
    distances <- sqrt(
      rowSums(
        sweep(reference_matrix, 2, observed, "-")^2
      )
    )
    output$reference_row[i] <- which.min(distances)
    output$distance[i] <- distances[output$reference_row[i]]
  }
  output
}

train_audit_distances <- distance_to_reference(train_audit)
train_audit$distance <- train_audit_distances$distance
train_audit$reference_row <- train_audit_distances$reference_row
train_imbalanced <- train_audit[train_audit$distance > 0, ]
most_imbalanced <- train_imbalanced[
  which.max(train_imbalanced$distance),
]

closest_reference <- true_negatives[
  true_negatives$Cultivar == most_imbalanced$Cultivar,
][most_imbalanced$reference_row, ]

close_to_one <- function(clr_vector) {
  exponentiated <- exp(as.numeric(clr_vector))
  exponentiated / sum(exponentiated)
}

observed_composition <- close_to_one(most_imbalanced[1, clr_names])
reference_composition <- close_to_one(closest_reference[1, clr_names])
clr_difference <- as.numeric(
  closest_reference[1, clr_names] - most_imbalanced[1, clr_names]
)
perturbation_vector <- close_to_one(clr_difference)

perturbation_example <- data.frame(
  vector = c("observed", "reference", "perturbation"),
  rbind(
    observed_composition,
    reference_composition,
    perturbation_vector
  )
)
names(perturbation_example) <- c("vector", component_names)
write_result_csv(perturbation_example, "perturbation_example.csv")

published_perturbation <- list(
  observed = c(N = 0.0601, P = 0.0037, K = 0.0355, Ca = 0.0048, Mg = 0.0032, Fv = 0.8919),
  reference = c(N = 0.0561, P = 0.0036, K = 0.0603, Ca = 0.0184, Mg = 0.0052, Fv = 0.8565),
  perturbation = c(N = 0.0919, P = 0.0965, K = 0.1696, Ca = 0.3832, Mg = 0.1629, Fv = 0.0959)
)
reproduced_perturbation <- lapply(
  c("observed", "reference", "perturbation"),
  function(label) {
    values <- as.numeric(
      perturbation_example[perturbation_example$vector == label, component_names]
    )
    names(values) <- component_names
    values
  }
)
names(reproduced_perturbation) <- c("observed", "reference", "perturbation")
perturbation_round_match <- all(mapply(
  function(reproduced, published) {
    isTRUE(all.equal(
      as.numeric(reproduced),
      as.numeric(published),
      tolerance = 6e-4,
      check.attributes = FALSE
    ))
  },
  reproduced_perturbation,
  published_perturbation
))

# ---------------------------------------------------------------------------
# 8. Reproduction checklist
# ---------------------------------------------------------------------------

analytical_rows <- nrow(analytical_data)
analytical_trials <- length(unique(analytical_data$NoEssai))
analytical_cultivars <- length(unique(analytical_data$Cultivar))
analytical_years <- paste(
  range(analytical_data$Annee, na.rm = TRUE),
  collapse = "-"
)

reproduction_checks <- data.frame(
  item = c(
    "analytical_observations",
    "analytical_trials",
    "analytical_cultivars",
    "high_yielders_before_outlier",
    "multivariate_outliers",
    "high_yielders_after_outlier",
    "high_yield_mean",
    "low_yield_mean",
    "dbscan_dense_groups",
    "imputation_max_abs_difference",
    "clr_max_abs_difference",
    "vegan_rclr_vs_published_clr",
    "high_yield_median_clr_max_abs_difference",
    "true_negative_reference_means_max_abs_difference",
    "true_negative_specimens",
    "perturbation_aitchison_distance",
    "perturbation_components_rounding_match"
  ),
  published = c(
    "3382",
    "151 in article text; 201 in public dfml output",
    "47",
    "1334",
    "144",
    "1190",
    "40.5",
    "24.8 in article text; 25.8 in public code/data",
    "single cluster / no group partition",
    "author output reference",
    "author output reference",
    "same coordinates",
    "S2/author median table",
    "S3/author mean table",
    "783 in article; 778 in public model output",
    "1.135 in article; public model output is version-dependent",
    "article values rounded to four decimals"
  ),
  reproduced = c(
    as.character(analytical_rows),
    as.character(analytical_trials),
    as.character(analytical_cultivars),
    as.character(high_yielders_pre_outlier),
    as.character(outlier_count),
    as.character(high_yielders_post_outlier),
    sprintf("%.1f", unname(mean_yield["HY"])),
    sprintf("%.1f", unname(mean_yield["LY"])),
    paste0(
      "non-noise clusters=",
      length(setdiff(unique(density_clusters$cluster), 0))
    ),
    format(imputation_max_difference, scientific = TRUE),
    format(clr_max_difference, scientific = TRUE),
    format(rclr_clr_max_difference, scientific = TRUE),
    format(max(median_differences), scientific = TRUE),
    format(max(tn_mean_differences), scientific = TRUE),
    as.character(nrow(true_negatives)),
    sprintf("%.3f", most_imbalanced$distance),
    ifelse(perturbation_round_match, "yes", "no")
  ),
  status = c(
    ifelse(analytical_rows == 3382L, "matched", "different"),
    ifelse(analytical_trials == 201L, "source_version_difference", "different"),
    ifelse(analytical_cultivars == 47L, "matched", "different"),
    ifelse(high_yielders_pre_outlier == 1334L, "matched", "different"),
    ifelse(outlier_count == 144L, "matched", "different"),
    ifelse(high_yielders_post_outlier == 1190L, "matched", "different"),
    ifelse(abs(unname(mean_yield["HY"]) - 40.5) < 0.05, "matched", "different"),
    ifelse(abs(unname(mean_yield["LY"]) - 25.8) < 0.05, "source_version_difference", "different"),
    ifelse(length(setdiff(unique(density_clusters$cluster), 0)) <= 1L, "matched", "different"),
    ifelse(imputation_max_difference < 1e-8, "matched", "different"),
    ifelse(clr_max_difference < 1e-8, "matched", "different"),
    ifelse(rclr_clr_max_difference < 1e-8, "equivalent", "different"),
    ifelse(max(median_differences) < 1e-8, "matched", "different"),
    ifelse(max(tn_mean_differences) < 1e-8, "matched", "different"),
    ifelse(nrow(true_negatives) == 778L, "source_version_difference", "different"),
    ifelse(abs(most_imbalanced$distance - 1.346) < 0.002, "source_version_difference", "different"),
    ifelse(perturbation_round_match, "matched_at_published_precision", "source_version_difference")
  ),
  note = c(
    "Filtered to 10% flowering, complete ionome, trial 2 excluded",
    "Article reports 151 trials; current public author dfml has 201 trial IDs",
    "Cultivar labels after published maturity corrections",
    "65th percentile yield cut-off within cultivar",
    "sign1 multivariate outlier rule, cultivars with n >= 20",
    "Used for DBSCAN and PCA",
    "Mg ha-1, reported to one decimal",
    "Article reports 24.8; current public code/data yields 25.8",
    "DBSCAN eps=0.3, minPts=5",
    "Aitchison KNN, k=6, seed=628125",
    "Six-part CLR including filling value Fv",
    "vegan decostand(method='rclr') on strictly positive components",
    "Publisher/base-code cultivar median comparison",
    "Author-released prediction output; S3 table audit",
    "Article reports 783; current public kNN output has 778",
    "Model-dependent example: article 1.135; current public kNN output 1.346",
    "Current public predictions no longer reproduce exact article example"
  ),
  stringsAsFactors = FALSE
)
write_result_csv(reproduction_checks, "reproduction_checklist.csv")

# ---------------------------------------------------------------------------
# 9. Figures
# ---------------------------------------------------------------------------

colors <- c(
  "early" = "#4361ee",
  "early mid-season" = "#1f9d78",
  "mid-season" = "#d68a1f",
  "mid-season late" = "#d94d5c",
  "late" = "#7b61ff"
)

png(
  file.path(figures_dir, "pca_ionome.png"),
  width = 1800,
  height = 1050,
  res = 170
)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1.5))
point_colors <- colors[pca_sites$Maturity5]
plot(
  pca_sites$PC1,
  pca_sites$PC2,
  pch = 19,
  cex = 0.45,
  col = adjustcolor(point_colors, alpha.f = 0.48),
  xlab = sprintf("PC1 (%.1f%%)", 100 * pca_variance$proportion[1]),
  ylab = sprintf("PC2 (%.1f%%)", 100 * pca_variance$proportion[2]),
  main = "A. High-yielder ionomes",
  bty = "l"
)
abline(h = 0, v = 0, col = "grey80", lty = 2)
legend(
  "topright",
  legend = names(colors),
  col = colors,
  pch = 19,
  bty = "n",
  cex = 0.72
)
plot(
  0,
  0,
  type = "n",
  xlim = range(pca_loadings[, c("PC1", "PC2")]) * 1.18,
  ylim = range(pca_loadings[, c("PC1", "PC2")]) * 1.18,
  xlab = "PC1 loading",
  ylab = "PC2 loading",
  main = "B. CLR component loadings",
  bty = "l"
)
abline(h = 0, v = 0, col = "grey80", lty = 2)
arrows(
  0,
  0,
  pca_loadings$PC1,
  pca_loadings$PC2,
  length = 0.09,
  lwd = 2,
  col = "#15213b"
)
text(
  pca_loadings$PC1 * 1.08,
  pca_loadings$PC2 * 1.08,
  labels = pca_loadings$component,
  cex = 0.9,
  font = 2
)
dev.off()

heatmap_matrix <- as.matrix(
  post_outlier_medians[
    order(post_outlier_medians$Cultivar),
    clr_names
  ]
)
rownames(heatmap_matrix) <- sort(post_outlier_medians$Cultivar)
colnames(heatmap_matrix) <- component_names
png(
  file.path(figures_dir, "cultivar_clr_centroids.png"),
  width = 1450,
  height = 1900,
  res = 170
)
par(mar = c(5, 10, 2, 6))
image(
  t(heatmap_matrix),
  col = hcl.colors(80, "Blue-Red 3", rev = TRUE),
  axes = FALSE,
  xlab = "",
  ylab = "",
  main = "Post-outlier cultivar median CLR coordinates"
)
axis(1, at = seq(0, 1, length.out = ncol(heatmap_matrix)), labels = component_names)
axis(2, at = seq(0, 1, length.out = nrow(heatmap_matrix)), labels = rownames(heatmap_matrix), las = 2, cex.axis = 0.55)
box()
dev.off()

png(
  file.path(figures_dir, "perturbation_example.png"),
  width = 1500,
  height = 1000,
  res = 170
)
par(mar = c(7.5, 4.5, 2.5, 1.5))
barplot(
  as.matrix(perturbation_example[, component_names]),
  beside = TRUE,
  col = c("#4361ee", "#1f9d78", "#d68a1f"),
  names.arg = component_names,
  ylab = "Closed compositional proportion",
  xlab = "",
  main = "Most imbalanced sample, closest reference and perturbation vector"
)
legend(
  "bottom",
  legend = c("Observed", "Closest reference", "Perturbation vector"),
  fill = c("#4361ee", "#1f9d78", "#d68a1f"),
  bty = "n",
  horiz = TRUE,
  inset = c(0, -0.19),
  xpd = TRUE
)
dev.off()

png(
  file.path(figures_dir, "maturity_dispersion.png"),
  width = 1500,
  height = 900,
  res = 170
)
par(mar = c(4.5, 9.5, 2.5, 1.5))
boxplot(
  distance_to_median ~ Maturity5,
  data = dispersion_sites,
  horizontal = TRUE,
  col = adjustcolor(colors[levels(dispersion_sites$Maturity5)], alpha.f = 0.55),
  las = 1,
  xlab = "Distance to maturity-class median",
  ylab = "",
  main = "Dispersion in robust Aitchison composition space"
)
dev.off()

# ---------------------------------------------------------------------------
# 10. Machine-readable summary, manifests and session information
# ---------------------------------------------------------------------------

summarize_term <- function(table, term_name) {
  row <- table[table$term == term_name, , drop = FALSE]
  unname(as.list(row[1, ]))
}

summary_json <- list(
  paper = list(
    title = "Cultivar-specific nutritional status of potato (Solanum tuberosum L.) crops",
    authors = c(
      "Zonlehoua Coulibali",
      "Athyna N. Cambouris",
      "Serge-Etienne Parent"
    ),
    journal = "PLOS ONE",
    year = 2020,
    doi = "10.1371/journal.pone.0230458",
    article_url = "https://doi.org/10.1371/journal.pone.0230458",
    code_repository = "https://github.com/rgoals/2019_Potatocrop-nutritional-status",
    code_commit = readLines("source/author-repro/SOURCE_COMMIT.txt", warn = FALSE)
  ),
  dataset = list(
    raw_rows = nrow(raw_data),
    raw_columns = ncol(raw_data),
    imputed_rows = nrow(leaf_data),
    analytical_rows = analytical_rows,
    analytical_trials = analytical_trials,
    analytical_cultivars = analytical_cultivars,
    years = analytical_years,
    high_yielders_pre_outlier = high_yielders_pre_outlier,
    outliers_removed = outlier_count,
    high_yielders_post_outlier = high_yielders_post_outlier,
    mean_high_yield = unname(mean_yield["HY"]),
    mean_low_yield = unname(mean_yield["LY"])
  ),
  preprocessing = list(
    missing_audit = missing_audit,
    imputation_max_abs_difference = imputation_max_difference,
    clr_max_abs_difference = clr_max_difference,
    vegan_rclr_vs_published_clr_max_abs_difference = rclr_clr_max_difference,
    high_yield_medians_max_abs_difference = max(median_differences),
    true_negative_means_max_abs_difference = max(tn_mean_differences)
  ),
  dbscan = list(
    eps = 0.3,
    min_pts = 5,
    non_noise_clusters = length(setdiff(unique(density_clusters$cluster), 0)),
    noise_cultivars = sum(density_clusters$cluster == 0),
    cluster_counts = cluster_counts
  ),
  pca = list(
    variance = pca_variance,
    loadings = pca_loadings,
    sites_n = nrow(pca_sites)
  ),
  skill_extension = list(
    distance = "robust.aitchison",
    distance_max_abs_difference = distance_max_difference,
    unit = "post-outlier cultivar centroid",
    units_n = nrow(skill_centroids),
    permutations = 999,
    seed = 20261214,
    strata = "none: cultivar centroid is the independent unit; avoids trial-level pseudoreplication",
    permanova = permanova_table,
    dispersion = dispersion_table,
    dispersion_sites = dispersion_sites
  ),
  perturbation = list(
    true_negatives = nrow(true_negatives),
    cultivar = unique(most_imbalanced$Cultivar),
    aitchison_distance = most_imbalanced$distance,
    components = perturbation_example,
    published_precision_match = perturbation_round_match
  ),
  checks = reproduction_checks,
  figures = c(
    "results/figures/pca_ionome.png",
    "results/figures/cultivar_clr_centroids.png",
    "results/figures/perturbation_example.png",
    "results/figures/maturity_dispersion.png"
  )
)

jsonlite::write_json(
  summary_json,
  file.path(results_dir, "reproduction_summary.json"),
  auto_unbox = TRUE,
  pretty = TRUE,
  na = "null",
  digits = 10
)

web_data_path <- file.path("..", "assets", "case-study", "data.js")
dir.create(dirname(web_data_path), recursive = TRUE, showWarnings = FALSE)
web_data <- summary_json
web_data$pca$sites <- pca_sites[
  ,
  c("sample_id", "Cultivar", "Maturity5", "RendVendable", "PC1", "PC2")
]
web_data$cultivarCentroids <- post_outlier_medians
web_data$yieldCutoffs <- data.frame(
  Cultivar = names(cut_lookup),
  yield_cutoff = as.numeric(cut_lookup)
)
cat(
  "window.CASE_STUDY_DATA = ",
  jsonlite::toJSON(
    web_data,
    auto_unbox = TRUE,
    na = "null",
    digits = 8
  ),
  ";\n",
  sep = "",
  file = web_data_path
)

manifest_lines <- c(
  paste0("generated_at_utc=", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  paste0("paper_doi=10.1371/journal.pone.0230458"),
  paste0("input_rows=", nrow(raw_data)),
  paste0("input_md5=", unname(tools::md5sum("data/pone.0230458.s001.csv"))),
  paste0("imputation_seed=628125"),
  paste0("dbscan_seed=5773"),
  paste0("skill_seed=20261214"),
  paste0("skill_permutations=999"),
  "skill_extension_unit=post_outlier_cultivar_centroids_n47",
  "skill_extension_strata=none",
  paste0("r_version=", R.version.string),
  paste0("vegan_version=", as.character(utils::packageVersion("vegan"))),
  paste0(
    "robCompositions_version=",
    as.character(utils::packageVersion("robCompositions"))
  ),
  paste0("mvoutlier_version=", as.character(utils::packageVersion("mvoutlier"))),
  paste0("dbscan_version=", as.character(utils::packageVersion("dbscan"))),
  "transformations=rclr_or_clr_with_filling_value; robust_aitchison_distance",
  "varpart=not_applicable: no independent soil/covariate block in this dataset",
  "envfit=not_applicable: no external environmental matrix in this dataset"
)
writeLines(manifest_lines, file.path(results_dir, "analysis_manifest.txt"))
session_lines <- sub(
  "[[:space:]]+$",
  "",
  capture.output(utils::sessionInfo())
)
writeLines(session_lines, file.path(results_dir, "sessionInfo.txt"))

cat(
  sprintf(
    "Completed reproduction: %d analytical observations, %d trials, %d cultivars.\n",
    analytical_rows,
    analytical_trials,
    analytical_cultivars
  )
)
cat(
  sprintf(
    "High yielders: %d -> %d after %d outliers; DBSCAN non-noise clusters: %d.\n",
    high_yielders_pre_outlier,
    high_yielders_post_outlier,
    outlier_count,
    length(setdiff(unique(density_clusters$cluster), 0))
  )
)
cat(
  sprintf(
    "Published perturbation example: distance %.3f; rounding match: %s.\n",
    most_imbalanced$distance,
    perturbation_round_match
  )
)

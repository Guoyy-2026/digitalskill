#!/usr/bin/env Rscript

# Reproducible multivariate workflow for paired soil and tree/leaf nutrients.
# Every vegan call used here is documented in the cloned gh-pages reference.

parse_args <- function(args) {
  defaults <- list(
    input = NULL,
    output = NULL,
    sample_col = "sample_id",
    soil_cols = NULL,
    tree_cols = NULL,
    group_col = NULL,
    strata_col = NULL,
    covariate_cols = NULL,
    distance = "robust.aitchison",
    permutations = "999",
    seed = "20261214",
    lib_path = NULL
  )

  if (any(args %in% c("-h", "--help"))) {
    cat(
      paste0(
        "Usage:\n",
        "  Rscript analyze_nutrients.R --input FILE --output DIR \\\n",
        "    --sample-col NAME --soil-cols CSV --tree-cols CSV \\\n",
        "    [--group-col NAME] [--strata-col NAME] [--covariate-cols CSV] \\\n",
        "    [--distance robust.aitchison] [--permutations 999] [--seed 20261214] \\\n",
        "    [--lib-path ASCII_LIBRARY_PATH]\n\n",
        "The input must be a CSV with one row per sample. Soil and tree columns\n",
        "must be numeric and disjoint. Tree/leaf nutrients are transformed by\n",
        "vegan::decostand(method = 'rclr'). Use a separate covariate block for\n",
        "pH, altitude, management and other non-compositional variables.\n"
      )
    )
    quit(save = "no", status = 0)
  }

  if (length(args) %% 2L != 0L) {
    stop("Arguments must be supplied as --name value pairs.")
  }

  out <- defaults
  if (length(args)) {
    for (i in seq(1L, length(args), by = 2L)) {
      key <- sub("^--", "", args[[i]])
      key <- gsub("-", "_", key, fixed = TRUE)
      if (!key %in% names(out)) {
        stop("Unknown option: ", args[[i]])
      }
      out[[key]] <- args[[i + 1L]]
    }
  }
  out
}

split_cols <- function(x) {
  if (is.null(x) || !nzchar(trimws(x))) return(character())
  trimws(strsplit(x, ",", fixed = TRUE)[[1]])
}

assert_scalar <- function(x, name) {
  if (is.null(x) || length(x) != 1L || !nzchar(trimws(x))) {
    stop("Missing required argument --", gsub("_", "-", name), ".")
  }
  trimws(x)
}

as_integer_arg <- function(x, name, minimum) {
  value <- suppressWarnings(as.integer(x))
  if (is.na(value) || value < minimum) {
    stop(name, " must be an integer >= ", minimum, ".")
  }
  value
}

numeric_block <- function(data, columns, block_name) {
  result <- data[, columns, drop = FALSE]
  bad <- vapply(
    result,
    function(x) any(!is.na(x) & is.na(suppressWarnings(as.numeric(x)))),
    logical(1)
  )
  if (any(bad)) {
    stop(
      "Non-numeric values found in ", block_name, " columns: ",
      paste(names(result)[bad], collapse = ", ")
    )
  }
  result[] <- lapply(result, as.numeric)
  result
}

prepare_covariates <- function(data, columns) {
  if (!length(columns)) return(data.frame(row.names = seq_len(nrow(data))))
  result <- data[, columns, drop = FALSE]
  for (name in names(result)) {
    if (is.character(result[[name]])) result[[name]] <- factor(result[[name]])
  }
  result
}

summarize_block <- function(data, block) {
  do.call(
    rbind,
    lapply(names(data), function(name) {
      x <- data[[name]]
      finite <- x[is.finite(x)]
      mean_x <- if (length(finite)) mean(finite) else NA_real_
      sd_x <- if (length(finite) > 1L) stats::sd(finite) else NA_real_
      data.frame(
        block = block,
        variable = name,
        n_nonmissing = sum(!is.na(x)),
        n_zero = sum(!is.na(x) & x == 0),
        n_negative = sum(!is.na(x) & x < 0),
        minimum = if (length(finite)) min(finite) else NA_real_,
        median = if (length(finite)) stats::median(finite) else NA_real_,
        mean = mean_x,
        maximum = if (length(finite)) max(finite) else NA_real_,
        sd = sd_x,
        cv_percent = if (
          is.finite(sd_x) && is.finite(mean_x) && mean_x != 0
        ) 100 * sd_x / abs(mean_x) else NA_real_,
        stringsAsFactors = FALSE
      )
    })
  )
}

format_number <- function(x, digits = 3L) {
  if (length(x) != 1L || is.na(x)) return("NA")
  formatC(x, digits = digits, format = "f")
}

format_p <- function(p) {
  if (length(p) != 1L || is.na(p)) return("NA")
  if (p < 0.001) return(formatC(p, digits = 3, format = "e"))
  format_number(p, 4L)
}

extract_envfit <- function(fit) {
  rows <- list()
  if (!is.null(fit$vectors)) {
    p <- fit$vectors$pvals
    r2 <- unname(fit$vectors$r)
    variable_names <- names(p)
    if (length(variable_names) != length(p)) {
      variable_names <- names(fit$vectors$r)
    }
    if (length(variable_names) != length(p)) {
      variable_names <- paste0("vector_", seq_along(p))
    }
    rows[[length(rows) + 1L]] <- data.frame(
      variable = variable_names,
      type = "vector",
      r2 = as.numeric(r2),
      p_value = as.numeric(p),
      stringsAsFactors = FALSE
    )
  }
  if (!is.null(fit$factors)) {
    p <- fit$factors$pvals
    r2 <- unname(fit$factors$r)
    variable_names <- names(p)
    if (length(variable_names) != length(p)) {
      variable_names <- names(fit$factors$r)
    }
    if (length(variable_names) != length(p)) {
      variable_names <- paste0("factor_", seq_along(p))
    }
    rows[[length(rows) + 1L]] <- data.frame(
      variable = variable_names,
      type = "factor",
      r2 = as.numeric(r2),
      p_value = as.numeric(p),
      stringsAsFactors = FALSE
    )
  }
  if (!length(rows)) {
    return(data.frame(
      variable = character(), type = character(), r2 = numeric(),
      p_value = numeric(), p_adjusted_bh = numeric()
    ))
  }
  table <- do.call(rbind, rows)
  table$p_adjusted_bh <- stats::p.adjust(table$p_value, method = "BH")
  table[order(table$p_adjusted_bh, -table$r2), , drop = FALSE]
}

save_base_plot <- function(path, plot_function, width = 1800L, height = 1400L) {
  grDevices::png(path, width = width, height = height, res = 150)
  ok <- TRUE
  message <- NULL
  tryCatch(
    plot_function(),
    error = function(error) {
      ok <<- FALSE
      message <<- conditionMessage(error)
      graphics::plot.new()
      graphics::title("Plot unavailable")
      graphics::text(0.5, 0.5, message)
    }
  )
  grDevices::dev.off()
  if (!ok) warning("Plot failed: ", path, ": ", message)
  invisible(ok)
}

write_markdown_table <- function(data, connection, max_rows = 30L) {
  if (is.null(data) || !nrow(data)) {
    writeLines("_No result available._", connection)
    return(invisible(NULL))
  }
  data <- utils::head(data, max_rows)
  lines <- character(nrow(data) + 2L)
  lines[1L] <- paste0("| ", paste(names(data), collapse = " | "), " |")
  lines[2L] <- paste0("| ", paste(rep("---", ncol(data)), collapse = " | "), " |")
  for (i in seq_len(nrow(data))) {
    lines[i + 2L] <- paste0(
      "| ",
      paste(
        vapply(data[i, , drop = FALSE], function(x) {
          if (is.numeric(x)) {
            if (is.na(x)) "NA" else format(x, digits = 5, scientific = FALSE)
          } else {
            as.character(x)
          }
        }, character(1)),
        collapse = " | "
      ),
      " |"
    )
  }
  writeLines(lines, connection)
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
input_file <- assert_scalar(args$input, "input")
output_base <- assert_scalar(args$output, "output")
sample_col <- assert_scalar(args$sample_col, "sample_col")
soil_cols <- split_cols(args$soil_cols)
tree_cols <- split_cols(args$tree_cols)
covariate_cols <- split_cols(args$covariate_cols)
group_col <- if (is.null(args$group_col) || !nzchar(args$group_col)) NULL else trimws(args$group_col)
strata_col <- if (is.null(args$strata_col) || !nzchar(args$strata_col)) NULL else trimws(args$strata_col)
permutations <- as_integer_arg(args$permutations, "--permutations", 0L)
seed <- as_integer_arg(args$seed, "--seed", 0L)

if (!length(soil_cols) || !length(tree_cols)) {
  stop("--soil-cols and --tree-cols must each contain at least one column.")
}
if (length(intersect(soil_cols, tree_cols))) {
  stop(
    "Soil and tree blocks overlap: ",
    paste(intersect(soil_cols, tree_cols), collapse = ", ")
  )
}
if (length(intersect(covariate_cols, c(soil_cols, tree_cols)))) {
  stop(
    "Covariate columns must be separate from nutrient blocks: ",
    paste(intersect(covariate_cols, c(soil_cols, tree_cols)), collapse = ", ")
  )
}
if (!file.exists(input_file)) stop("Input file does not exist: ", input_file)

if (!is.null(args$lib_path) && nzchar(args$lib_path)) {
  .libPaths(c(args$lib_path, .libPaths()))
}
if (!requireNamespace("vegan", quietly = TRUE)) {
  stop(
    "The vegan package is not available. Install it from CRAN or the official ",
    "vegandevs R-universe, then supply --lib-path if it is in a nonstandard library."
  )
}

set.seed(seed)
dir.create(output_base, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output_base)) stop("Could not create output directory: ", output_base)
run_dir <- file.path(
  output_base,
  paste0("nutrient_run_", format(Sys.time(), "%Y%m%d_%H%M%S"))
)
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(run_dir)) stop("Could not create run directory: ", run_dir)

raw_data <- utils::read.csv(
  input_file,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN", "NULL")
)
names(raw_data) <- trimws(names(raw_data))

required <- unique(c(sample_col, soil_cols, tree_cols, covariate_cols, group_col, strata_col))
missing_columns <- setdiff(required, names(raw_data))
if (length(missing_columns)) {
  stop("Missing columns: ", paste(missing_columns, collapse = ", "))
}
if (anyDuplicated(raw_data[[sample_col]])) {
  stop("Sample identifiers are not unique in column: ", sample_col)
}

soil_data <- numeric_block(raw_data, soil_cols, "soil")
tree_data <- numeric_block(raw_data, tree_cols, "tree")
covariate_data <- prepare_covariates(raw_data, covariate_cols)

analysis_frame <- data.frame(
  .sample_id = raw_data[[sample_col]],
  soil_data,
  tree_data,
  covariate_data,
  check.names = FALSE
)
if (!is.null(group_col)) analysis_frame[[group_col]] <- factor(raw_data[[group_col]])
if (!is.null(strata_col)) analysis_frame[[strata_col]] <- factor(raw_data[[strata_col]])

complete_rows <- stats::complete.cases(analysis_frame)
analysis_frame <- analysis_frame[complete_rows, , drop = FALSE]
if (nrow(analysis_frame) < 5L) {
  stop("Fewer than 5 complete samples remain.")
}

soil_complete <- analysis_frame[, soil_cols, drop = FALSE]
tree_complete <- analysis_frame[, tree_cols, drop = FALSE]
covariate_complete <- analysis_frame[, covariate_cols, drop = FALSE]

if (any(tree_complete < 0)) stop("Tree nutrient data must be non-negative.")
if (any(rowSums(tree_complete) <= 0)) {
  stop("Every sample must contain at least one positive tree nutrient value.")
}
if (any(colSums(tree_complete) <= 0)) {
  bad <- names(tree_complete)[colSums(tree_complete) <= 0]
  stop("Tree nutrient columns contain only zeros: ", paste(bad, collapse = ", "))
}

usable_covariates <- covariate_cols[
  vapply(covariate_complete, function(x) length(unique(x)) > 1L, logical(1))
]
covariate_complete <- covariate_complete[, usable_covariates, drop = FALSE]
constraint_data <- cbind(soil_complete, covariate_complete)
if (ncol(constraint_data) >= nrow(analysis_frame)) {
  stop(
    "Too many explanatory columns for ", nrow(analysis_frame),
    " complete samples; reduce predictors or collect more samples."
  )
}

tree_rclr <- vegan::decostand(tree_complete, method = "rclr", impute = TRUE)
tree_rclr <- as.data.frame(tree_rclr)
names(tree_rclr) <- tree_cols

utils::write.csv(raw_data, file.path(run_dir, "input_original.csv"), row.names = FALSE, fileEncoding = "UTF-8")
utils::write.csv(analysis_frame, file.path(run_dir, "analysis_complete_cases.csv"), row.names = FALSE, fileEncoding = "UTF-8")
utils::write.csv(tree_rclr, file.path(run_dir, "tree_rclr.csv"), row.names = FALSE, fileEncoding = "UTF-8")

exploration <- rbind(
  summarize_block(soil_complete, "soil"),
  summarize_block(tree_complete, "tree"),
  summarize_block(tree_rclr, "tree_rclr")
)
utils::write.csv(exploration, file.path(run_dir, "exploration_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")

cleaning <- data.frame(
  metric = c(
    "input_rows", "complete_rows", "excluded_rows",
    "soil_columns", "tree_columns", "usable_covariate_columns",
    "group_levels", "permutation_count", "random_seed"
  ),
  value = c(
    nrow(raw_data), nrow(analysis_frame), nrow(raw_data) - nrow(analysis_frame),
    length(soil_cols), length(tree_cols), length(usable_covariates),
    if (!is.null(group_col)) nlevels(analysis_frame[[group_col]]) else 0L,
    permutations, seed
  )
)
utils::write.csv(cleaning, file.path(run_dir, "cleaning_audit.csv"), row.names = FALSE)

distance_warnings <- character()
distance_matrix <- withCallingHandlers(
  vegan::vegdist(tree_complete, method = args$distance),
  warning = function(warning) {
    distance_warnings <<- c(distance_warnings, conditionMessage(warning))
    invokeRestart("muffleWarning")
  }
)
if (any(!is.finite(as.vector(distance_matrix)))) {
  stop("The computed dissimilarity matrix contains non-finite values.")
}

pca_model <- vegan::rda(tree_rclr, scale = FALSE)
eigenvalues <- vegan::eigenvals(pca_model)
positive_total <- sum(eigenvalues[eigenvalues > 0])
variance_explained <- eigenvalues / positive_total
variance_table <- data.frame(
  axis = names(eigenvalues),
  eigenvalue = as.numeric(eigenvalues),
  proportion_explained = as.numeric(variance_explained),
  stringsAsFactors = FALSE
)
utils::write.csv(variance_table, file.path(run_dir, "pca_variance.csv"), row.names = FALSE)

site_scores <- as.data.frame(vegan::scores(pca_model, display = "sites"))
site_scores <- data.frame(
  sample_id = analysis_frame$.sample_id,
  site_scores,
  check.names = FALSE
)
utils::write.csv(site_scores, file.path(run_dir, "pca_site_scores.csv"), row.names = FALSE, fileEncoding = "UTF-8")

envfit_table <- NULL
envfit_model <- NULL
if (ncol(constraint_data) > 0L) {
  envfit_model <- vegan::envfit(
    pca_model,
    constraint_data,
    permutations = permutations,
    na.rm = FALSE
  )
  envfit_table <- extract_envfit(envfit_model)
  utils::write.csv(envfit_table, file.path(run_dir, "ordination_environment_fit.csv"), row.names = FALSE)
}

constrained_model <- vegan::rda(tree_rclr ~ ., data = constraint_data)
constrained_r2 <- vegan::RsquareAdj(constrained_model)
constrained_global <- suppressWarnings(as.data.frame(
  vegan::anova.cca(constrained_model, permutations = permutations)
))
utils::write.csv(constrained_global, file.path(run_dir, "constrained_rda_global_test.csv"))
constrained_terms <- suppressWarnings(as.data.frame(
  vegan::anova.cca(constrained_model, permutations = permutations, by = "margin")
))
utils::write.csv(constrained_terms, file.path(run_dir, "constrained_rda_marginal_terms.csv"))
constrained_axis <- suppressWarnings(as.data.frame(
  vegan::anova.cca(constrained_model, permutations = permutations, by = "axis")
))
utils::write.csv(constrained_axis, file.path(run_dir, "constrained_rda_axis_test.csv"))

partition_model <- NULL
partition_table <- NULL
if (length(usable_covariates) > 0L) {
  partition_model <- suppressWarnings(
    vegan::varpart(tree_rclr, soil_complete, covariate_complete)
  )
  partition_table <- partition_model$part$indfract
  partition_table <- data.frame(fraction = rownames(partition_table), partition_table)
  utils::write.csv(partition_table, file.path(run_dir, "variation_partition.csv"), row.names = FALSE)
}

group_levels <- if (!is.null(group_col)) analysis_frame[[group_col]] else NULL
group_test <- NULL
dispersion_model <- NULL
dispersion_test <- NULL
if (!is.null(group_levels)) {
  counts <- table(group_levels)
  if (length(counts) < 2L) {
    group_levels <- NULL
  } else if (any(counts < 2L)) {
    stop(
      "Each group needs at least 2 complete samples. Counts: ",
      paste(names(counts), counts, sep = "=", collapse = ", ")
    )
  }
}

if (!is.null(group_levels)) {
  group_formula <- stats::reformulate(group_col, response = "distance_matrix")
  adonis_arguments <- list(
    formula = group_formula,
    data = analysis_frame,
    permutations = permutations,
    by = "margin"
  )
  if (!is.null(strata_col)) {
    adonis_arguments$strata <- analysis_frame[[strata_col]]
  }
  group_test <- suppressWarnings(as.data.frame(do.call(vegan::adonis2, adonis_arguments)))
  group_test <- data.frame(term = rownames(group_test), group_test)
  utils::write.csv(group_test, file.path(run_dir, "permanova_group.csv"), row.names = FALSE)

  dispersion_model <- vegan::betadisper(distance_matrix, group_levels)
  dispersion_test <- vegan::permutest(
    dispersion_model,
    permutations = permutations,
    pairwise = FALSE
  )
  dispersion_table <- data.frame(
    term = rownames(dispersion_test$tab),
    dispersion_test$tab
  )
  utils::write.csv(dispersion_table, file.path(run_dir, "dispersion_test.csv"), row.names = FALSE)
}

group_colors <- rep("black", nrow(analysis_frame))
if (!is.null(group_levels)) {
  group_colors <- grDevices::hcl.colors(nlevels(group_levels), "Dark 3")[
    as.integer(group_levels)
  ]
}

save_base_plot(file.path(run_dir, "01_pca_ordination.png"), function() {
  vegan::ordiplot(pca_model, display = "sites", type = "n", main = "PCA of rclr tree nutrients")
  graphics::points(pca_model, display = "sites", pch = 16, col = group_colors)
  if (!is.null(group_levels) && min(table(group_levels)) >= 3L) {
    vegan::ordiellipse(
      pca_model,
      groups = group_levels,
      display = "sites",
      kind = "sd",
      conf = 0.95,
      label = TRUE,
      col = grDevices::hcl.colors(nlevels(group_levels), "Dark 3")
    )
  }
  if (!is.null(envfit_model)) {
    graphics::plot(envfit_model, p.max = 0.10, col = "darkred")
  }
})

save_base_plot(file.path(run_dir, "02_pca_screeplot.png"), function() {
  shown <- utils::head(variance_table, 10L)
  graphics::barplot(
    shown$proportion_explained,
    names.arg = shown$axis,
    ylab = "Proportion of variation",
    xlab = "PCA axis",
    main = "PCA scree plot",
    las = 2
  )
})

save_base_plot(file.path(run_dir, "03_tree_rclr_boxplot.png"), function() {
  graphics::boxplot(
    tree_rclr,
    las = 2,
    ylab = "rclr value",
    main = "Robust centered log-ratio tree nutrients"
  )
})

save_base_plot(file.path(run_dir, "04_constrained_rda.png"), function() {
  graphics::plot(constrained_model, main = "Constrained RDA: tree nutrients")
})

if (!is.null(partition_model)) {
  save_base_plot(file.path(run_dir, "05_variation_partition.png"), function() {
    suppressWarnings(
      graphics::plot(
        partition_model,
        bg = c("#DCEAF7", "#F8DDD3"),
        main = "Variation partitioning"
      )
    )
  })
}

if (!is.null(dispersion_model)) {
  save_base_plot(file.path(run_dir, "06_betadisper.png"), function() {
    graphics::plot(dispersion_model, main = "Multivariate group dispersion")
  })
  save_base_plot(file.path(run_dir, "07_betadisper_boxplot.png"), function() {
    graphics::boxplot(dispersion_model, main = "Distance to group centre")
  })
}

manifest_lines <- c(
  paste0("vegan_version=", utils::packageVersion("vegan")),
  paste0("input_file=", normalizePath(input_file, winslash = "/", mustWork = TRUE)),
  paste0("sample_column=", sample_col),
  paste0("soil_columns=", paste(soil_cols, collapse = ",")),
  paste0("tree_columns=", paste(tree_cols, collapse = ",")),
  paste0("covariate_columns=", paste(usable_covariates, collapse = ",")),
  paste0("group_column=", if (is.null(group_col)) "" else group_col),
  paste0("strata_column=", if (is.null(strata_col)) "" else strata_col),
  paste0("distance=", args$distance),
  paste0("tree_transformation=rclr"),
  paste0("permutations=", permutations),
  paste0("random_seed=", seed)
)
writeLines(manifest_lines, file.path(run_dir, "analysis_manifest.txt"), useBytes = TRUE)
writeLines(capture.output(utils::sessionInfo()), file.path(run_dir, "sessionInfo.txt"), useBytes = TRUE)
writeLines(distance_warnings, file.path(run_dir, "distance_warnings.txt"), useBytes = TRUE)

global_p <- NA_real_
if (nrow(constrained_global)) {
  p_column <- grep("^Pr", names(constrained_global), value = TRUE)
  if (length(p_column)) {
    global_p <- constrained_global[[p_column[1L]]][1L]
  }
}
constrained_conclusion <- if (
  is.finite(global_p) && global_p < 0.05
) {
  "The constrained soil/covariate model provided permutation-test evidence of association with the multivariate tree-nutrient profile; the adjusted R2 describes explained variation in this sample."
} else {
  "The constrained soil/covariate model did not provide permutation-test evidence of association with the multivariate tree-nutrient profile at alpha = 0.05."
}

group_sentence <- "No group PERMANOVA was requested."
group_conclusion <- "No group PERMANOVA was requested."
if (!is.null(group_test)) {
  group_row <- which(toupper(rownames(group_test)) == toupper(group_col))
  if (!length(group_row)) group_row <- which(group_test$term == group_col)
  if (length(group_row)) {
    p_column <- grep("^Pr", names(group_test), value = TRUE)
    r2_column <- grep("^R2$|R2", names(group_test), value = TRUE)
    f_column <- grep("^F$", names(group_test), value = TRUE)
    group_sentence <- paste0(
      "The ", group_col, " PERMANOVA term had F = ",
      if (length(f_column)) format_number(group_test[[f_column[1L]]][group_row[1L]]) else "NA",
      ", R2 = ",
      if (length(r2_column)) format_number(group_test[[r2_column[1L]]][group_row[1L]], 4L) else "NA",
      ", p = ",
      if (length(p_column)) format_p(group_test[[p_column[1L]]][group_row[1L]]) else "NA",
      "."
    )
    group_p <- if (length(p_column)) group_test[[p_column[1L]]][group_row[1L]] else NA_real_
    group_conclusion <- if (
      is.finite(group_p) && group_p < 0.05
    ) {
      "There was permutation-test evidence of a multivariate nutrient-profile difference among groups; magnitude is given by PERMANOVA R2 and must be interpreted with the dispersion result."
    } else {
      "The permutation test did not provide evidence of a multivariate nutrient-profile difference among groups at alpha = 0.05."
    }
  }
}

dispersion_sentence <- "No group dispersion comparison was run."
dispersion_conclusion <- "No group dispersion comparison was run."
if (!is.null(dispersion_test)) {
  p_column <- grep("^Pr", names(dispersion_test$tab), value = TRUE)
  dispersion_p <- if (length(p_column)) dispersion_test$tab[[p_column[1L]]][1L] else NA_real_
  dispersion_sentence <- paste0(
    "The distance-to-centre dispersion comparison had p = ",
    format_p(dispersion_p),
    "."
  )
  dispersion_conclusion <- if (
    is.finite(dispersion_p) && dispersion_p < 0.05
  ) {
    "Groups differed in multivariate dispersion at alpha = 0.05, so PERMANOVA location and dispersion effects are not cleanly separable for this design."
  } else {
    "The dispersion test did not provide evidence that within-group multivariate spread differed among groups at alpha = 0.05."
  }
}

partition_sentence <- "Variation partitioning was not run because no separate covariate block was supplied."
partition_conclusion <- partition_sentence
if (!is.null(partition_table)) {
  unique_soil <- partition_table$Adj.R.squared[
    grepl("\\[a\\].*X1", partition_table$fraction)
  ]
  unique_cov <- partition_table$Adj.R.squared[
    grepl("\\[b\\].*X2", partition_table$fraction)
  ]
  shared <- partition_table$Adj.R.squared[
    grepl("^\\[c\\]", partition_table$fraction)
  ]
  partition_sentence <- paste0(
    "Adjusted unique soil variation was ",
    if (length(unique_soil)) format_number(100 * max(unique_soil), 2L) else "NA",
    "%, adjusted unique covariate variation was ",
    if (length(unique_cov)) format_number(100 * max(unique_cov), 2L) else "NA",
    "%, and the shared adjusted fraction was ",
    if (length(shared)) format_number(100 * max(shared), 2L) else "NA",
    "%."
  )
  partition_conclusion <- if (
    any(partition_table$Adj.R.squared < 0, na.rm = TRUE)
  ) {
    "At least one adjusted variation-partition fraction was negative. Negative adjusted fractions are retained as model diagnostics and treated as no evidence of a unique contribution beyond model complexity."
  } else {
    "Variation partitioning separated adjusted unique and shared associations among the supplied explanatory blocks."
  }
}

top_env <- data.frame()
if (!is.null(envfit_table) && nrow(envfit_table)) {
  top_env <- envfit_table[
    envfit_table$p_adjusted_bh < 0.05,
    c("variable", "type", "r2", "p_value", "p_adjusted_bh"),
    drop = FALSE
  ]
  top_env <- utils::head(top_env, 10L)
}

report_path <- file.path(run_dir, "analysis_report.md")
report <- file(report_path, open = "wt", encoding = "UTF-8")
writeLines(c(
  "# Soil and tree nutrient multivariate analysis",
  "",
  "## Scope",
  "",
  "This report describes associations in the supplied sample. It does not diagnose nutrient deficiency, establish causal effects, or generate fertilizer recommendations.",
  "",
  "## Data and preparation",
  "",
  paste0("- Input rows: ", nrow(raw_data), "."),
  paste0("- Complete rows used: ", nrow(analysis_frame), "."),
  paste0("- Excluded by casewise deletion: ", nrow(raw_data) - nrow(analysis_frame), "."),
  paste0("- Tree/leaf nutrients: ", paste(tree_cols, collapse = ", "), "."),
  paste0("- Soil explanatory variables: ", paste(soil_cols, collapse = ", "), "."),
  paste0(
    "- Separate covariates: ",
    if (length(usable_covariates)) paste(usable_covariates, collapse = ", ") else "none",
    "."
  ),
  "- Tree/leaf nutrients were transformed with `vegan::decostand(method = \"rclr\", impute = TRUE)`.",
  paste0("- Compositional distance: `", args$distance, "`."),
  paste0("- Permutations: ", permutations, "; random seed: ", seed, "."),
  "",
  "## Ordination",
  "",
  if (nrow(variance_table)) paste0(
    "The first PCA axis explained ",
    format_number(100 * variance_table$proportion_explained[1L], 2L),
    "% of transformed nutrient variation; the second explained ",
    if (nrow(variance_table) >= 2L) {
      paste0(format_number(100 * variance_table$proportion_explained[2L], 2L), "%")
    } else "NA",
    "."
  ) else "PCA variance was unavailable.",
  "",
  "## Constrained association",
  "",
  paste0(
    "The constrained RDA using all supplied soil and covariate columns had adjusted R2 = ",
    format_number(constrained_r2$adj.r.squared, 4L),
    " and global permutation p = ",
    format_p(global_p),
    "."
  ),
  "",
  "```text"
), report)
writeLines(capture.output(print(constrained_global)), report)
writeLines(c(
  "```",
  "",
  "## Group comparison and dispersion",
  "",
  group_sentence,
  "",
  dispersion_sentence,
  "",
  "PERMANOVA tests differences in multivariate location. Because distance-based tests can also reflect within-group dispersion, interpret the two results together.",
  "",
  "## Variation partitioning",
  "",
  partition_sentence,
  "",
  "Unique and shared fractions are model-based partitions of adjusted explained variation. They are not causal variance components.",
  "",
  "## Ordination-environment associations",
  "",
  "Variables listed below have BH-adjusted p < 0.05 in `envfit`. Associations are linear summaries in the PCA space and require biological interpretation and independent validation."
), report)
if (nrow(top_env)) {
  write_markdown_table(top_env, report)
} else {
  writeLines("_No envfit variable passed BH-adjusted p < 0.05._", report)
}
writeLines(c(
  "",
  "## Conclusions supported by this run",
  "",
  paste0("- ", group_sentence),
  paste0("- ", dispersion_sentence),
  paste0("- ", partition_sentence),
  paste0(
    "- The combined soil/covariate constrained model had adjusted R2 = ",
    format_number(constrained_r2$adj.r.squared, 4L),
    " with global p = ",
    format_p(global_p),
    " under the selected permutation scheme."
  ),
  paste0("- Interpretation: ", group_conclusion),
  paste0("- Interpretation: ", dispersion_conclusion),
  paste0("- Interpretation: ", partition_conclusion),
  paste0("- Interpretation: ", constrained_conclusion),
  "",
  "## Claims not supported by this run",
  "",
  "- No nutrient is identified as deficient or excessive from ordination alone.",
  "- No fertilizer rate is recommended.",
  "- No causal effect is established without an appropriate design.",
  "- No DRIS or CND result is produced because `vegan` does not implement those systems.",
  "",
  "## Output files",
  "",
  "- `cleaning_audit.csv`: sample counts and analysis settings.",
  "- `exploration_summary.csv`: distribution summaries before and after transformation.",
  "- `pca_variance.csv` and `pca_site_scores.csv`: PCA evidence.",
  "- `ordination_environment_fit.csv`: soil/covariate ordination associations.",
  "- `constrained_rda_global_test.csv`, `constrained_rda_marginal_terms.csv`, and `constrained_rda_axis_test.csv`: constrained ordination tests.",
  "- `variation_partition.csv`: adjusted soil/covariate fractions when available.",
  "- `permanova_group.csv` and `dispersion_test.csv`: group and dispersion evidence when available.",
  "- `*.png`: diagnostic figures.",
  "- `analysis_objects.rds`: reusable R analysis objects.",
  "- `analysis_manifest.txt` and `sessionInfo.txt`: reproducibility record."
), report)
close(report)

saveRDS(
  list(
    vegan_version = utils::packageVersion("vegan"),
    arguments = args,
    raw_data = raw_data,
    analysis_frame = analysis_frame,
    tree_rclr = tree_rclr,
    distance_matrix = distance_matrix,
    pca_model = pca_model,
    variance_table = variance_table,
    envfit_model = envfit_model,
    constrained_model = constrained_model,
    constrained_r2 = constrained_r2,
    constrained_global = constrained_global,
    constrained_terms = constrained_terms,
    partition_model = partition_model,
    group_test = group_test,
    dispersion_model = dispersion_model,
    dispersion_test = dispersion_test
  ),
  file = file.path(run_dir, "analysis_objects.rds")
)

cat("Analysis completed.\n")
cat("Output directory:", normalizePath(run_dir, winslash = "/", mustWork = TRUE), "\n")

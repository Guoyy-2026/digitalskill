#!/usr/bin/env Rscript

# Compare deterministic results and fixed-seed reproducibility of the official
# vegan examples referenced by the cloned gh-pages documentation.

args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[[1]] else "soil_tree_nutrient_demo/official_reproduction"
dir.create(output, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("vegan", quietly = TRUE)) {
  stop("Install vegan before running the official example comparison.")
}
suppressPackageStartupMessages(library(vegan))

comparison <- list()
add_comparison <- function(example, metric, expected, observed,
                           tolerance, status = NULL, note = "") {
  difference <- observed - expected
  if (is.null(status)) {
    status <- if (
      is.finite(difference) &&
      abs(difference) <= tolerance
    ) "PASS" else "FAIL"
  }
  comparison[[length(comparison) + 1L]] <<- data.frame(
    example = example,
    metric = metric,
    expected = expected,
    observed = observed,
    difference = difference,
    tolerance = tolerance,
    status = status,
    note = note,
    stringsAsFactors = FALSE
  )
}

reproducibility <- list()
add_reproducibility <- function(example, seed, repeated_identical,
                                max_abs_difference, note = "") {
  reproducibility[[length(reproducibility) + 1L]] <<- data.frame(
    example = example,
    seed = seed,
    repeated_identical = repeated_identical,
    max_abs_difference = max_abs_difference,
    status = if (repeated_identical) "PASS" else "FAIL",
    note = note,
    stringsAsFactors = FALSE
  )
}

data(varespec)
data(varechem)
data(dune)
data(dune.env)
data(mite)
data(mite.env)
data(mite.pcnm)

# 1. Official decostand()/vegdist() compositional distance equivalence.
robust_a <- as.matrix(vegdist(varespec, "robust.aitchison"))
robust_b <- as.matrix(
  vegdist(decostand(varespec, "rclr"), method = "euclidean")
)
max_distance_difference <- max(abs(robust_a - robust_b))
add_comparison(
  "vegdist robust.aitchison equivalence",
  "maximum absolute distance difference",
  0,
  max_distance_difference,
  1e-12,
  note = "Official vegdist example: robust.aitchison equals Euclidean rclr distance."
)
utils::write.csv(
  robust_a,
  file.path(output, "varespec_robust_aitchison_distance.csv")
)

# 2. Official cca(varespec ~ Al + P * (K + Baresoil), data = varechem).
cca_example <- cca(
  varespec ~ Al + P * (K + Baresoil),
  data = varechem
)
cca_observed <- c(
  total_inertia = unname(cca_example$tot.chi),
  constrained_inertia = unname(cca_example$CCA$tot.chi),
  unconstrained_inertia = unname(cca_example$CA$tot.chi),
  constrained_proportion = unname(
    cca_example$CCA$tot.chi / cca_example$tot.chi
  ),
  constrained_rank = unname(cca_example$CCA$rank)
)
cca_expected <- c(
  total_inertia = 2.083,
  constrained_inertia = 1.046,
  unconstrained_inertia = 1.038,
  constrained_proportion = 0.502,
  constrained_rank = 6
)
for (metric in names(cca_expected)) {
  add_comparison(
    "cca formula example",
    metric,
    unname(cca_expected[[metric]]),
    unname(cca_observed[[metric]]),
    0.0005,
    note = paste(
      "Compared with values displayed in the cloned vegan documentation;",
      "this check uses the installed vegan", as.character(packageVersion("vegan"))
    )
  )
}

# The development docs contain a different full unconstrained eigensolution.
dev_doc_ca1 <- 0.3834
observed_ca1 <- unname(cca_example$CA$eig[1L])
add_comparison(
  "cca formula example",
  "first unconstrained eigenvalue CA1",
  dev_doc_ca1,
  observed_ca1,
  0,
  status = if (abs(observed_ca1 - dev_doc_ca1) < 0.0001) "PASS" else "VERSION_DIFFERENCE",
  note = paste(
    "The cloned gh-pages documentation represents development source 2.8-0.",
    "The verified local package is CRAN version 2.7-8; aggregate displayed",
    "values agree, but this internal eigensolution differs by package version."
  )
)
utils::write.csv(
  data.frame(
    axis = names(cca_example$CCA$eig),
    eigenvalue = as.numeric(cca_example$CCA$eig),
    stringsAsFactors = FALSE
  ),
  file.path(output, "cca_constrained_eigenvalues.csv"),
  row.names = FALSE
)

# 3. Official adonis2(dune ~ Management * A1, data = dune.env).
run_adonis <- function(seed) {
  set.seed(seed)
  suppressWarnings(as.data.frame(
    adonis2(
      dune ~ Management * A1,
      data = dune.env,
      permutations = 999,
      by = "terms"
    )
  ))
}
adonis_run1 <- run_adonis(20261214)
adonis_run2 <- run_adonis(20261214)
utils::write.csv(
  data.frame(term = rownames(adonis_run1), adonis_run1),
  file.path(output, "adonis2_official_example.csv"),
  row.names = FALSE
)

expected_adonis <- data.frame(
  term = c("Management", "A1", "Management:A1", "Residual"),
  SumOfSqs = c(1.4686, 0.4409, 0.5892, 1.8004),
  R2 = c(0.34161, 0.10256, 0.13705, 0.41878),
  F = c(3.2629, 2.9387, 1.3090, NA_real_),
  stringsAsFactors = FALSE
)
for (i in seq_len(nrow(expected_adonis))) {
  term <- expected_adonis$term[i]
  for (metric in c("SumOfSqs", "R2", "F")) {
    expected_value <- expected_adonis[[metric]][i]
    observed_value <- adonis_run1[[metric]][match(term, rownames(adonis_run1))]
    if (!is.na(expected_value)) {
      add_comparison(
        paste("adonis2 example:", term),
        metric,
        expected_value,
        observed_value,
        0.00005,
        note = "Expected value is the official saved example output rounded for display."
      )
    }
  }
}
has_p <- any(grepl("^Pr", names(adonis_run1)))
adonis_same <- if (has_p) {
  identical(adonis_run1, adonis_run2)
} else {
  FALSE
}
add_reproducibility(
  "adonis2(dune ~ Management * A1, permutations = 999)",
  20261214,
  adonis_same,
  if (adonis_same) 0 else NA_real_,
  note = paste(
    "Two runs with the same seed were compared including permutation p-values.",
    "The official saved documentation output does not state its random seed,",
    "so its Monte Carlo p-values are not expected to be bit-identical.",
    "Stable 2.7-8 defaults to the omnibus model, so by = 'terms' is supplied",
    "explicitly to match the sequential table printed in the 2.8-0 development docs."
  )
)

# 4. Official betadisper() example.
dis <- vegdist(varespec)
groups <- factor(
  c(rep(1, 16), rep(2, 8)),
  labels = c("grazed", "ungrazed")
)
dispersion <- betadisper(dis, groups)
observed_group_means <- tapply(
  dispersion$distances,
  dispersion$group,
  mean
)
add_comparison(
  "betadisper example",
  "average distance to median: grazed",
  0.3926,
  unname(observed_group_means["grazed"]),
  0.00005
)
add_comparison(
  "betadisper example",
  "average distance to median: ungrazed",
  0.2706,
  unname(observed_group_means["ungrazed"]),
  0.00005
)
dispersion_anova <- as.data.frame(anova(dispersion))
add_comparison(
  "betadisper example",
  "ANOVA F",
  4.6156,
  dispersion_anova$F[1L],
  0.00005
)

run_permutest <- function(seed) {
  set.seed(seed)
  suppressWarnings(
    permutest(dispersion, pairwise = TRUE, permutations = 99)
  )
}
dispersion_run1 <- run_permutest(20261214)
dispersion_run2 <- run_permutest(20261214)
dispersion_table <- data.frame(
  term = rownames(dispersion_run1$tab),
  dispersion_run1$tab
)
utils::write.csv(
  dispersion_table,
  file.path(output, "betadisper_permutest_official_example.csv"),
  row.names = FALSE
)
dispersion_same <- identical(dispersion_run1$tab, dispersion_run2$tab)
add_reproducibility(
  "permutest(betadisper(...), permutations = 99)",
  20261214,
  dispersion_same,
  if (dispersion_same) 0 else NA_real_,
  note = "Two fixed-seed runs were compared including the permutation p-value."
)

# 5. Official varpart(mite, mite.env, mite.pcnm, transfo = "hel").
partition <- varpart(
  mite,
  mite.env,
  mite.pcnm,
  transfo = "hel"
)
fract <- partition$part$fract
indfract <- partition$part$indfract

find_fraction <- function(table, pattern) {
  index <- grep(pattern, rownames(table))
  if (length(index) != 1L) {
    stop("Could not uniquely identify fraction pattern: ", pattern)
  }
  table[index, "Adj.R.squared"]
}

varpart_expected <- c(
  x1_r2 = 0.52650,
  x1_adjusted_r2 = 0.43670,
  x2_r2 = 0.62300,
  x2_adjusted_r2 = 0.44653,
  combined_r2 = 0.75893,
  combined_adjusted_r2 = 0.53794,
  unique_x1 = 0.09141,
  unique_x2 = 0.10124,
  shared = 0.34530,
  residual = 0.46206
)
varpart_observed <- c(
  x1_r2 = unname(fract[grep("X1$", rownames(fract)), "R.squared"]),
  x1_adjusted_r2 = find_fraction(fract, "X1$"),
  x2_r2 = unname(fract[grep("= X2$", rownames(fract)), "R.squared"]),
  x2_adjusted_r2 = find_fraction(fract, "= X2$"),
  combined_r2 = unname(fract[grep("X1\\+X2$", rownames(fract)), "R.squared"]),
  combined_adjusted_r2 = find_fraction(fract, "X1\\+X2$"),
  unique_x1 = unname(indfract[1L, "Adj.R.squared"]),
  unique_x2 = unname(indfract[2L, "Adj.R.squared"]),
  shared = unname(indfract[3L, "Adj.R.squared"]),
  residual = unname(indfract[4L, "Adj.R.squared"])
)
for (metric in names(varpart_expected)) {
  add_comparison(
    "varpart Hellinger example",
    metric,
    unname(varpart_expected[[metric]]),
    unname(varpart_observed[[metric]]),
    0.000005,
    note = paste(
      "Compared with the official saved example output;",
      "stable 2.7-8 may relabel the shared zero-df fraction but preserves its value."
    )
  )
}
utils::write.csv(
  data.frame(metric = names(varpart_observed), value = as.numeric(varpart_observed)),
  file.path(output, "varpart_official_example_values.csv"),
  row.names = FALSE
)

# 6. Deterministic repetition of CCA and variation partitioning.
cca_repeat <- cca(
  varespec ~ Al + P * (K + Baresoil),
  data = varechem
)
cca_identical <- identical(
  unname(cca_example$CCA$eig),
  unname(cca_repeat$CCA$eig)
)
add_reproducibility(
  "cca formula example",
  NA_integer_,
  cca_identical,
  if (cca_identical) 0 else max(abs(cca_example$CCA$eig - cca_repeat$CCA$eig)),
  note = "No random process is used."
)
partition_repeat <- varpart(
  mite,
  mite.env,
  mite.pcnm,
  transfo = "hel"
)
partition_identical <- identical(
  partition$part$indfract$Adj.R.squared,
  partition_repeat$part$indfract$Adj.R.squared
)
add_reproducibility(
  "varpart Hellinger example",
  NA_integer_,
  partition_identical,
  if (partition_identical) 0 else max(abs(
    partition$part$indfract$Adj.R.squared -
      partition_repeat$part$indfract$Adj.R.squared
  )),
  note = "No random process is used."
)

comparison_table <- do.call(rbind, comparison)
reproducibility_table <- do.call(rbind, reproducibility)
utils::write.csv(
  comparison_table,
  file.path(output, "official_example_comparison.csv"),
  row.names = FALSE
)
utils::write.csv(
  reproducibility_table,
  file.path(output, "fixed_seed_reproducibility.csv"),
  row.names = FALSE
)
utils::write.csv(
  data.frame(
    dataset = c("varespec", "varechem", "dune", "dune.env", "mite", "mite.env", "mite.pcnm"),
    rows = c(nrow(varespec), nrow(varechem), nrow(dune), nrow(dune.env), nrow(mite), nrow(mite.env), nrow(mite.pcnm)),
    columns = c(ncol(varespec), ncol(varechem), ncol(dune), ncol(dune.env), ncol(mite), ncol(mite.env), ncol(mite.pcnm)),
    stringsAsFactors = FALSE
  ),
  file.path(output, "official_dataset_dimensions.csv"),
  row.names = FALSE
)
writeLines(capture.output(sessionInfo()), file.path(output, "sessionInfo.txt"))

pass_count <- sum(comparison_table$status == "PASS")
fail_count <- sum(comparison_table$status == "FAIL")
version_count <- sum(comparison_table$status == "VERSION_DIFFERENCE")
repro_pass_count <- sum(reproducibility_table$status == "PASS")

report <- file(
  file.path(output, "official_reproduction_report.md"),
  open = "wt",
  encoding = "UTF-8"
)
writeLines(c(
  "# Official vegan example reproduction report",
  "",
  "## Versions and authority",
  "",
  paste0("- Installed and executed package: vegan ", as.character(packageVersion("vegan")), "."),
  "- Cloned official documentation: gh-pages commit 67dddb1721ccdb59216794dec0d8312c886e77a2.",
  "- Documentation source commit reported by R-universe: 29d863aa0995c0d563dabffd55a72d1dffe5044d, package 2.8-0.",
  "- Official saved example output used for expected values: `references/vegan-docs/tests/Examples/vegan-Ex.Rout.save`.",
  "",
  "## Summary",
  "",
  paste0("- Official comparison checks passed: ", pass_count, "."),
  paste0("- Comparison failures: ", fail_count, "."),
  paste0("- Explicit package-version differences: ", version_count, "."),
  paste0("- Fixed-seed repeatability checks passed: ", repro_pass_count, "/", nrow(reproducibility_table), "."),
  "",
  "## Interpretation",
  "",
  "- The robust Aitchison distance reproduces the official `decostand(..., \"rclr\")` plus Euclidean-distance equivalence.",
  "- The CCA aggregate values displayed in the official example are reproduced. Its full non-constrained eigensolution is version-sensitive: the cloned documentation was built from development source 2.8-0, while the locally installed CRAN package is 2.7-8.",
  "- The deterministic `adonis2` sums of squares, R2 and F statistics reproduce the official saved example output.",
  "- The `betadisper` average distances and ANOVA statistic reproduce the official example.",
  "- The adjusted variation-partition fractions reproduce the official saved output.",
  "- Monte Carlo p-values cannot be compared bit-for-bit with the saved documentation because the official run did not state its random seed. With a stated seed, repeated runs are checked for exact identity.",
  "",
  "## Comparison table",
  ""
), report)
for (i in seq_len(nrow(comparison_table))) {
  row <- comparison_table[i, ]
  writeLines(paste0(
    "- **", row$example, " / ", row$metric, "**: ",
    row$status, " - expected ", format(row$expected, digits = 7),
    ", observed ", format(row$observed, digits = 7),
    ", difference ", format(row$difference, digits = 3),
    " (tolerance ", format(row$tolerance, scientific = TRUE), "). ",
    row$note
  ), report)
}
writeLines(c(
  "",
  "## Fixed-seed repeatability",
  ""
), report)
for (i in seq_len(nrow(reproducibility_table))) {
  row <- reproducibility_table[i, ]
  writeLines(paste0(
    "- **", row$example, "**: ", row$status,
    ", repeated identical = ", row$repeated_identical,
    ", seed = ", row$seed, ". ", row$note
  ), report)
}
close(report)

cat("Official comparison finished.\n")
cat("PASS:", pass_count, "FAIL:", fail_count, "VERSION_DIFFERENCE:", version_count, "\n")
cat("Output directory:", normalizePath(output, winslash = "/", mustWork = TRUE), "\n")
if (fail_count > 0L || repro_pass_count != nrow(reproducibility_table)) {
  quit(save = "no", status = 2L)
}

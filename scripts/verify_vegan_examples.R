#!/usr/bin/env Rscript

# Verify the vegan functions used by the skill against their official examples.
# Optional first argument: an ASCII R library path containing vegan.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) && nzchar(args[1])) .libPaths(c(args[1], .libPaths()))

if (!requireNamespace("vegan", quietly = TRUE)) {
  stop("Install vegan before running this verifier.")
}

suppressPackageStartupMessages(library(vegan))
set.seed(1)

data(varespec)
data(varechem)

# Official decostand and vegdist examples.
varespec.rclr <- decostand(varespec, "rclr", impute = TRUE)
robust_a <- vegdist(varespec, "robust.aitchison")
robust_b <- vegdist(decostand(varespec, "rclr"), method = "euclidean")
stopifnot(is.matrix(as.matrix(robust_a)), is.matrix(as.matrix(robust_b)))

# Official rda/cca examples.
vare_cca <- cca(varespec ~ Al + P * (K + Baresoil), data = varechem)
data(dune)
data(dune.env)
dune_manure <- rda(dune ~ Manure, dune.env)
stopifnot(inherits(vare_cca, "cca"), inherits(dune_manure, "rda"))

# Official adonis2 and design-aware strata example.
dat <- expand.grid(rep = gl(2, 1), NO3 = factor(c(0, 10)), field = gl(3, 1))
Agropyron <- with(dat, as.numeric(field) + as.numeric(NO3) + 2) + rnorm(12) / 2
Schizachyrium <- with(dat, as.numeric(field) - as.numeric(NO3) + 2) + rnorm(12) / 2
Y <- data.frame(Agropyron, Schizachyrium)
adonis_result <- with(
  dat,
  adonis2(Y ~ NO3, data = dat, permutations = 99, strata = field)
)
stopifnot(inherits(adonis_result, "anova.cca"))

# Official betadisper example.
dis <- vegdist(varespec)
groups <- factor(c(rep(1, 16), rep(2, 8)), labels = c("grazed", "ungrazed"))
dispersion <- betadisper(dis, groups)
permutest(dispersion, permutations = 99)
stopifnot(inherits(dispersion, "betadisper"))

# Official envfit example. Reduce permutations for a quick local check.
ordination <- metaMDS(varespec, trace = FALSE)
fit <- envfit(ordination, varechem, permutations = 99)
stopifnot(inherits(fit, "envfit"))

# Official varpart example.
data(mite)
data(mite.env)
data(mite.pcnm)
partition <- varpart(mite, mite.env, mite.pcnm, transfo = "hel")
stopifnot(inherits(partition, "varpart"))

cat("Official vegan examples passed with vegan", as.character(packageVersion("vegan")), "\n")

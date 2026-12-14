# Vegan official method map

Canonical sources:

- Website: https://vegandevs.github.io/vegan/
- Source: https://github.com/vegandevs/vegan
- Cloned documentation branch: `gh-pages`
- Cloned documentation commit: `67dddb1721ccdb59216794dec0d8312c886e77a2` (2026-12-11)
- Local documentation root: `references/vegan-docs/vegan-gh-pages/`
- Development source commit reported by the `gh-pages` deployment: `29d863aa0995c0d563dabffd55a72d1dffe5044d`

Open the local HTML reference for exact arguments before adapting code:

| Task | Official function | Local documentation |
|---|---|---|
| Row transformation, CLR/RCLR/ALR | `decostand()` | `reference/decostand.html` |
| Dissimilarities, including robust Aitchison | `vegdist()` | `reference/vegdist.html` |
| PCA/RDA and constrained ordination | `rda()` | `reference/cca.html` |
| Correspondence analysis/CCA | `cca()` | `reference/cca.html` |
| NMDS with random starts | `metaMDS()` | `reference/metaMDS.html` |
| PERMANOVA | `adonis2()` | `reference/adonis.html` |
| Multivariate group dispersion | `betadisper()` | `reference/betadisper.html` |
| Environmental vectors/factors | `envfit()` | `reference/envfit.html` |
| Variation partitioning | `varpart()` | `reference/varpart.html` |
| Constrained-model permutation tests | `anova.cca()` | `reference/anova.cca.html` |

## Exact official examples that justify the workflow

### Robust compositional preparation

From `decostand()`:

```r
data(varespec)
varespec.rclr <- decostand(varespec, "rclr", impute = TRUE)
```

From `vegdist()`:

```r
vare.dist <- vegdist(decostand(varespec, "rclr"), method = "euclidean")
vare.dist <- vegdist(varespec, "robust.aitchison")
```

The manual states that robust Aitchison distance supports non-negative data including zeros.

### PCA and constrained ordination

From `rda()`:

```r
data(varespec)
data(varechem)
vare.cca <- cca(varespec ~ Al + P*(K + Baresoil), data=varechem)
plot(vare.cca)
data(dune)
data(dune.env)
dune.Manure <- rda(dune ~ Manure, dune.env)
plot(dune.Manure)
```

The formula and matrix interfaces shown in the manual are the basis for replacing `varespec`/`dune` with a tree-nutrient matrix and replacing environmental predictors with named soil and covariate columns.

### PERMANOVA with design-aware permutations

From `adonis2()`:

```r
data(dune)
data(dune.env)
adonis2(dune ~ Management*A1, data = dune.env)
adonis2(dune ~ Management*A1, data = dune.env, by = "terms")

dat <- expand.grid(rep=gl(2,1), NO3=factor(c(0,10)), field=gl(3,1))
Agropyron <- with(dat, as.numeric(field) + as.numeric(NO3)+2) + rnorm(12)/2
Schizachyrium <- with(dat, as.numeric(field) - as.numeric(NO3)+2) + rnorm(12)/2
Y <- data.frame(Agropyron, Schizachyrium)
with(dat, adonis2(Y ~ NO3, data = dat, permutations = 199, strata = field))
```

The manual explicitly contrasts the incorrect no-strata call with the design-aware `strata` call.

### Dispersion check

From `betadisper()`:

```r
data(varespec)
dis <- vegdist(varespec)
groups <- factor(c(rep(1,16), rep(2,8)), labels = c("grazed","ungrazed"))
mod <- betadisper(dis, groups)
permutest(mod, pairwise = TRUE, permutations = 99)
plot(mod)
boxplot(mod)
```

The manual states that `betadisper()` is the sister function to `adonis2()` for studying within-group dispersion in the same geometric framework.

### Environmental association

From `envfit()`:

```r
data(varespec, varechem)
ord <- metaMDS(varespec)
fit <- envfit(ord, varechem, perm = 999)
scores(fit, "vectors")
plot(ord)
plot(fit)
plot(fit, p.max = 0.05, col = "red")
```

The manual says these vectors are optimal linear directions in the ordination and recommends considering `ordisurf()` when the relation may not be linear.

### Variation partitioning

From `varpart()`:

```r
data(mite)
data(mite.env)
data(mite.pcnm)
mod <- varpart(mite, mite.env, mite.pcnm, transfo="hel")
summary(mod)
plot(mod)
```

The manual defines the result as adjusted R-squared partitioning and notes that explanatory tables may remain collinear for partitioning. That does not make the resulting associations causal.

## Installation authority

The repository README documents:

```r
install.packages(
  "vegan",
  repos = c(
    "https://vegandevs.r-universe.dev",
    "https://cloud.r-project.org"
  )
)
```

For this local validation, CRAN package `vegan 2.7-8` was installed in an isolated ASCII-path library. The cloned documentation is from the newer development site. Always check the installed help and version before claiming exact behavior for a new argument introduced only in development.

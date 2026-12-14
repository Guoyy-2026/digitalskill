# Soil and tree nutrient workflow

## Scope and source boundary

This workflow uses the official `vegan` documentation cloned from the `gh-pages` branch at commit `67dddb1721ccdb59216794dec0d8312c886e77a2` (2026-12-11). Function behavior, accepted arguments, and example calls must be checked against `vegan-docs/vegan-gh-pages/` and the installed package help.

`vegan` is a community-ecology package. It is appropriate for multivariate nutrient profiles, dissimilarities, ordination, permutation tests, environmental associations, and variation partitioning. It is not a nutrient-diagnosis package: DRIS, CND, critical-value norms, and fertilizer recommendations require separate validated methods and domain-specific reference populations.

## Required data shape

Use one row per sample and preserve one immutable sample identifier. Soil and tree/leaf variables must be numeric on stated measurement bases. Recommended columns are:

| Block | Examples | Role |
|---|---|---|
| Identifier | sample_id, orchard_id, tree_id | linkage and repeated-sampling control |
| Soil nutrients | OC, TN, AP, AK, exchangeable Ca/Mg, DTPA-Fe/Mn/Cu/Zn | explanatory block, or response if the research question asks how tree strata differ in soil |
| Tree/leaf nutrients | N, P, K, Ca, Mg, S, Fe, Mn, Cu, Zn, B | response composition in the standard workflow |
| Covariates | altitude, slope, age, cultivar, rootstock, irrigation, management | separate explanatory block |
| Group | yield class, soil group, cultivar, altitude band | PERMANOVA factor |
| Strata | orchard_id, block_id, year | restricted permutation where exchangeability requires it |

Before analysis:

1. Confirm units and convert all samples consistently. Do not compare mg/kg and g/kg in the same raw table without explicit conversion.
2. Verify that soil and tree columns are disjoint.
3. Keep non-compositional variables such as pH and altitude out of the nutrient composition.
4. Document analytical method, detection limit, missing-value code, sampling organ/position, phenological stage, and whether foliar fertilizer was recently applied.
5. Decide and document whether rows are samples, trees, or orchard means. Do not mix levels in one analysis.

## Decision sequence

### 1. Preparation and audit

- Check unique identifiers, row order, duplicated samples, nonnumeric entries, missingness, zero counts, ranges, and constant columns.
- Remove rows only under a stated rule. For multivariable analysis, casewise deletion is acceptable when the same complete subset is used for all compared matrices.
- Preserve the untransformed data. Write transformations to separate columns.
- Use `decostand()` with `"rclr"` for non-negative tissue nutrients containing zeros. This is the official robust centered-log-ratio option. Use `pseudocount` only when its value and rationale are recorded.
- Use `vegdist(..., method = "robust.aitchison")` when a robust compositional distance is appropriate. The official documentation states that this handles non-negative data including zeros, unlike standard Aitchison distance.

### 2. Exploration

- Summarize counts, missing values, range, median, interquartile range, coefficient of variation, and zero frequency by block.
- Plot transformed nutrient distributions and an ordination scree plot.
- Inspect pairwise associations in the transformed ratio space if useful, but do not present raw concentration correlation as evidence of independent nutrient effects.
- Check sample size against model complexity. At minimum, a constrained ordination must not contain more explanatory terms than the sample and residual degrees of freedom can support.
- Look for grouping, disproportionate leverage, and outliers, but retain or remove observations only with a documented reason.

### 3. Composition and ordination

- `rda()` on rclr-transformed nutrients gives a PCA of the transformed composition when no constraints are supplied.
- `metaMDS()` is an alternative unconstrained ordination for a chosen dissimilarity. Check convergence and stress; do not infer a strong configuration from a weak solution.
- `rda(tree_rclr ~ soil + covariates)` or `cca()` is a constrained ordination when the research question is how explanatory blocks relate to the multivariate response. Use formula interfaces and justify transformations.

### 4. Group and model tests

- Use `adonis2()` for distance-based tests defined by group or covariates.
- Use `strata` when observations are not exchangeable across orchards, blocks, or years.
- Use `by = "terms"` for a clearly stated sequential test or `by = "margin"` for marginal terms. Do not describe the same table as both.
- Pair every group PERMANOVA with `betadisper()` and `permutest()`. If group dispersion differs, report that covariate/location and dispersion are confounded for that design.
- Use permutation counts appropriate to the final report. The script's default 999 is a software default, not a claim that 999 is universally sufficient.

### 5. Soil-plant association

- Fit `envfit()` to an unconstrained ordination to summarize directions of association for soil and covariate variables.
- Adjust p-values for multiplicity when many variables are fitted and report adjusted values.
- Use `varpart()` with separate, interpretable blocks, for example `soil`, `climate-topography`, and `management`. Report adjusted unique and shared fractions.
- Do not call a unique fraction an isolated causal contribution. Blocks can share measurement error and unmeasured causes.

### 6. Visualization

- Use `plot()`/`ordiplot()`, `points()`, `ordiellipse()`, `ordispider()`, `envfit` plotting, `screeplot()`, and `plot(varpart_object)` exactly as documented in the cloned vegan references.
- Display the transformation, distance, group, sample count, and percentage of ordination variation explained on each figure or caption.
- Use ellipses only where the group size and distribution make them informative. Do not use them to imply confidence regions outside the documented plotting method.

## Conclusion template

A valid conclusion follows this structure:

> Within N complete samples, [transformation and distance] showed that [group/block] was associated with the multivariate nutrient profile (`adonis2`: F = ..., p = ..., R2 = ...). Dispersion was [not] significantly different (`permutest(betadisper)`: p = ...). Soil and covariates explained ...% of adjusted variation, with unique adjusted fractions of ...% and ...%; the shared fraction was ...%. `envfit` identified ... after BH adjustment, but these are ordination-space associations rather than causal effects.

If any required result is absent, omit the corresponding substantive claim. A result section must not state that a nutrient is deficient, excessive, limiting, or should be fertilized based only on vegan ordination, PERMANOVA, or variation partitioning.

## Minimum deliverables

- Cleaning audit with included and excluded sample counts.
- Original and transformed analysis tables.
- Method manifest with package versions and random seed.
- Scree and ordination plots.
- PERMANOVA and dispersion results when a group is supplied.
- Soil association table and variation-partition table when blocks permit.
- Result-specific Markdown report with limitations and reproducible commands.

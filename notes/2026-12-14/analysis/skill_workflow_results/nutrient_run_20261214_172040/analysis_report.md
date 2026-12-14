# Soil and tree nutrient multivariate analysis

## Scope

This report describes associations in the supplied sample. It does not diagnose nutrient deficiency, establish causal effects, or generate fertilizer recommendations.

## Data and preparation

- Input rows: 20.
- Complete rows used: 20.
- Excluded by casewise deletion: 0.
- Tree/leaf nutrients: Achimill, Agrostol, Airaprae, Alopgeni, Anthodor, Bellpere, Bromhord, Chenalbu, Cirsarve, Comapalu, Eleopalu, Elymrepe, Empenigr, Hyporadi, Juncarti, Juncbufo, Lolipere, Planlanc, Poaprat, Poatriv, Ranuflam, Rumeacet, Sagiproc, Salirepe, Scorautu, Trifprat, Trifrepe, Vicilath, Bracruta, Callcusp.
- Soil explanatory variables: A1.
- Separate covariates: Moisture, Use, Manure.
- Tree/leaf nutrients were transformed with `vegan::decostand(method = "rclr", impute = TRUE)`.
- Compositional distance: `robust.aitchison`.
- Permutations: 999; random seed: 20261214.

## Ordination

The first PCA axis explained 55.43% of transformed nutrient variation; the second explained 26.63%.

## Constrained association

The constrained RDA using all supplied soil and covariate columns had adjusted R2 = 0.3800 and global permutation p = 0.0350.

```text
         Df  Variance        F Pr(>F)
Model    10 2.0305296 2.164507  0.035
Residual  9 0.8442923       NA     NA
```

## Group comparison and dispersion

The Management PERMANOVA term had F = 2.353, R2 = 0.3061, p = 0.0400.

The distance-to-centre dispersion comparison had p = 0.1020.

PERMANOVA tests differences in multivariate location. Because distance-based tests can also reflect within-group dispersion, interpret the two results together.

## Variation partitioning

Adjusted unique soil variation was -2.54%, adjusted unique covariate variation was 25.27%, and the shared adjusted fraction was 15.27%.

Unique and shared fractions are model-based partitions of adjusted explained variation. They are not causal variance components.

## Ordination-environment associations

Variables listed below have BH-adjusted p < 0.05 in `envfit`. Associations are linear summaries in the PCA space and require biological interpretation and independent validation.
| variable | type | r2 | p_value | p_adjusted_bh |
| --- | --- | --- | --- | --- |
| Moisture | factor | 0.38765 | 0.009 | 0.024 |
| A1 | vector | 0.36917 | 0.012 | 0.024 |

## Conclusions supported by this run

- The Management PERMANOVA term had F = 2.353, R2 = 0.3061, p = 0.0400.
- The distance-to-centre dispersion comparison had p = 0.1020.
- Adjusted unique soil variation was -2.54%, adjusted unique covariate variation was 25.27%, and the shared adjusted fraction was 15.27%.
- The combined soil/covariate constrained model had adjusted R2 = 0.3800 with global p = 0.0350 under the selected permutation scheme.
- Interpretation: There was permutation-test evidence of a multivariate nutrient-profile difference among groups; magnitude is given by PERMANOVA R2 and must be interpreted with the dispersion result.
- Interpretation: The dispersion test did not provide evidence that within-group multivariate spread differed among groups at alpha = 0.05.
- Interpretation: At least one adjusted variation-partition fraction was negative. Negative adjusted fractions are retained as model diagnostics and treated as no evidence of a unique contribution beyond model complexity.
- Interpretation: The constrained soil/covariate model provided permutation-test evidence of association with the multivariate tree-nutrient profile; the adjusted R2 describes explained variation in this sample.

## Claims not supported by this run

- No nutrient is identified as deficient or excessive from ordination alone.
- No fertilizer rate is recommended.
- No causal effect is established without an appropriate design.
- No DRIS or CND result is produced because `vegan` does not implement those systems.

## Output files

- `cleaning_audit.csv`: sample counts and analysis settings.
- `exploration_summary.csv`: distribution summaries before and after transformation.
- `pca_variance.csv` and `pca_site_scores.csv`: PCA evidence.
- `ordination_environment_fit.csv`: soil/covariate ordination associations.
- `constrained_rda_global_test.csv`, `constrained_rda_marginal_terms.csv`, and `constrained_rda_axis_test.csv`: constrained ordination tests.
- `variation_partition.csv`: adjusted soil/covariate fractions when available.
- `permanova_group.csv` and `dispersion_test.csv`: group and dispersion evidence when available.
- `*.png`: diagnostic figures.
- `analysis_objects.rds`: reusable R analysis objects.
- `analysis_manifest.txt` and `sessionInfo.txt`: reproducibility record.

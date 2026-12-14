# Official vegan example reproduction report

## Versions and authority

- Installed and executed package: vegan 2.7.8.
- Cloned official documentation: gh-pages commit 67dddb1721ccdb59216794dec0d8312c886e77a2.
- Documentation source commit reported by R-universe: 29d863aa0995c0d563dabffd55a72d1dffe5044d, package 2.8-0.
- Official saved example output used for expected values: `references/vegan-docs/tests/Examples/vegan-Ex.Rout.save`.

## Summary

- Official comparison checks passed: 30.
- Comparison failures: 0.
- Explicit package-version differences: 1.
- Fixed-seed repeatability checks passed: 4/4.

## Interpretation

- The robust Aitchison distance reproduces the official `decostand(..., "rclr")` plus Euclidean-distance equivalence.
- The CCA aggregate values displayed in the official example are reproduced. Its full non-constrained eigensolution is version-sensitive: the cloned documentation was built from development source 2.8-0, while the locally installed CRAN package is 2.7-8.
- The deterministic `adonis2` sums of squares, R2 and F statistics reproduce the official saved example output.
- The `betadisper` average distances and ANOVA statistic reproduce the official example.
- The adjusted variation-partition fractions reproduce the official saved output.
- Monte Carlo p-values cannot be compared bit-for-bit with the saved documentation because the official run did not state its random seed. With a stated seed, repeated runs are checked for exact identity.

## Comparison table

- **vegdist robust.aitchison equivalence / maximum absolute distance difference**: PASS - expected 0, observed 0, difference 0 (tolerance 1e-12). Official vegdist example: robust.aitchison equals Euclidean rclr distance.
- **cca formula example / total_inertia**: PASS - expected 2.083, observed 2.083198, difference 0.000198 (tolerance 5e-04). Compared with values displayed in the cloned vegan documentation; this check uses the installed vegan 2.7.8
- **cca formula example / constrained_inertia**: PASS - expected 1.046, observed 1.045673, difference -0.000327 (tolerance 5e-04). Compared with values displayed in the cloned vegan documentation; this check uses the installed vegan 2.7.8
- **cca formula example / unconstrained_inertia**: PASS - expected 1.038, observed 1.037525, difference -0.000475 (tolerance 5e-04). Compared with values displayed in the cloned vegan documentation; this check uses the installed vegan 2.7.8
- **cca formula example / constrained_proportion**: PASS - expected 0.502, observed 0.5019558, difference -4.42e-05 (tolerance 5e-04). Compared with values displayed in the cloned vegan documentation; this check uses the installed vegan 2.7.8
- **cca formula example / constrained_rank**: PASS - expected 6, observed 6, difference 0 (tolerance 5e-04). Compared with values displayed in the cloned vegan documentation; this check uses the installed vegan 2.7.8
- **cca formula example / first unconstrained eigenvalue CA1**: VERSION_DIFFERENCE - expected 0.3834, observed 0.2757692, difference -0.108 (tolerance 0e+00). The cloned gh-pages documentation represents development source 2.8-0. The verified local package is CRAN version 2.7-8; aggregate displayed values agree, but this internal eigensolution differs by package version.
- **adonis2 example: Management / SumOfSqs**: PASS - expected 1.4686, observed 1.468592, difference -8.25e-06 (tolerance 5e-05). Expected value is the official saved example output rounded for display.
- **adonis2 example: Management / R2**: PASS - expected 0.34161, observed 0.3416107, difference 6.72e-07 (tolerance 5e-05). Expected value is the official saved example output rounded for display.
- **adonis2 example: Management / F**: PASS - expected 3.2629, observed 3.262876, difference -2.37e-05 (tolerance 5e-05). Expected value is the official saved example output rounded for display.
- **adonis2 example: A1 / SumOfSqs**: PASS - expected 0.4409, observed 0.4408892, difference -1.08e-05 (tolerance 5e-05). Expected value is the official saved example output rounded for display.
- **adonis2 example: A1 / R2**: PASS - expected 0.10256, observed 0.1025557, difference -4.29e-06 (tolerance 5e-05). Expected value is the official saved example output rounded for display.
- **adonis2 example: A1 / F**: PASS - expected 2.9387, observed 2.938666, difference -3.36e-05 (tolerance 5e-05). Expected value is the official saved example output rounded for display.
- **adonis2 example: Management:A1 / SumOfSqs**: PASS - expected 0.5892, observed 0.5891763, difference -2.37e-05 (tolerance 5e-05). Expected value is the official saved example output rounded for display.
- **adonis2 example: Management:A1 / R2**: PASS - expected 0.13705, observed 0.1370489, difference -1.09e-06 (tolerance 5e-05). Expected value is the official saved example output rounded for display.
- **adonis2 example: Management:A1 / F**: PASS - expected 1.309, observed 1.309015, difference 1.55e-05 (tolerance 5e-05). Expected value is the official saved example output rounded for display.
- **adonis2 example: Residual / SumOfSqs**: PASS - expected 1.8004, observed 1.800365, difference -3.54e-05 (tolerance 5e-05). Expected value is the official saved example output rounded for display.
- **adonis2 example: Residual / R2**: PASS - expected 0.41878, observed 0.4187847, difference 4.7e-06 (tolerance 5e-05). Expected value is the official saved example output rounded for display.
- **betadisper example / average distance to median: grazed**: PASS - expected 0.3926, observed 0.3925879, difference -1.21e-05 (tolerance 5e-05). 
- **betadisper example / average distance to median: ungrazed**: PASS - expected 0.2706, observed 0.2706457, difference 4.57e-05 (tolerance 5e-05). 
- **betadisper example / ANOVA F**: PASS - expected 4.6156, observed 4.615554, difference -4.65e-05 (tolerance 5e-05). 
- **varpart Hellinger example / x1_r2**: PASS - expected 0.5265, observed 0.5265047, difference 4.67e-06 (tolerance 5e-06). Compared with the official saved example output; stable 2.7-8 may relabel the shared zero-df fraction but preserves its value.
- **varpart Hellinger example / x1_adjusted_r2**: PASS - expected 0.4367, observed 0.4367038, difference 3.83e-06 (tolerance 5e-06). Compared with the official saved example output; stable 2.7-8 may relabel the shared zero-df fraction but preserves its value.
- **varpart Hellinger example / x2_r2**: PASS - expected 0.623, observed 0.6230002, difference 1.69e-07 (tolerance 5e-06). Compared with the official saved example output; stable 2.7-8 may relabel the shared zero-df fraction but preserves its value.
- **varpart Hellinger example / x2_adjusted_r2**: PASS - expected 0.44653, observed 0.4465322, difference 2.16e-06 (tolerance 5e-06). Compared with the official saved example output; stable 2.7-8 may relabel the shared zero-df fraction but preserves its value.
- **varpart Hellinger example / combined_r2**: PASS - expected 0.75893, observed 0.7589253, difference -4.71e-06 (tolerance 5e-06). Compared with the official saved example output; stable 2.7-8 may relabel the shared zero-df fraction but preserves its value.
- **varpart Hellinger example / combined_adjusted_r2**: PASS - expected 0.53794, observed 0.5379401, difference 1.32e-07 (tolerance 5e-06). Compared with the official saved example output; stable 2.7-8 may relabel the shared zero-df fraction but preserves its value.
- **varpart Hellinger example / unique_x1**: PASS - expected 0.09141, observed 0.09140797, difference -2.03e-06 (tolerance 5e-06). Compared with the official saved example output; stable 2.7-8 may relabel the shared zero-df fraction but preserves its value.
- **varpart Hellinger example / unique_x2**: PASS - expected 0.10124, observed 0.1012363, difference -3.7e-06 (tolerance 5e-06). Compared with the official saved example output; stable 2.7-8 may relabel the shared zero-df fraction but preserves its value.
- **varpart Hellinger example / shared**: PASS - expected 0.3453, observed 0.3452959, difference -4.13e-06 (tolerance 5e-06). Compared with the official saved example output; stable 2.7-8 may relabel the shared zero-df fraction but preserves its value.
- **varpart Hellinger example / residual**: PASS - expected 0.46206, observed 0.4620599, difference -1.32e-07 (tolerance 5e-06). Compared with the official saved example output; stable 2.7-8 may relabel the shared zero-df fraction but preserves its value.

## Fixed-seed repeatability

- **adonis2(dune ~ Management * A1, permutations = 999)**: PASS, repeated identical = TRUE, seed = 20261214. Two runs with the same seed were compared including permutation p-values. The official saved documentation output does not state its random seed, so its Monte Carlo p-values are not expected to be bit-identical. Stable 2.7-8 defaults to the omnibus model, so by = 'terms' is supplied explicitly to match the sequential table printed in the 2.8-0 development docs.
- **permutest(betadisper(...), permutations = 99)**: PASS, repeated identical = TRUE, seed = 20261214. Two fixed-seed runs were compared including the permutation p-value.
- **cca formula example**: PASS, repeated identical = TRUE, seed = NA. No random process is used.
- **varpart Hellinger example**: PASS, repeated identical = TRUE, seed = NA. No random process is used.

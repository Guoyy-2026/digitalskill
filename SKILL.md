---
name: soil-tree-nutrient-analysis
description: Analyze paired soil and tree or leaf nutrient datasets with vegan, including data preparation, compositional transformations, ordination, group comparisons, soil-plant association, variation partitioning, visualization, and cautious research conclusions. Use for orchard nutrient projects, especially mango and Yunnan-Nujiang soil/tissue datasets; not for DRIS/CND unless a separately validated implementation is supplied.
---

# Soil and Tree Nutrient Analysis

Perform a reproducible multivariate workflow on sample-level soil and tree/leaf nutrient data. The local `vegan` documentation clone in `references/vegan-docs/` is the authority for every vegan call. Do not invent functions, arguments, interpretations, or statistical promises.

## First read

1. Read [references/workflow.md](references/workflow.md) for data-shape requirements, decision rules, and conclusion boundaries.
2. Read [references/vegan-official-method-map.md](references/vegan-official-method-map.md) before selecting vegan functions. It maps each recommended method to the cloned official manual and its real examples.
3. Inspect the user's data dictionary and units. If sample identity, row orientation, block membership, or units are ambiguous, resolve those points before running models.

## Run the workflow

For a CSV with one row per soil/leaf sample, use:

```bash
Rscript scripts/analyze_nutrients.R \
  --input data.csv \
  --output results \
  --sample-col sample_id \
  --soil-cols "pH,OC,TN,AP,AK,Ca,Mg" \
  --tree-cols "N,P,K,Ca,Mg,Fe,Mn,Cu,Zn,B" \
  --group-col yield_class \
  --strata-col orchard_id \
  --covariate-cols "altitude,slope,age"
```

Use `--help` for all options. The script creates a cleaning summary, transformed data, exploratory summaries, ordination and association tables, diagnostic plots, a cautious Markdown report, RDS analysis objects, and `sessionInfo.txt`.

When the script cannot accommodate a valid design, reproduce the relevant official examples directly from the local clone and adapt only column names and model formulas. Keep the workflow scriptable and record transformations, exclusions, random seeds, permutation counts, and package versions.

## Analytical guardrails

- Treat tree/leaf nutrient concentrations as a composition only when dry-mass normalization or another meaningful closure justifies it. Use `decostand(..., method = "rclr")` for non-negative data with zeros; use the official `vegdist()` `"robust.aitchison"` support when a compositional distance is needed.
- Do not place pH, texture, CEC, altitude, slope, age, or management variables into the nutrient composition merely to make one matrix. Keep them in a separate covariate block.
- Use `adonis2()` for permutation-based group or model tests, and pair it with `betadisper()` plus `permutest()`. A significant PERMANOVA can reflect different group centroids, different dispersion, or both.
- Use `envfit()` only as an ordination-space association summary. Its vectors are linear approximations and its p-values require multiplicity control when many variables are tested.
- Use `varpart()` to partition explained variation among explicitly defined soil and covariate blocks. Report adjusted fractions and do not describe shared or unique fractions as causal effects.
- Interpret observational associations within the measured sample and model. State that causal conclusions require a design that identifies the effect, such as randomized or controlled experiments.

## Conclusion standard

Every conclusion must point to a stated method and result: sample size after exclusions, transformation, distance, model formula, statistic, p-value where used, effect or variance-explained estimate, assumption or dispersion check, and a limitation. Never infer a nutrient deficiency or fertilizer recommendation from ordination alone.

`vegan` does not implement DRIS, CND indices, critical tissue ranges, or fertility recommendations. If the project requires those outputs, treat them as a separate validated analysis and do not attribute them to this skill's vegan workflow.

## Installation

The installed personal copy is expected at:

`C:\Users\116机房教师端\.codex\skills\soil-tree-nutrient-analysis`

If `vegan` is unavailable, run [scripts/verify_vegan_examples.R](scripts/verify_vegan_examples.R) after installing it from CRAN or the official development source described in [references/vegan-official-method-map.md](references/vegan-official-method-map.md).

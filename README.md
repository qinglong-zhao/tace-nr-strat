# TACE-NR-Strat

**TACE Non-response Stratification and Target-Immune Therapeutic Allocation System**

**English** | [简体中文](README.zh-CN.md)

> Research prototype. All outputs are expression-based research stratification labels and **do not estimate treatment benefit or constitute clinical diagnosis or treatment advice**.  
> Research use only. No estimated treatment benefit is provided.

## Overview

This repository contains a frozen discovery-cohort reference model (`Frozen_Reference.rds`), a public example expression matrix (`Public_Example_Expression.rds`), and a single-sample scoring function (`score_expression.R`).

Given a gene-level log2 expression profile (on the same assay and expression scale as the reference model), `score_expression()` returns:

- primary template (K2) and exploratory template (K3) correlation projections;
- template compatibility (Compatible / Discordant / Unresolved) and displayed subtype;
- best correlation values and margins;
- LEN resistance expression score and ICI expression score;
- expression quadrant relative to the reference-cohort medians (LEN high/low × ICI high/low).

Reference model metadata: TACE five-gene research prototype 2.0, frozen from processed gene-level log2-scale data of GSE104580 / GPL570.

## Files

| File | Description |
| --- | --- |
| `score_expression.R` | Single-sample / multi-sample scoring function `score_expression(expression, model)` |
| `Frozen_Reference.rds` | Frozen discovery-cohort reference model (gene universe, centering parameters, K2/K3 centroids, LEN/ICI gene sets, thresholds, etc.) |
| `Public_Example_Expression.rds` | Public example input: gene-level log2 expression matrix |

## Requirements

- R (base R / `stats` only; no additional CRAN packages required). Developed under base R 4.x.

## Usage

```r
source("score_expression.R")

model <- readRDS("Frozen_Reference.rds")
expr  <- readRDS("Public_Example_Expression.rds")

# expr can be either:
#   - a named numeric vector (single sample), or
#   - a numeric matrix with genes as row names and samples as columns
res <- score_expression(expr, model)
print(res)
```

### Input requirements

- Numeric matrix or named numeric vector; matrices must have unique row names (gene identifiers);
- All genes in `model$universe` must be present; missing genes raise an error and return `no score returned` (**no imputation is performed**);
- All values must be finite (no `NA` / `Inf`);
- Gene-level log2 expression scale and assay must match the reference model (GSE104580 / GPL570 processed gene-level log2 scale). **Data from another platform or raw counts cannot be used directly.**

### Output columns

| Column | Description |
| --- | --- |
| `sample` | Sample name |
| `primary_template` | Primary template (K2: C1 / C2) |
| `exploratory_k3_template` | Exploratory template (K3: C1 / C2a / C2b) |
| `template_compatibility` | Agreement between the two template levels (Compatible / Discordant / Unresolved) |
| `displayed_subtype` | Displayed subtype after nesting |
| `k2_margin`, `k3_margin` | Difference between the best and second-best template correlations (≤ 1e-8 is treated as unresolved) |
| `k2_best_correlation`, `k3_best_correlation` | Correlation with the best template |
| `LEN_resistance_expression_score` | Mean expression difference between the LEN-resistance gene set and the reference gene set |
| `ICI_expression_score` | Mean difference of z-scored ICI gene sets (up − down) |
| `LEN_reference_median`, `ICI_reference_median` | Frozen reference-cohort thresholds (medians) |
| `expression_quadrant` | LEN high/low × ICI high/low expression quadrant |
| `scope` | Fixed note: `Research only; no estimated treatment benefit` |

## Method summary

1. Validate the input matrix and align genes to the frozen `model$universe`;
2. Center genes using frozen gene-wise centering values, compute Pearson correlations against the K2 / K3 centroids, and assign the best-matching template label; if the gap between the best and second-best correlation is ≤ 1e-8, the label is marked unresolved (`NA`);
3. Derive the displayed subtype by the nesting rule and assess agreement between the two template levels;
4. LEN score: mean expression difference between the `len_genes` and `len_reference` gene sets;
5. ICI score: z-score using `ici_mean` / `ici_sd`, then compute the mean difference between the up and down gene sets;
6. Classify samples into four expression quadrants using the frozen reference-cohort LEN / ICI median thresholds.

## Data provenance and citation

- The reference model is derived from processed gene-level log2 expression data of the public dataset **GSE104580** (platform **GPL570**). Please comply with the license and citation requirements of the original dataset when using or redistributing it.
- The `.rds` files in this repository are frozen research objects. Do not replace or retrain them and keep using the original threshold interpretation without re-validation.

## Disclaimer

This repository's code and model are for research and methodological study only. Outputs are **not** clinical test results and **must not** be used for diagnosis, prognosis, treatment selection, or medication decisions. Any clinical decision must be made by qualified healthcare professionals using the full clinical context.

Some expression features may be subject to copyright or database terms of use. Confirm data redistribution permissions before public distribution.

## License

No open-source license has been specified (no `LICENSE` file is included). To allow open reuse, add a license or contact the repository maintainer first.

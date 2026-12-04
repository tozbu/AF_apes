Markdown

# AF_apes

Analyses of STG and MTG tracts in all four great apes and humans.

## Overview

This repository contains two R scripts for analysing STG and MTG tract strength and lateralisation, along with their corresponding CSV datasets located at the repository root.

### Scripts

* **`Analyse STG MTG strength full dataset.R`** — Analyses STG and MTG tract strength (`linear.value`) across species using Bayesian lognormal mixed-effects models (`brms`), posterior predictive checks on the `log10` scale, trace diagnostics, species-specific tract estimates, pairwise differences and strength ratios within tracts, within-species `MTG/STG` ratios, and pairwise ratio comparisons.
* **`Analyse lateralisation ape vs. human.R`** — Analyses lateralisation (`AQ_norm` rescaled to `AQ_beta`) across `STG` and `MTG` using Bayesian Beta mixed-effects models (`brms`) for grouped (`species2`) and separated (`Species`) species comparisons, posterior predictive checks, trace diagnostics, back-transformed estimates on the original scale, pairwise contrasts, and posterior support percentages.

### Datasets (at repository root)

* `data STG MTG strength.csv`
* `data lateralisation ape vs. human.csv`

## Required R Packages

To run the analyses, you need **R** along with the following packages:

* `brms`
* `emmeans`
* `dplyr`
* `tidybayes`
* `ggplot2`
* `bayesplot`

Install them in R with:

```r
install.packages(c("brms", "emmeans", "dplyr", "tidybayes", "ggplot2", "bayesplot"))

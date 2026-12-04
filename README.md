# AF_apes

Analyses of STG and MTG tracts in all four great apes and humans.

## Overview

This repository contains two R scripts for analysing STG and MTG tract strength and lateralisation, along with their corresponding CSV datasets located at the repository root.

### Scripts

* **`Analyse STG MTG strength full dataset.R`** — Analyses STG and MTG tract strength (`linear.value`) across species using Bayesian lognormal mixed-effects models (`brms`), posterior predictive checks on the `log10` scale, trace diagnostics, species-specific tract estimates, pairwise differences and strength ratios within tracts, within-species `MTG/STG` ratios, and pairwise ratio comparisons.
* **`Analyse lateralisation ape vs. human.R`** — Analyses lateralisation (`AQ_norm` rescaled to `AQ_beta`) across `STG` and `MTG` using Bayesian Beta mixed-effects models (`brms`) for grouped (`species2`) and separated (`Species`) species comparisons, posterior predictive checks, trace diagnostics, back-transformed estimates on the original scale, pairwise contrasts, and posterior support percentages.

### Datasets (at repository root)

* `data STG MTG strength.csv`
* `data lateralisation ape vs. humans.csv`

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
```

## Running the Scripts

Run both scripts from the repository root directory:

```r
source("Analyse STG MTG strength full dataset.R")
source("Analyse lateralisation ape vs. human.R")
```

## References

Bürkner, P.-C. (2017). brms: An R package for Bayesian multilevel models using Stan. Journal of Statistical Software, 80(1), 1–28. https://doi.org/10.18637/jss.v080.i01

Bürkner, P.-C. (2018). Advanced Bayesian multilevel modeling with the R package brms. The R Journal, 10(1), 395–411. https://doi.org/10.32614/RJ-2018-017

Gabry, J., Simpson, D., Vehtari, A., Betancourt, M., & Masnick, A. (2019). Visualization in Bayesian workflow. Journal of the Royal Statistical Society Series A: Statistics in Society, 182(2), 389–402. https://doi.org/10.1111/rssa.12378

Kay, M. (2024). tidybayes: Tidy data and geoms for Bayesian models. R package. https://mjskay.github.io/tidybayes/

Lenth, R. V. (2024). emmeans: Estimated marginal means, aka least-squares means. R package. https://rvlenth.github.io/emmeans/

Wickham, H. (2016). ggplot2: Elegant graphics for data analysis. Springer-Verlag New York.

Wickham, H., François, R., Henry, L., Müller, K., & Vaughan, D. (2023). dplyr: A grammar of data manipulation. R package.

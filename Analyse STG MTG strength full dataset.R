# ==============================================================================
# Bayesian Analysis of STG and MTG Tract Strength Across Species
# ==============================================================================

# --- 1. Load required packages ------------------------------------------------

library(brms)
library(dplyr)
library(tidybayes)
library(ggplot2)
library(bayesplot)

# Optional: Set seed for reproducible MCMC sampling and posterior draws
set.seed(42)

# --- 2. Load and prepare data -------------------------------------------------
# Expected file location relative to the repository root (or script working directory)
d = read.csv("./data STG MTG strength.csv", header=T)

### Transform what is imported as integer and character into factors for the model
d$id = as.factor(d$id)
d$species = as.factor(d$species)
d$STG.MTG = as.factor(d$STG.MTG)


### Change the reference level to humans
d$species = relevel(d$species,ref="human")

# --- 3. Fit initial model & run diagnostics -----------------------------------
mod2 = brm(linear.value ~  L.R*STG.MTG +STG.MTG*species +
             (1+l.r.c+stg.mtg.c|id), data = d, family = "lognormal", chains =4, 
           cores = 4, warmup = 2000, 
           iter = 4000, control=list(adapt_delta=0.9))

prior_summary(mod2)

summary(mod2)


## Customised pp check in log 10 to see better. 

# 1. Extract observed y and posterior predictions (yrep)
y <- mod2$data$linear.value
yrep <- posterior_predict(mod2, ndraws = 100)

# 2. Transform y and yrep to log10 scale and plot
ppc_dens_overlay(y = log10(y), yrep = log10(yrep)) +
  labs(
    x = "log10(linear.value) [ 1 = 10, 2 = 100, 3 = 1000 ]",
    y = "Density",
    title = "Posterior Predictive Check (log10 Scale)"
  ) +
  theme_classic()

# Open a wide graphics device on Windows before plotting MCMC trace diagnostics
if (.Platform$OS.type == "windows") {
  windows(15, 10)
}
mcmc_plot(mod2 , type = "trace")

# --- 4. Fit model with centered hemisphere (L.R) (l.r.c2) ----------------------------------
### rerun the model with centered L.R on 0
d$l.r.c2 = as.numeric(scale(as.numeric(as.factor(d$L.R)))) 

mod2.p = brm(linear.value ~  l.r.c2*STG.MTG +STG.MTG*species +
               (1+l.r.c+stg.mtg.c|id), data = d, chains =4, family = "lognormal", 
             cores = 4, warmup = 2000, 
             iter = 4000, control=list(adapt_delta=0.9))

summary(mod2.p)

# --- 5. Species-specific estimates per tract (STG & MTG) ----------------------
### Get estimates and CI for each species separately for STG and MTG ####

ce4 = conditional_effects(mod2.p)

ce4 = data.frame(ce4["STG.MTG:species"])

names(ce4)

tab.est = ce4[,c("STG.MTG.species.STG.MTG","STG.MTG.species.species",
                 "STG.MTG.species.estimate__", "STG.MTG.species.se__", "STG.MTG.species.lower__", "STG.MTG.species.upper__")]

colnames(tab.est) = c("STG_MTG", "species", "estimate", "se", "lower.95.ci", "upper.95.ci")

# --- 6. Pairwise comparisons between species within each tract ----------------
#### pairwise comparison for each species against each other and for each tract ####

#### Comparing absolute tract length

# 1. Define prediction grid
grid <- expand.grid(
  species = unique(d$species),
  STG.MTG = c("STG", "MTG"),
  l.r.c2  = 0
)

# 2. Extract linear expected posterior values (.epred)
draws_linear <- grid %>%
  add_epred_draws(mod2.p, re_formula = NA) %>%
  mutate(species = as.character(species)) # Convert factor to character

# 3. Compute all unique pairwise comparisons in linear space
pairwise_table <- draws_linear %>%
  select(STG.MTG, species, .draw, .epred) %>%
  # Join on STG.MTG and .draw to pair species together per posterior sample
  full_join(
    ., ., 
    by = c("STG.MTG", ".draw"), 
    suffix = c("_1", "_2"), 
    relationship = "many-to-many" # Explicitly allow pairing rows
  ) %>%
  # Filter for unique pairs (alphabetical ordering eliminates self-matches and duplicate mirrors)
  filter(species_1 < species_2) %>% 
  # Compute absolute linear difference (same scale as conditional_effects)
  mutate(
    contrast = paste(species_1, "-", species_2),
    diff_linear = .epred_1 - .epred_2
  ) %>%
  # Summarize results
  group_by(STG.MTG, contrast) %>%
  summarise(
    `Mean Diff (Linear)` = mean(diff_linear),
    `SD`                 = sd(diff_linear),
    `lower.95.ci`            = quantile(diff_linear, 0.025),
    `upper.95.ci`           = quantile(diff_linear, 0.975),
    `p.support.sup1`         = mean(diff_linear > 0) * 100,
    `p.support.bellow1`         = mean(diff_linear < 0) * 100,
    .groups              = "drop"
  ) %>%
  arrange(STG.MTG, contrast)

###### Comparing strength ratio difference between species

# 1. Extract species list and tracts
species_list <- unique(as.character(d$species))
tracts       <- c("STG", "MTG")

# 2. Extract linear expected posterior values per species and tract
linear_draws <- list()

for (t in tracts) {
  linear_draws[[t]] <- list()
  for (s in species_list) {
    nd <- data.frame(species = s, STG.MTG = t, l.r.c2 = 0)
    # posterior_epred calculates draws directly on the linear scale
    linear_draws[[t]][[s]] <- as.vector(posterior_epred(mod2.p, newdata = nd, re_formula = NA))
  }
}

# 3. Generate all pairwise combinations
species_pairs <- combn(species_list, 2, simplify = FALSE)

# 4. Compute pairwise ratios per tract (larger species first)
all_tract_results <- list()

for (t in tracts) {
  tract_pairs <- lapply(species_pairs, function(pair) {
    s1 <- pair[1]
    s2 <- pair[2]
    
    draws1 <- linear_draws[[t]][[s1]]
    draws2 <- linear_draws[[t]][[s2]]
    
    # Preliminary ratio to check which species has higher average value
    ratio_raw <- draws1 / draws2
    
    # Put the species with the larger expected value first
    if (mean(ratio_raw, na.rm = TRUE) >= 1) {
      fold_change <- ratio_raw
      contrast_label <- paste0(s1, " / ", s2)
    } else {
      fold_change <- 1 / ratio_raw  # Invert draw-by-draw
      contrast_label <- paste0(s2, " / ", s1)
    }
    
    fold_change <- fold_change[is.finite(fold_change)]
    
    data.frame(
      Tract               = t,
      Contrast            = contrast_label,
      `mean.ratio` = mean(fold_change),
      `SE`                = sd(fold_change),
      `lower.95.ci`           = as.numeric(quantile(fold_change, 0.025)),
      `upper.95.ci`          = as.numeric(quantile(fold_change, 0.975)),
      `p.support`         = mean(fold_change > 1) * 100,
      check.names         = FALSE
    )
  })
  
  all_tract_results[[t]] <- do.call(rbind, tract_pairs)
}

# 5. Combine into a single summary table
pairwise_tract_table <- do.call(rbind, all_tract_results)
rownames(pairwise_tract_table) <- NULL

# --- 7. Within-species MTG/STG ratios & pairwise ratio comparisons ----------
### get the ratio STG/MTG for each species

# 1. Get unique species list from your dataset
species_list <- unique(d$species)

# Initialize a named list to store draw-by-draw ratios for each species
ratio_draws_list <- list()

# 2. Compute MTG/STG ratio draw-by-draw directly in linear space
ratio_results <- lapply(species_list, function(s) {
  
  # Define newdata for STG and MTG for the current species
  nd_stg <- data.frame(species = s, STG.MTG = "STG", l.r.c2 = 0)
  nd_mtg <- data.frame(species = s, STG.MTG = "MTG", l.r.c2 = 0)
  
  # posterior_epred() returns draws directly in LINEAR space
  linear_draws_stg <- posterior_epred(mod2.p, newdata = nd_stg, re_formula = NA)
  linear_draws_mtg <- posterior_epred(mod2.p, newdata = nd_mtg, re_formula = NA)
  
  # Calculate ratio in linear space (draw-by-draw)
  ratio_draws <- as.vector(linear_draws_mtg) / as.vector(linear_draws_stg)
  
  # Save into the list for pairwise comparisons later
  ratio_draws_list[[s]] <<- ratio_draws
  
  # Return summary row
  data.frame(
    species            = s,
    `Ratio (MTG/STG)` = mean(ratio_draws),
    `SE`              = sd(ratio_draws),
    `lower.95.ci`     = quantile(ratio_draws, 0.025),
    `upper.95.ci`     = quantile(ratio_draws, 0.975),
    `p.support.sup1`  = mean(ratio_draws > 1) * 100,
    `p.support.bellow1` = mean(ratio_draws < 1) * 100,
    check.names       = FALSE
  )
})

# Combine into a clean summary table for single species ratios
ratio_table <- do.call(rbind, ratio_results)
rownames(ratio_table) <- NULL


#### Get pairwise comparisons of the ratio MTG/STG


# 3. Generate all unique pairwise combinations of species
species_pairs <- combn(species_list, 2, simplify = FALSE)

# 4. Compute pairwise comparisons on the ratio strength
pairwise_ratio_results <- lapply(species_pairs, function(pair) {
  s1 <- pair[1]
  s2 <- pair[2]
  
  r1 <- ratio_draws_list[[s1]]
  r2 <- ratio_draws_list[[s2]]
  
  # Calculate fold change / relative ratio between species' MTG/STG ratios
  fold_change <- r1 / r2
  fold_change <- fold_change[is.finite(fold_change)]
  
  # If species 2 is larger on average, flip to (Species 2 / Species 1) for intuitive contrast direction
  if (mean(fold_change) < 1) {
    fold_change <- 1 / fold_change # Flips draw-by-draw
    contrast_label <- paste(s2, "/", s1)
  } else {
    contrast_label <- paste(s1, "/", s2)
  }
  
  data.frame(
    Contrast            = contrast_label,
    `mean.ratio`        = mean(fold_change),
    `SE`                = sd(fold_change),
    `lower.95.ci`       = as.numeric(quantile(fold_change, 0.025)),
    `upper.95.ci`       = as.numeric(quantile(fold_change, 0.975)),
    `p.support`         = mean(fold_change > 1) * 100,
    check.names         = FALSE
  )
})

# 5. Combine into a clean pairwise comparison table
pairwise_table_ratio <- do.call(rbind, pairwise_ratio_results)
rownames(pairwise_table_ratio) <- NULL

# View the final table
print(pairwise_table_ratio)


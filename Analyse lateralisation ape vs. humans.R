# ==============================================================================
# Bayesian Beta Regression of Lateralisation (AQ) in Apes vs. Humans
# ==============================================================================

# --- 1. Load required packages ------------------------------------------------
library(brms)
library(emmeans)
library(dplyr)
library(tidybayes)
library(ggplot2)
library(bayesplot)

# Optional: Set seed for reproducible MCMC sampling and posterior draws
set.seed(42)

# --- 2. Load and transform data for Beta regression --------------------------
# Open the dataset

dl= read.csv("./data lateralisation ape vs. humans.csv", header = T)

### Transform what is imported as integer and character into factors for the model
dl$id = as.factor(dl$id)
dl$species = as.factor(dl$species)
dl$STG.MTG = as.factor(dl$STG.MTG)


#### Transformt the data to use beta model (so need to have data born between 0 and 1 with 0.5 coreesponding to no symetry)


dl$AQ_beta = (dl$AQ_norm+2)/4

if (.Platform$OS.type == "windows") {
  windows()
}
hist(dl$AQ_beta)

head(dl,10)

### later to retrace the predictions

#y_pred <- (z_pred * 4) - 2

mprior = get_prior(AQ_beta ~  species2*STG.MTG +
                     (1|id), family = "Beta",data = dl)

# --- 3. Model 1 (species2): Fit, diagnostics, and summaries -----------------
mod.l = brm(AQ_beta ~  species2*STG.MTG +
              (1|id), family = "Beta" ,data = dl, chains =4, 
            cores = 4, warmup = 2000, 
            iter = 4000, control=list(adapt_delta=0.9))

summary(mod.l)


### pp_check 

if (.Platform$OS.type == "windows") {
  windows()
}
pp_check(mod.l, ndraws = 1000) 

#### chain conversion check
if (.Platform$OS.type == "windows") {
  windows(15,10)
}
mcmc_plot(mod.l , type = "trace")



# ----------------------------------------------------------------------
# 1. Extract Posterior Draws & Apply Inverse Logit + Custom Rescaling
# ----------------------------------------------------------------------
draws <- emmeans(mod.l, ~ species2 | STG.MTG) %>%
  gather_emmeans_draws() %>%
  mutate(
    # Step 1: plogis(.value) converts logit scale to Beta [0, 1] scale
    # Step 2: Multiply by 4 and subtract 2 to convert [0, 1] scale to [-2, 2] scale
    AQ_orig = (plogis(.value) * 4) - 2
  )

# ----------------------------------------------------------------------
# 2. Estimated Means & 95% CIs on original [-2, 2] scale
# ----------------------------------------------------------------------
species_summary <- draws %>%
  group_by(STG.MTG, species2) %>%
  mean_qi(AQ_orig, .width = 0.95) %>%
  select(STG.MTG, species2, mean = AQ_orig, .lower, .upper)

species_summary




# ----------------------------------------------------------------------
# 3. Pairwise Differences (Species A - Species B) within STG & MTG
# ----------------------------------------------------------------------
species_contrasts <- draws %>%
  compare_levels(variable = AQ_orig, by = species2) %>%
  group_by(STG.MTG, species2) %>% # 'species2' labels the pair comparison
  mean_qi(AQ_orig, .width = 0.95) %>%
  rename(contrast = species2, diff_mean = AQ_orig)

species_contrasts




#### compile % posterior support


# Extract posterior draws for fixed effects
draws <- mod.l %>% 
  spread_draws(b_Intercept, b_species2human, b_STG.MTGSTG, `b_species2human:STG.MTGSTG`) 

# Calculate tract-specific species effects per iteration:
draws_tracts <- draws %>% 
  mutate(
    # Species effect for STG (reference level)
    effect_STG = b_species2human,
    # Species effect for MTG (main effect + interaction)
    effect_MTG = b_species2human + `b_species2human:STG.MTGSTG`
  )

# Calculate % posterior support (> 0) for each tract
support_summary <- draws_tracts %>% 
  summarise(
    pct_support_STG = mean(effect_STG > 0) * 100,
    pct_support_MTG = mean(effect_MTG > 0) * 100
  )

print(support_summary)

# --- 4.Additional Model (separated Species): Fit, diagnostics, and summaries --------
####### Repeat but separating the species ####


mod.l2 = brm(AQ_beta ~  Species*STG.MTG +
               (1|id), family = "Beta" ,data = dl, chains =4, 
             cores = 4, warmup = 2000, 
             iter = 4000, control=list(adapt_delta=0.9))

if (.Platform$OS.type == "windows") {
  windows()
}
pp_check(mod.l2, ndraws = 1000)


summary(mod.l2)


# ----------------------------------------------------------------------
# 1. Extract Posterior Draws & Apply Inverse Logit + Custom Rescaling
# ----------------------------------------------------------------------
draws <- emmeans(mod.l2, ~ Species | STG.MTG) %>%
  gather_emmeans_draws() %>%
  mutate(
    # Step 1: plogis(.value) converts logit scale to Beta [0, 1] scale
    # Step 2: Multiply by 4 and subtract 2 to convert [0, 1] scale to [-2, 2] scale
    AQ_orig = (plogis(.value) * 4) - 2
  )

# ----------------------------------------------------------------------
# 2. Estimated Means & 95% CIs on original [-2, 2] scale
# ----------------------------------------------------------------------
species_summary <- draws %>%
  group_by(STG.MTG, Species) %>%
  mean_qi(AQ_orig, .width = 0.95) %>%
  select(STG.MTG, Species, mean = AQ_orig, .lower, .upper)

species_summary


# ----------------------------------------------------------------------
#3. Pairwise Differences (Species A - Species B) & % Posterior Support
# ----------------------------------------------------------------------
species_contrasts <- draws %>%
  compare_levels(variable = AQ_orig, by = Species) %>%
  group_by(STG.MTG, Species) %>%
  summarise(
    # Calculate mean and 95% quantile interval on the [-2, 2] scale
    diff_mean = mean(AQ_orig),
    .lower = quantile(AQ_orig, 0.025),
    .upper = quantile(AQ_orig, 0.975),
    # Calculate % of posterior draws supporting the direction of the difference
    pct_support = max(mean(AQ_orig > 0), mean(AQ_orig < 0)) * 100,
    .groups = "drop"
  ) %>%
  rename(contrast = Species)

species_contrasts

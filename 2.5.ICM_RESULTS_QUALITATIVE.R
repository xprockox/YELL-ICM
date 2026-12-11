################################################################################
### ------------------ Integrated Community Model (ICM) -------------------- ###
### -------------------- Qualitative results summaries --------------------- ###
### -------------------- Last updated: Dec. 11, 2026 ----------------------- ###
### -------------------- Contact: xprockox@gmail.com ----------------------- ###
################################################################################

### This script does the following:
###   1. Cleans posterior samples and defines regression coefficient labels
###   2. Summarizes posterior regression coefficients and directional probabilities
###   3. Classifies evidence for regression effects using nested 95%, 80%,
###      and 50% posterior credible intervals
###   4. Generates qualitative summaries of regression effects across the
###      modeled ecological community
###   5. Quantifies changes in elk and wolf abundance and stage distributions
###      over the study period
###   6. Quantifies changes in aspen stem density over the regression period
###   7. Prints coefficient evidence and population change summaries

################################################################################
#########------------------- Load packages ---------------------################
################################################################################

library(tidyverse)
library(MCMCvis)
library(coda)
library(stringr)

################################################################################
############------------------ Load results --------------------################
################################################################################

# load model results
load("data/outputs/ICM_output_2026-12-11.RData")

################################################################################
############--------------- Load helper functions --------------################
################################################################################

source("2.0.ICM_RESULTS_HELPER_FUNCTIONS.R")

################################################################################
#########--------------- Clean posterior samples ---------------################
################################################################################

cleaned <- clean_mcmc_samples(icm_samples)

icm_clean <- cleaned$icm_clean
post_mat <- cleaned$post_mat
bad_summary <- cleaned$bad_summary

# Review posterior columns removed because they contained nonfinite values
bad_summary

################################################################################
#########---------------- Coefficient labels -------------------################
################################################################################

pretty_coef_labels <- c(
  # elk calf survival
  beta0_calfSurv = "Calf survival intercept",
  beta1_calfSurv_wolfN = "Calf survival wolf effect",
  beta2_calfSurv_winterSeverity = "Calf survival winter severity effect",
  beta3_calfSurv_grizN = "Calf survival grizzly effect",
  beta4_calfSurv_cougarN = "Calf survival cougar effect",
  beta5_calfSurv_elkN = "Calf survival density dependence effect",
  
  # elk young-adult survival
  beta0_yaSurv = "YA survival intercept",
  beta1_yaSurv_wolfN = "YA survival wolf effect",
  beta2_yaSurv_winterSeverity = "YA survival winter severity effect",
  beta4_yaSurv_cougarN = "YA survival cougar effect",
  beta5_yaSurv_elkN = "YA survival density dependence effect",
  beta6_yaSurv_annualNpp = "YA survival annual NPP effect",
  beta7_yaSurv_browndown = "YA survival browndown effect",
  beta8_yaSurv_pdsi = "YA survival PDSI effect",
  beta9_yaSurv_harvest = "YA survival harvest effect",
  
  # elk old-adult survival
  beta0_oaSurv = "OA survival intercept",
  beta1_oaSurv_wolfN = "OA survival wolf effect",
  beta2_oaSurv_winterSeverity = "OA survival winter severity effect",
  beta4_oaSurv_cougarN = "OA survival cougar effect",
  beta5_oaSurv_elkN = "OA survival density dependence effect",
  beta6_oaSurv_annualNpp = "OA survival annual NPP effect",
  beta7_oaSurv_browndown = "OA survival browndown effect",
  beta8_oaSurv_pdsi = "OA survival PDSI effect",
  beta9_oaSurv_harvest = "OA survival harvest effect",
  
  # wolf pup survival
  beta0_wpupSurv = "Wolf pup survival intercept",
  beta1_wpupSurv_elkN = "Wolf pup survival elk effect",
  beta2_wpupSurv_bisonN = "Wolf pup survival bison effect",
  beta3_wpupSurv_wolfN = "Wolf pup survival density dependence effect",
  
  # wolf adult survival
  beta0_wadSurv = "Wolf adult survival intercept",
  beta1_wadSurv_elkN = "Wolf adult survival elk effect",
  beta2_wadSurv_bisonN = "Wolf adult survival bison effect",
  beta3_wadSurv_wolfN = "Wolf adult survival density dependence effect",
  
  # population-process coefficients
  beta1_griz_elkCalves = "Grizzly elk calves effect",
  beta1_bison_cull = "Bison cull/harvest effect",
  beta1_cougar_elk = "Cougar elk effect",
  
  # aspen density
  beta0_aspen = "Aspen density intercept",
  beta1_aspen_elkN = "Aspen density elk effect",
  beta2_aspen_bisonN = "Aspen density bison effect"
)

################################################################################
#########---------------- Evidence classification --------------################
################################################################################

coef_names <- names(pretty_coef_labels)[
  names(pretty_coef_labels) %in% colnames(post_mat)
]

coef_evidence <- bind_rows(
  lapply(
    coef_names,
    function(parameter) {
      
      classify_evidence(
        post_mat[, parameter]
      ) %>%
        mutate(
          parameter = parameter,
          label = pretty_coef_labels[[parameter]],
          .before = 1
        )
    }
  )
) %>%
  mutate(
    evidence = factor(
      evidence,
      levels = c(
        "Strong",
        "Moderate",
        "Weak",
        "Little/none"
      )
    )
  ) %>%
  arrange(
    evidence,
    desc(abs(median))
  )

strong_effects <- coef_evidence %>%
  filter(
    evidence == "Strong",
    !str_detect(label, regex("intercept", ignore_case = TRUE))
  )

moderate_effects <- coef_evidence %>%
  filter(
    evidence == "Moderate",
    !str_detect(label, regex("intercept", ignore_case = TRUE))
  )

weak_effects <- coef_evidence %>%
  filter(
    evidence == "Weak",
    !str_detect(label, regex("intercept", ignore_case = TRUE))
  )

little_effects <- coef_evidence %>%
  filter(
    evidence == "Little/none",
    !str_detect(label, regex("intercept", ignore_case = TRUE))
  )

# Inspect complete coefficient evidence table
coef_evidence

################################################################################
#########---------------- Coefficient summaries ----------------################
################################################################################

cat(
  "\n",
  "--------------------------------------------------------\n",
  "COEFFICIENT EVIDENCE SUMMARY\n",
  "--------------------------------------------------------\n\n",
  
  "-----------------------------------\n",
  "Strong evidence\n",
  "95% credible interval excludes zero\n",
  "-----------------------------------\n",
  format_evidence_lines(
    strong_effects,
    interval = "95"
  ),
  "\n\n",
  
  "-----------------------------------\n",
  "Moderate evidence\n",
  "80% credible interval excludes zero\n",
  "-----------------------------------\n",
  format_evidence_lines(
    moderate_effects,
    interval = "80"
  ),
  "\n\n",
  
  "-----------------------------------\n",
  "Weak evidence\n",
  "50% credible interval excludes zero\n",
  "-----------------------------------\n",
  format_evidence_lines(
    weak_effects,
    interval = "50"
  ),
  "\n\n",
  
  "-----------------------------------\n",
  "Little or no evidence\n",
  "50% credible interval includes zero\n",
  "-----------------------------------\n",
  format_evidence_lines(
    little_effects,
    interval = "50"
  ),
  "\n"
)

################################################################################
#########---------------- Abundance summaries ------------------################
################################################################################

elk_stage_map <- c(
  elk_N_1y = "Yearling",
  elk_N_ya = "Young adult",
  elk_N_oa = "Old adult",
  elk_N_female = "Total females"
)

wolf_stage_map <- c(
  wolf_N_p = "Pups",
  wolf_N_a = "Adults",
  wolf_N_tot = "Total wolves"
)

aspen_stage_map <- c(
  aspen_R = "Realized density",
  aspen_expected_R = "Expected density"
)

elk_N_summ <- extract_abundance_summary(
  mcmc_obj = icm_clean,
  params = c(
    "elk_N_1y",
    "elk_N_ya",
    "elk_N_oa",
    "elk_N_female"
  ),
  years = community_years,
  stage_map = elk_stage_map
)

wolf_N_summ <- extract_abundance_summary(
  mcmc_obj = icm_clean,
  params = c(
    "wolf_N_p",
    "wolf_N_a",
    "wolf_N_tot"
  ),
  years = community_years,
  stage_map = wolf_stage_map
)

aspen_R_summ <- extract_abundance_summary(
  mcmc_obj = icm_clean,
  params = c(
    "aspen_R",
    "aspen_expected_R"
  ),
  years = community_years,
  stage_map = aspen_stage_map
)

################################################################################
#########---------------- Elk population change ----------------################
################################################################################

elk_total_df <- elk_N_summ %>%
  filter(stage == "Total females") %>%
  arrange(year) %>%
  drop_na(mean)

elk_yearling_df <- elk_N_summ %>%
  filter(stage == "Yearling") %>%
  arrange(year) %>%
  drop_na(mean)

elk_ya_df <- elk_N_summ %>%
  filter(stage == "Young adult") %>%
  arrange(year) %>%
  drop_na(mean)

elk_oa_df <- elk_N_summ %>%
  filter(stage == "Old adult") %>%
  arrange(year) %>%
  drop_na(mean)

elk_first_year <- min(
  elk_total_df$year,
  na.rm = TRUE
)

elk_last_year <- max(
  elk_total_df$year,
  na.rm = TRUE
)

elk_first_total <- elk_total_df %>%
  filter(year == elk_first_year) %>%
  pull(mean)

elk_last_total <- elk_total_df %>%
  filter(year == elk_last_year) %>%
  pull(mean)

elk_pct_change <- 100 * (
  elk_last_total - elk_first_total
) / elk_first_total

elk_lambda_geom <- (
  elk_last_total / elk_first_total
)^(1 / (elk_last_year - elk_first_year))

elk_annual_pct_change <- 100 * (
  elk_lambda_geom - 1
)

# Annual posterior-mean stage distribution
elk_stage_distribution <- elk_yearling_df %>%
  select(
    year,
    yearling = mean
  ) %>%
  left_join(
    elk_ya_df %>%
      select(
        year,
        young_adult = mean
      ),
    by = "year"
  ) %>%
  left_join(
    elk_oa_df %>%
      select(
        year,
        old_adult = mean
      ),
    by = "year"
  ) %>%
  mutate(
    stage_total =
      yearling +
      young_adult +
      old_adult,
    
    prop_yearling =
      yearling / stage_total,
    
    prop_young_adult =
      young_adult / stage_total,
    
    prop_old_adult =
      old_adult / stage_total
  )

elk_first_stage_distribution <- elk_stage_distribution %>%
  filter(year == elk_first_year)

elk_last_stage_distribution <- elk_stage_distribution %>%
  filter(year == elk_last_year)

################################################################################
#########--------------- Wolf population change ----------------################
################################################################################

wolf_total_df <- wolf_N_summ %>%
  filter(stage == "Total wolves") %>%
  arrange(year) %>%
  drop_na(mean)

wolf_pup_df <- wolf_N_summ %>%
  filter(stage == "Pups") %>%
  arrange(year) %>%
  drop_na(mean)

wolf_adult_df <- wolf_N_summ %>%
  filter(stage == "Adults") %>%
  arrange(year) %>%
  drop_na(mean)

wolf_first_year <- min(
  wolf_total_df$year,
  na.rm = TRUE
)

wolf_last_year <- max(
  wolf_total_df$year,
  na.rm = TRUE
)

wolf_first_total <- wolf_total_df %>%
  filter(year == wolf_first_year) %>%
  pull(mean)

wolf_last_total <- wolf_total_df %>%
  filter(year == wolf_last_year) %>%
  pull(mean)

wolf_pct_change <- 100 * (
  wolf_last_total - wolf_first_total
) / wolf_first_total

wolf_lambda_geom <- (
  wolf_last_total / wolf_first_total
)^(1 / (wolf_last_year - wolf_first_year))

wolf_annual_pct_change <- 100 * (
  wolf_lambda_geom - 1
)

# Annual posterior-mean stage distribution
wolf_stage_distribution <- wolf_pup_df %>%
  select(
    year,
    pups = mean
  ) %>%
  left_join(
    wolf_adult_df %>%
      select(
        year,
        adults = mean
      ),
    by = "year"
  ) %>%
  mutate(
    stage_total =
      pups +
      adults,
    
    prop_pups =
      pups / stage_total,
    
    prop_adults =
      adults / stage_total
  )

wolf_first_stage_distribution <- wolf_stage_distribution %>%
  filter(year == wolf_first_year)

wolf_last_stage_distribution <- wolf_stage_distribution %>%
  filter(year == wolf_last_year)

################################################################################
#########---------------- Aspen density change ------------------###############
################################################################################

aspen_realized_df <- aspen_R_summ %>%
  filter(stage == "Realized density") %>%
  arrange(year) %>%
  drop_na(mean)

aspen_expected_df <- aspen_R_summ %>%
  filter(stage == "Expected density") %>%
  arrange(year) %>%
  drop_na(mean)

aspen_first_year <- min(aspen_realized_df$year)

aspen_last_year <- max(aspen_realized_df$year)

aspen_first_density <- aspen_realized_df %>%
  filter(year == aspen_first_year) %>%
  pull(mean)

aspen_last_density <- aspen_realized_df %>%
  filter(year == aspen_last_year) %>%
  pull(mean)

aspen_pct_change <- 100 * (
  aspen_last_density - aspen_first_density
) / aspen_first_density

aspen_absolute_change <- (
  aspen_last_density - aspen_first_density
)

aspen_annual_pct_change <- 100 * (
  (aspen_last_density / aspen_first_density)^
    (1 / (aspen_last_year - aspen_first_year)) - 1
)

# Expected density in the first and last regression years
aspen_first_expected <- aspen_expected_df %>%
  filter(year == aspen_first_year) %>%
  pull(mean)

aspen_last_expected <- aspen_expected_df %>%
  filter(year == aspen_last_year) %>%
  pull(mean)

aspen_expected_pct_change <- 100 * (
  aspen_last_expected - aspen_first_expected
) / aspen_first_expected

################################################################################
#########--------------- Aspen regression effects ---------------###############
################################################################################

aspen_effect_names <- c(
  "beta1_aspen_elkN",
  "beta2_aspen_bisonN"
)

aspen_effect_summary <- bind_rows(
  lapply(aspen_effect_names, function(parameter) {
    
    draws <- post_mat[, parameter]
    
    # Percentage change per 1-SD increase in abundance
    pct_draws <- 100 * (exp(draws) - 1)
    
    tibble(
      parameter = parameter,
      label = pretty_coef_labels[[parameter]],
      median_pct_change = median(pct_draws),
      mean_pct_change = mean(pct_draws),
      low = quantile(pct_draws, 0.025),
      high = quantile(pct_draws, 0.975),
      probability_negative = mean(draws < 0),
      probability_positive = mean(draws > 0)
    )
  })
)

aspen_effect_summary

################################################################################
#########------------- Population change summaries -------------################
################################################################################

cat(
  "\n",
  "----------------------------\n",
  "------  ELK SUMMARY  -------\n",
  "----------------------------\n\n",
  
  "Population change\n",
  "-----------------\n",
  "Years: ",
  elk_first_year,
  " to ",
  elk_last_year,
  "\n",
  
  "First-year total females: ",
  round(elk_first_total),
  "\n",
  
  "Last-year total females: ",
  round(elk_last_total),
  "\n",
  
  "Total percent change: ",
  round(elk_pct_change, 1),
  "%\n",
  
  "Geometric lambda: ",
  round(elk_lambda_geom, 3),
  "\n",
  
  "Annual percent change: ",
  round(elk_annual_pct_change, 1),
  "%\n\n",
  
  "Stage distribution\n",
  "------------------\n",
  
  "Yearlings: ",
  elk_first_year,
  " = ",
  round(
    100 * elk_first_stage_distribution$prop_yearling,
    1
  ),
  "%; ",
  elk_last_year,
  " = ",
  round(
    100 * elk_last_stage_distribution$prop_yearling,
    1
  ),
  "%\n",
  
  "Young adults: ",
  elk_first_year,
  " = ",
  round(
    100 * elk_first_stage_distribution$prop_young_adult,
    1
  ),
  "%; ",
  elk_last_year,
  " = ",
  round(
    100 * elk_last_stage_distribution$prop_young_adult,
    1
  ),
  "%\n",
  
  "Old adults: ",
  elk_first_year,
  " = ",
  round(
    100 * elk_first_stage_distribution$prop_old_adult,
    1
  ),
  "%; ",
  elk_last_year,
  " = ",
  round(
    100 * elk_last_stage_distribution$prop_old_adult,
    1
  ),
  "%\n\n",
  
  "----------------------------\n",
  "------  WOLF SUMMARY  ------\n",
  "----------------------------\n\n",
  
  "Population change\n",
  "-----------------\n",
  "Years: ",
  wolf_first_year,
  " to ",
  wolf_last_year,
  "\n",
  
  "First-year total wolves: ",
  round(wolf_first_total),
  "\n",
  
  "Last-year total wolves: ",
  round(wolf_last_total),
  "\n",
  
  "Total percent change: ",
  round(wolf_pct_change, 1),
  "%\n",
  
  "Geometric lambda: ",
  round(wolf_lambda_geom, 3),
  "\n",
  
  "Annual percent change: ",
  round(wolf_annual_pct_change, 1),
  "%\n\n",
  
  "Stage distribution\n",
  "------------------\n",
  
  "Pups: ",
  wolf_first_year,
  " = ",
  round(
    100 * wolf_first_stage_distribution$prop_pups,
    1
  ),
  "%; ",
  wolf_last_year,
  " = ",
  round(
    100 * wolf_last_stage_distribution$prop_pups,
    1
  ),
  "%\n",
  
  "Adults: ",
  wolf_first_year,
  " = ",
  round(
    100 * wolf_first_stage_distribution$prop_adults,
    1
  ),
  "%; ",
  wolf_last_year,
  " = ",
  round(
    100 * wolf_last_stage_distribution$prop_adults,
    1
  ),
  "%\n"
)

cat(
  "\n",
  "----------------------------\n",
  "------ ASPEN SUMMARY -------\n",
  "----------------------------\n\n",
  
  "Realized stem density change\n",
  "----------------------------\n",
  
  "Years: ",
  aspen_first_year,
  " to ",
  aspen_last_year,
  "\n",
  
  "First-year stems > 120 cm per plot: ",
  round(aspen_first_density, 2),
  "\n",
  
  "Last-year stems > 120 cm per plot: ",
  round(aspen_last_density, 2),
  "\n",
  
  "Absolute change in stems per plot: ",
  round(aspen_absolute_change, 2),
  "\n",
  
  "Total percent change: ",
  round(aspen_pct_change, 1),
  "%\n",
  
  "Geometric annual percent change: ",
  round(aspen_annual_pct_change, 1),
  "%\n\n",
  
  "Expected stem density change\n",
  "----------------------------\n",
  
  "First-year expected stems per plot: ",
  round(aspen_first_expected, 2),
  "\n",
  
  "Last-year expected stems per plot: ",
  round(aspen_last_expected, 2),
  "\n",
  
  "Total percent change: ",
  round(aspen_expected_pct_change, 1),
  "%\n\n",
  
  "Herbivore regression effects\n",
  "----------------------------\n",
  
  "Effects represent percentage changes in expected stem density\n",
  "per one-standard-deviation increase in herbivore abundance,\n",
  "holding the other herbivore constant.\n\n",
  
  paste(
    sprintf(
      "%s: %.1f%% (95%% CI: %.1f%% to %.1f%%); P(negative) = %.3f",
      aspen_effect_summary$label,
      aspen_effect_summary$median_pct_change,
      aspen_effect_summary$low,
      aspen_effect_summary$high,
      aspen_effect_summary$probability_negative
    ),
    collapse = "\n"
  ),
  
  "\n"
)

################################################################################
#########---------------- Optional inspection ------------------################
################################################################################

# Complete evidence-classification table
coef_evidence

# Annual stage distributions
elk_stage_distribution
wolf_stage_distribution

# First- and last-year stage distributions
elk_first_stage_distribution
elk_last_stage_distribution

wolf_first_stage_distribution
wolf_last_stage_distribution

# Annual aspen density estimates
aspen_realized_df
aspen_expected_df

# Aspen regression coefficient evidence
coef_evidence %>%
  filter(parameter %in% aspen_effect_names)

# Aspen regression effects on the natural scale
aspen_effect_summary

################################################################################
################################################################################
################################################################################
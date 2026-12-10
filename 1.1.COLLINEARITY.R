### Integrated Community Model (ICM)
### Predictor collinearity diagnostics
### Last updated: October 5, 2026

################################################################################
#########------------------- Load packages ---------------------################
################################################################################

library(tidyverse)
library(coda)
library(car)

################################################################################
#########-------------------- Load results ---------------------################
################################################################################

load("data/outputs/ICM_output_2026-10-02.RData")

################################################################################
#########-------------------- Settings -------------------------################
################################################################################

# correlation threshold used to flag potentially problematic pairs
cor_threshold <- 0.70

# VIF thresholds are somewhat subjective:
# VIF < 5    = generally little concern
# VIF 5-10   = potentially problematic
# VIF > 10   = strong collinearity concern


################################################################################
#########------------- Extract posterior means ----------------################
################################################################################

# Convert MCMC output to one matrix.
#
# CHANGE "samples" BELOW ONLY IF YOUR SAVED MCMC OBJECT HAS A DIFFERENT NAME.
#
# Examples might be:
#   samples
#   mcmc_samples
#   nimble_output
#   samples_combined

mcmc_mat <- as.matrix(icm_samples)


# helper to extract posterior mean for a time-varying parameter
posterior_mean_ts <- function(param, mcmc_mat) {
  
  cols <- grep(
    paste0("^", param, "\\["),
    colnames(mcmc_mat),
    value = TRUE
  )
  
  # order columns numerically by index
  idx <- as.numeric(
    stringr::str_extract(cols, "(?<=\\[)\\d+(?=\\])")
  )
  
  cols <- cols[order(idx)]
  
  colMeans(mcmc_mat[, cols, drop = FALSE])
}


# latent abundances used in survival regressions
wolf_N <- posterior_mean_ts("wolf_N_tot", mcmc_mat)
elk_N <- posterior_mean_ts("elk_N_female", mcmc_mat)
griz_N <- posterior_mean_ts("griz_N", mcmc_mat)
cougar_N <- posterior_mean_ts("cougar_N", mcmc_mat)
bison_N <- posterior_mean_ts("bison_N", mcmc_mat)


################################################################################
#########------------- Standardize abundances -----------------################
################################################################################

# use the same basic standardization used in the ICM
zscore <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

wolf_N_std <- zscore(wolf_N)
elk_N_std <- zscore(elk_N)
griz_N_std <- zscore(griz_N)
cougar_N_std <- zscore(cougar_N)
bison_N_std <- zscore(bison_N)

################################################################################
#########------------- Define regression years ----------------################
################################################################################

# number of years represented in the posterior abundance estimates
n_years <- length(wolf_N)

# ICM begins in 1995
community_years <- 1995:(1995 + n_years - 1)

# regressions begin in 2002
regression_start_year <- 2002

regression_start_idx <- which(community_years == regression_start_year)

# indices for response years and lagged predictors
reg_idx <- regression_start_idx:n_years
lag_idx <- reg_idx - 1

# check
community_years[reg_idx]

################################################################################
#########------------ Build predictor dataframe ---------------################
################################################################################

predictors <- tibble(
  
  year = community_years[reg_idx],
  
  # latent abundance predictors
  wolf_N = wolf_N_std[lag_idx],
  elk_N = elk_N_std[lag_idx],
  griz_N = griz_N_std[lag_idx],
  cougar_N = cougar_N_std[lag_idx],
  bison_N = bison_N_std[lag_idx],
  
  # observed environmental / anthropogenic predictors
  winter_severity = icm_data$winterSeverity[reg_idx],
  annual_npp = icm_data$annualNpp_std[lag_idx],
  browndown = icm_data$browndown_std[lag_idx],
  pdsi = icm_data$pdsi_std[lag_idx],
  harvest = icm_data$elk_harvest_std[reg_idx]
)


################################################################################
#########---------------- Helper functions ---------------------################
################################################################################

check_collinearity <- function(dat,
                               predictors,
                               cor_threshold = 0.70,
                               model_name = "") {
  
  x <- dat %>%
    select(all_of(predictors)) %>%
    drop_na()
  
  cat("\n")
  cat("====================================================================\n")
  cat(model_name, "\n")
  cat("====================================================================\n")
  cat("Complete years:", nrow(x), "\n\n")
  
  
  # --------------------------------------------------------------------------
  # Pairwise correlations
  # --------------------------------------------------------------------------
  
  cor_mat <- cor(x)
  
  cat("PAIRWISE CORRELATIONS\n")
  print(round(cor_mat, 2))
  
  
  # flag correlations above threshold
  cor_pairs <- as.data.frame(as.table(cor_mat)) %>%
    rename(
      predictor_1 = Var1,
      predictor_2 = Var2,
      correlation = Freq
    ) %>%
    filter(
      predictor_1 != predictor_2,
      abs(correlation) >= cor_threshold
    ) %>%
    mutate(
      pair = map2_chr(
        as.character(predictor_1),
        as.character(predictor_2),
        ~ paste(sort(c(.x, .y)), collapse = " : ")
      )
    ) %>%
    distinct(pair, .keep_all = TRUE) %>%
    arrange(desc(abs(correlation))) %>%
    select(-pair)
  
  cat("\n")
  cat("CORRELATIONS WITH |r| >=", cor_threshold, "\n")
  
  if (nrow(cor_pairs) == 0) {
    cat("None\n")
  } else {
    print(cor_pairs)
  }
  
  
  # --------------------------------------------------------------------------
  # Variance inflation factors
  #
  # VIF does not depend on the biological response variable. We can create
  # an arbitrary response solely to construct the design matrix.
  # --------------------------------------------------------------------------
  
  vif_dat <- x %>%
    mutate(dummy_response = rnorm(n()))
  
  vif_formula <- reformulate(
    predictors,
    response = "dummy_response"
  )
  
  vif_model <- lm(vif_formula, data = vif_dat)
  
  vif_vals <- car::vif(vif_model)
  
  vif_table <- tibble(
    predictor = names(vif_vals),
    VIF = as.numeric(vif_vals)
  ) %>%
    arrange(desc(VIF))
  
  cat("\n")
  cat("VARIANCE INFLATION FACTORS\n")
  print(vif_table)
  
  
  # --------------------------------------------------------------------------
  # Condition number
  # --------------------------------------------------------------------------
  
  X <- model.matrix(
    reformulate(predictors),
    data = x
  )
  
  # remove intercept
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  
  condition_number <- kappa(scale(X))
  
  cat("\n")
  cat("CONDITION NUMBER:", round(condition_number, 2), "\n")
  
  
  # --------------------------------------------------------------------------
  # Return results
  # --------------------------------------------------------------------------
  
  invisible(
    list(
      data = x,
      correlation_matrix = cor_mat,
      flagged_correlations = cor_pairs,
      vif = vif_table,
      condition_number = condition_number
    )
  )
}


################################################################################
#########---------------- Elk calf survival --------------------################
################################################################################

calf_predictors <- c(
  "wolf_N",
  "winter_severity",
  "griz_N",
  "cougar_N",
  "elk_N"
)

collinearity_calf <- check_collinearity(
  dat = predictors,
  predictors = calf_predictors,
  cor_threshold = cor_threshold,
  model_name = "ELK CALF SURVIVAL"
)


################################################################################
#########------------- Elk young adult survival ----------------###############
################################################################################

ya_predictors <- c(
  "wolf_N",
  "winter_severity",
  "cougar_N",
  "elk_N",
  "annual_npp",
  "browndown",
  "pdsi",
  "harvest"
)

collinearity_ya <- check_collinearity(
  dat = predictors,
  predictors = ya_predictors,
  cor_threshold = cor_threshold,
  model_name = "ELK YOUNG-ADULT SURVIVAL"
)


################################################################################
#########-------------- Elk old adult survival -----------------###############
################################################################################

oa_predictors <- c(
  "wolf_N",
  "winter_severity",
  "cougar_N",
  "elk_N",
  "annual_npp",
  "browndown",
  "pdsi",
  "harvest"
)

collinearity_oa <- check_collinearity(
  dat = predictors,
  predictors = oa_predictors,
  cor_threshold = cor_threshold,
  model_name = "ELK OLD-ADULT SURVIVAL"
)


################################################################################
#########---------------- Wolf pup survival --------------------################
################################################################################

wolf_pup_predictors <- c(
  "elk_N",
  "bison_N",
  "wolf_N"
)

collinearity_wolf_pup <- check_collinearity(
  dat = predictors,
  predictors = wolf_pup_predictors,
  cor_threshold = cor_threshold,
  model_name = "WOLF PUP SURVIVAL"
)


################################################################################
#########--------------- Wolf adult survival -------------------################
################################################################################

wolf_adult_predictors <- c(
  "elk_N",
  "bison_N",
  "wolf_N"
)

collinearity_wolf_adult <- check_collinearity(
  dat = predictors,
  predictors = wolf_adult_predictors,
  cor_threshold = cor_threshold,
  model_name = "WOLF ADULT SURVIVAL"
)


################################################################################
#########------------ Overall correlation matrix ---------------################
################################################################################

# Optional: useful just for seeing relationships among ALL predictors,
# even when they are not used together in the same regression.

overall_cor <- predictors %>%
  select(-year) %>%
  cor(use = "pairwise.complete.obs")

round(overall_cor, 2)

corrplot::corrplot(
  overall_cor,
  method = "color",
  type = "upper",
  order = "hclust",
  addCoef.col = "black",
  tl.col = "black",
  tl.srt = 45,
  diag = FALSE
)

#
##
###
####
library(tidyverse)

adult_predictors <- predictors %>%
  select(
    wolf_N,
    winter_severity,
    cougar_N,
    elk_N,
    annual_npp,
    browndown,
    pdsi,
    harvest
  )

# all unique X-Y combinations
predictor_pairs <- combn(
  names(adult_predictors),
  2,
  simplify = FALSE
)

pair_dat <- map_dfr(
  predictor_pairs,
  function(x) {
    
    tibble(
      x_var = x[1],
      y_var = x[2],
      x = adult_predictors[[x[1]]],
      y = adult_predictors[[x[2]]]
    )
    
  }
)

ggplot(pair_dat, aes(x = x, y = y)) +
  geom_point(size = 2.5) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    linewidth = 0.8
  ) +
  facet_wrap(
    vars(x_var, y_var),
    scales = "free",
    labeller = label_both
  ) +
  theme_bw() +
  labs(
    x = NULL,
    y = NULL
  )
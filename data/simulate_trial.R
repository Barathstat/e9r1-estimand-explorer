library(dplyr)
library(tidyr)
library(MASS)

simulate_clinical_trial <- function(
    n_per_arm = 150,
    visits = c("Baseline", "Week 4", "Week 8", "Week 12", "Week 16", "Week 24"),
    mean_diff_true = -4.5,
    dropout_prob_trt = 0.18,
    dropout_prob_ctrl = 0.12,
    rescue_prob_trt = 0.08,
    rescue_prob_ctrl = 0.22,
    seed = 2026
) {
  set.seed(seed)
  n_total <- n_per_arm * 2
  
  # 1. Subject Demographics
  subjects <- tibble(
    USUBJID = sprintf("SUBJ-%04d", seq_len(n_total)),
    ARM = rep(c("Placebo", "Active Drug"), each = n_per_arm),
    BASE = rnorm(n_total, mean = 25, sd = 5)
  )
  
  n_visits <- length(visits)
  
  # 2. Repeated measures correlation (AR-1 covariance structure)
  rho <- 0.6
  corr_mat <- rho^abs(outer(seq_len(n_visits), seq_len(n_visits), "-"))
  sigma_diag <- diag(rep(4.0, n_visits))
  vcov_mat <- sigma_diag %*% corr_mat %*% sigma_diag
  
  # Trajectories over time
  placebo_trajectory <- c(0, -1.0, -1.8, -2.5, -3.0, -3.2)
  active_trajectory  <- placebo_trajectory + c(0, -1.0, -2.0, -3.2, -4.0, mean_diff_true)
  
  records <- vector("list", n_total)
  
  for (i in seq_len(n_total)) {
    arm_i <- subjects$ARM[i]
    base_val <- subjects$BASE[i]
    base_traj <- if (arm_i == "Placebo") placebo_trajectory else active_trajectory
    
    # Generate continuous multivariate normal observations
    errors <- mvrnorm(n = 1, mu = rep(0, n_visits), Sigma = vcov_mat)
    eval_vals <- base_val + base_traj + errors
    
    # Intercurrent Event 1: Adverse Event leading to discontinuation
    has_ae <- runif(1) < (if (arm_i == "Active Drug") dropout_prob_trt else dropout_prob_ctrl)
    ae_visit <- if (has_ae) sample(3:n_visits, 1) else NA_integer_
    
    # Intercurrent Event 2: Rescue medication intake
    has_rescue <- runif(1) < (if (arm_i == "Active Drug") rescue_prob_trt else rescue_prob_ctrl)
    rescue_visit <- if (has_rescue) sample(3:n_visits, 1) else NA_integer_
    
    sub_df <- tibble(
      USUBJID = subjects$USUBJID[i],
      ARM = arm_i,
      BASE = base_val,
      AVISIT = visits,
      AVISITN = seq_along(visits) - 1,
      AVAL = eval_vals,
      ICE_AE_VISIT = ae_visit,
      ICE_RESCUE_VISIT = rescue_visit
    ) %>%
      mutate(
        ICE_AE = !is.na(ICE_AE_VISIT) & (AVISITN >= (ICE_AE_VISIT - 1)),
        ICE_RESCUE = !is.na(ICE_RESCUE_VISIT) & (AVISITN >= (ICE_RESCUE_VISIT - 1)),
        # Post-ICE drift (drug discontinuation causes score rebound)
        AVAL = if_else(ICE_AE, AVAL + rnorm(n(), mean = 2.5, sd = 1.0), AVAL),
        # Post-rescue drift (symptom relief under rescue medicine)
        AVAL = if_else(ICE_RESCUE & !ICE_AE, AVAL - rnorm(n(), mean = 2.0, sd = 0.8), AVAL),
        CHG = AVAL - BASE
      )
    
    records[[i]] <- sub_df
  }
  
  bind_rows(records)
}

# Run generation and save to data directory
trial_data <- simulate_clinical_trial()
saveRDS(trial_data, file = "data/trial_data.rds")
cat("Data generated and saved successfully to data/trial_data.rds\n")

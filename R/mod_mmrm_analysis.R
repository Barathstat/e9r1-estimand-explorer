# R/mod_mmrm_analysis.R
library(dplyr)
library(mmrm)
library(emmeans)

fit_estimand_model <- function(data, strategy = c("treatment_policy", "while_on_treatment"), conf_level = 0.95) {
  strategy <- match.arg(strategy)
  
  # 1. Exclude Baseline (modeled as BASE covariate)
  analysis_data <- data %>%
    filter(AVISITN > 0) %>%
    mutate(AVISIT_F = factor(AVISITN))
  
  # 2. Apply ICH E9(R1) strategy
  if (strategy == "while_on_treatment") {
    analysis_data <- analysis_data %>%
      filter(!ICE_AE & !ICE_RESCUE)
  }
  
  # 3. Fit MMRM
  fit <- mmrm(
    formula = CHG ~ BASE + ARM * AVISIT_F + us(AVISIT_F | USUBJID),
    data = analysis_data
  )
  
  # 4. Visit-by-visit LS Means with dynamic confidence interval
  emm_visits <- emmeans(fit, ~ ARM | AVISIT_F)
  lsmeans_df <- as.data.frame(summary(emm_visits, infer = c(TRUE, FALSE), level = conf_level))
  
  # 5. Treatment Contrast (Active Drug - Placebo) at Week 24 (AVISIT_F == "5")
  emm_contrasts <- emmeans(fit, pairwise ~ ARM | AVISIT_F)
  contrast_df <- as.data.frame(summary(emm_contrasts$contrasts, infer = c(TRUE, TRUE), level = conf_level))
  contrast_summary <- contrast_df[contrast_df$AVISIT_F == "5", ]
  
  list(
    strategy = strategy,
    model = fit,
    data_used = analysis_data,
    lsmeans_all = lsmeans_df,
    contrast_week24 = contrast_summary,
    conf_level = conf_level
  )
}
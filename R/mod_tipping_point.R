# R/mod_tipping_point.R
library(dplyr)
library(mmrm)
library(emmeans)

run_tipping_point <- function(data, delta_range = seq(0, 5, by = 0.5)) {
  # Baseline visit excluded
  base_df <- data %>% filter(AVISITN > 0) %>% mutate(AVISIT_F = factor(AVISITN))
  
  results <- list()
  
  for (d in delta_range) {
    # Apply delta penalty: penalize active arm patients who discontinued due to AE
    # A positive delta worsens their outcome (increases score change)
    shifted_df <- base_df %>%
      mutate(
        CHG_shifted = if_else(ARM == "Active Drug" & ICE_AE, CHG + d, CHG)
      )
    
    fit <- tryCatch({
      mmrm(
        formula = CHG_shifted ~ BASE + ARM * AVISIT_F + us(AVISIT_F | USUBJID),
        data = shifted_df
      )
    }, error = function(e) NULL)
    
    if (!is.null(fit)) {
      emm <- emmeans(fit, pairwise ~ ARM | AVISIT_F)
      contrast_df <- as.data.frame(summary(emm$contrasts, infer = c(TRUE, TRUE)))
      w24 <- contrast_df[contrast_df$AVISIT_F == "5", ]
      
      results[[length(results) + 1]] <- tibble(
        delta = d,
        estimate = w24$estimate,
        lower_cl = w24$lower.CL,
        upper_cl = w24$upper.CL,
        p_value = w24$p.value,
        significant = w24$p.value < 0.05
      )
    }
  }
  
  bind_rows(results)
}
library(readxl)
library(survminer)
library(survival)
library(tidyverse)
library(ggthemes)
library(lubridate)
library(broom)

#load TCI data and add
data_TCI <- read_excel("Datasets/data_TCI.xlsx", 
                       col_types = c("numeric", "text")) %>% mutate(TCI = if_else(TCI == "Low", 0, 1))

#load data
dat_com_id <- dat_long_com %>% 
  group_by(patientnr) %>%
  slice_max(ntprobnp, with_ties = F) %>%
  ungroup() %>%
  distinct(patientnr, .keep_all = T) %>%
  mutate(
         diagn = factor(diagn, levels = c("AML/MDS", "ALL", "Lymphoma", "Other")), 
         cond = factor(cond, levels = c("Bu/Flu/postCy based", "Cy/Flu/TBI1x2/postCy", "Flu/TBI/postCy based")),
         egfr = factor(if_else(egfr >=90, 1, if_else(egfr >= 60, 2, 3))),
         hla_comp = factor(hla_comp, levels = c("12/12", "11/12", "10/12", "9/12"))
         )

# Univariate testing, create a list
name_cox <- names(dat_com_id)[c(5:8, 11:13, 15:19, 20:23, 30)]
dat_uni <- list()

# Loop through the names to perform Cox regression and extract the necessary statistics
for (i in 1:length(name_cox)) {
  fmla <- as.formula(paste("Surv(tte, events) ~ ", name_cox[i]))
  
  # Fit the Cox model
  cox_model <- coxph(fmla, dat_com_id)
  
  # Extract summary statistics from the model
  summary_cox <- summary(cox_model)
  
  # Hazard ratio (exp(coef)) and its 95% CI
  hr <- exp(coef(cox_model))
  hr_ci <- exp(confint(cox_model))
  
  # P-value for the overall test
  pvalue <- summary_cox$logtest[3]
  
  # If the variable has multiple levels, we need to loop over levels to create a table for each level's HR and CI
  if (length(hr) > 1) {
    result_df <- data.frame(
      variable = rep(name_cox[i], length(hr)),
      hazard_ratio = round(hr, 2),
      lower_ci = round(hr_ci[, 1], 2),
      upper_ci = round(hr_ci[, 2], 2),
      pvalue = rep(pvalue, length(hr))
    )
  } else {
    # For single-level variables, just create one row
    result_df <- data.frame(
      variable = name_cox[i],
      hazard_ratio = round(hr, 2),
      lower_ci = round(hr_ci[1], 2),
      upper_ci = round(hr_ci[2], 2),
      pvalue = round(pvalue, 3)
    )
  }
  
  # Add results to the list
  dat_uni[[i]] <- result_df
}

# Combine the list of results into a single data frame
df_dat_uni <- bind_rows(dat_uni) %>%
  mutate(
    pvalue = ifelse(pvalue < 0.10, paste0(round(pvalue, 3), "*"), round(pvalue, 3))
  )

# Print the data frame with hazard ratios and significance
df_dat_uni

#KM estimate
ggsurvplot(survfit(Surv(tte, events) ~ 1, data = dat_com_id), 
           risk.table = T,
           pval = T,
           cumevents = T,
           xlab = "Time (days)",
           ylab = "Cumulative incidence",
           fun = function(Surv) 1-Surv,
           break.x.by = 20,
           xlim = c(0,180))

(cox_model <- coxph(Surv(tte, events) ~ b_ntprobnp + cmv_pos + type + hfm, dat_com_id))

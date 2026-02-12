
.libPaths("/home/feh370/R-4.3.1/library")
# Load libraries
library(ggplot2)
library(dplyr)
library(here)
library(grid)
evaluation_yrs <- 2

results_subdir <- "BCD_NTZ_1207"
file_key="imputed_rrms_2012_2020"#"imputed_rrms_2012_2020_noRTX"#
date = "0111" #"1111"
#load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_summary_",date,".RData")))
imputed_rrms_res <- res_file
file_key="rrms_2012_2020"#"rrms_2012_2020_noRTX"#
#load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_summary_",date,".RData")))
rrms_res <- res_file

# Define the data
data <- data.frame(
  Method = c("A", "A", "A","B","B","B","C", "C", "C"),
  Group = c("ATE", "Natalizumab", "Ocrelizumab", "ATE", "Natalizumab", "Ocrelizumab", "ATE", "Natalizumab", "Ocrelizumab"),
  Estimate = c(
    imputed_rrms_res$ATE, 
    imputed_rrms_res$ATE_control, 
    imputed_rrms_res$ATE_treat, 
    rrms_res$ATE,
    rrms_res$ATE_control, 
    rrms_res$ATE_treat, 
    imputed_rrms_res$SS_ATE, 
    imputed_rrms_res$SS_ATE_control, 
    imputed_rrms_res$SS_ATE_treat
  ),
  Lower = c(
    imputed_rrms_res$EMP_LOWER, 
    imputed_rrms_res$EMP_LOWER_control, 
    imputed_rrms_res$EMP_LOWER_treat, 
    rrms_res$EMP_LOWER,
    rrms_res$EMP_LOWER_control, 
    rrms_res$EMP_LOWER_treat, 
    imputed_rrms_res$EMP_SS_LOWER, 
    imputed_rrms_res$EMP_SS_LOWER_control, 
    imputed_rrms_res$EMP_SS_LOWER_treat
  ),
  Upper = c(
    imputed_rrms_res$EMP_UPPER, 
    imputed_rrms_res$EMP_UPPER_control, 
    imputed_rrms_res$EMP_UPPER_treat, 
    rrms_res$EMP_UPPER,
    rrms_res$EMP_UPPER_control, 
    rrms_res$EMP_UPPER_treat, 
    imputed_rrms_res$EMP_SS_UPPER, 
    imputed_rrms_res$EMP_SS_UPPER_control, 
    imputed_rrms_res$EMP_SS_UPPER_treat
  ),
  N = c(
    imputed_rrms_res$N_control + imputed_rrms_res$N_treat, 
    imputed_rrms_res$N_control, 
    imputed_rrms_res$N_treat, 
    rrms_res$N_control + rrms_res$N_treat, 
    rrms_res$N_control, 
    rrms_res$N_treat, 
    imputed_rrms_res$SS_N_control + imputed_rrms_res$SS_N_treat, 
    imputed_rrms_res$SS_N_control, 
    imputed_rrms_res$SS_N_treat
  )
)


# Create a plot
ggplot(data, aes(x = Method, y = Estimate, color = Group)) +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(ymin = Lower, ymax = Upper), position = position_dodge(width = 0.5), width = 0.2) +
  scale_color_manual(values = c("ATE" = "black", "Natalizumab" = "blue", "Ocrelizumab" = "red")) +
  facet_wrap(~ Method, scales = "free_x", nrow = 1) +
  labs(
    title = "Treatment Effects Comparison: Natalizumab vs Ocrelizumab",
    x = "Method (A: Supervised, B: Semi-Supervised w True Subtype, C: Semi-Supervised w Imputed Subtype)",
    y = "Proportion of moderate to severe disability (with 95% CI)",
    color = "Group"
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    strip.text = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
  )

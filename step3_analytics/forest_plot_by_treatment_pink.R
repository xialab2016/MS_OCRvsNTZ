.libPaths("/home/feh370/R-4.3.1/library")
library(ggplot2)
library(dplyr)
library(here)

results_subdir <- "BCD_NTZ_0525"
evaluation_yrs <- 2

#===================================================== BCD vs NTZ

file_key="imputed_rrms_2012_2020_noRTX"
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_summary",".RData")))
imputed_rrms_res_noRTX <- res_file
file_key="rrms_2012_2020_noRTX"#"rrms_2012_2020_noRTX"
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_summary",".RData")))
rrms_res_noRTX <- res_file


# Example data: each row represents a point estimate (rate) and its lower/upper bounds
df <- data.frame(
  method = c("EHR patient w Imputed EDSS","EHR patient w Imputed EDSS","EHR patient w Imputed EDSS",
             "Registry w Imputed EDSS","Registry w Imputed EDSS","Registry w Imputed EDSS",
             "Registry w Observed EDSS","Registry w Observed EDSS","Registry w Observed EDSS"),
  arms   = c("NTZ","OCR","Treatment Difference",
             "NTZ","OCR","Treatment Difference",
             "NTZ","OCR","Treatment Difference"),
  rate   = c( imputed_rrms_res_noRTX$SS_ATE_control,  imputed_rrms_res_noRTX$SS_ATE_treat,  imputed_rrms_res_noRTX$SS_ATE,
              rrms_res_noRTX$SS_ATE_control,  rrms_res_noRTX$SS_ATE_treat,  rrms_res_noRTX$SS_ATE,
              imputed_rrms_res_noRTX$ATE_control,  imputed_rrms_res_noRTX$ATE_treat,  imputed_rrms_res_noRTX$ATE),  # point estimates
  lower  = c( imputed_rrms_res_noRTX$NORMAL_SS_LOWER_control,  imputed_rrms_res_noRTX$NORMAL_SS_LOWER_treat, imputed_rrms_res_noRTX$NORMAL_SS_LOWER,
              rrms_res_noRTX$NORMAL_SS_LOWER_control,  rrms_res_noRTX$NORMAL_SS_LOWER_treat, rrms_res_noRTX$NORMAL_SS_LOWER,
              imputed_rrms_res_noRTX$NORMAL_LOWER_control,  imputed_rrms_res_noRTX$NORMAL_LOWER_treat, imputed_rrms_res_noRTX$NORMAL_LOWER),  # lower bounds
  upper  = c( imputed_rrms_res_noRTX$NORMAL_SS_UPPER_control,  imputed_rrms_res_noRTX$NORMAL_SS_UPPER_treat,  imputed_rrms_res_noRTX$NORMAL_SS_UPPER,
              rrms_res_noRTX$NORMAL_SS_UPPER_control,  rrms_res_noRTX$NORMAL_SS_UPPER_treat,  rrms_res_noRTX$NORMAL_SS_UPPER,
              imputed_rrms_res_noRTX$NORMAL_UPPER_control,  imputed_rrms_res_noRTX$NORMAL_UPPER_treat,  imputed_rrms_res_noRTX$NORMAL_UPPER)   # upper bounds
)

df <- df %>%
  mutate(
    arms = recode(arms, "BCD" = "OCR"),  # unify labels if needed
    method = recode(method,
                    "EHR patient w Imputed EDSS"      = "Imputed RRMS cohort\n(Imputed EDSS)",
                    "Registry w Imputed EDSS"         = "Observed RRMS cohort\n(Imputed EDSS)",
                    "Registry w Observed EDSS"        = "Observed RRMS cohort\n(Observed EDSS)"),
    arms = factor(arms, levels = c("OCR", "NTZ", "Treatment Difference"))
  )

shape_vals <- c("OCR" = 1, "NTZ" = 2, "Treatment Difference" = 5)
custom_colors <- c("OCR" = "skyblue3", "NTZ" = "deeppink", "Treatment Difference" = "black")

p1 <- ggplot(df, aes(x = arms, y = rate, shape = arms, color = arms)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_point(size = 3, stroke = 1.1, fill = "white") +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, linewidth = 0.7) +
  facet_wrap(~method, strip.position = "top") +
  scale_shape_manual(values = shape_vals) +
  scale_color_manual(values = custom_colors) +
  theme_classic() +
  theme(
    strip.background = element_rect(fill = "gray90", color = NA),
    strip.text = element_text(face = "bold"),
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  ) +
  labs(y = "Likelihood of Moderate/Severe Disability in 2 years", color = "Treatment", shape = "Treatment")

#===================================================== BCD vs NTZ

file_key="imputed_rrms_2012_2020_wRTX"
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_summary",".RData")))
imputed_rrms_res_wRTX <- res_file
file_key="rrms_2012_2020_wRTX"
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_summary",".RData")))
rrms_res_wRTX <- res_file

df <- data.frame(
  method = c("EHR patient w Imputed EDSS","EHR patient w Imputed EDSS","EHR patient w Imputed EDSS",
             "Registry w Imputed EDSS","Registry w Imputed EDSS","Registry w Imputed EDSS",
             "Registry w Observed EDSS","Registry w Observed EDSS","Registry w Observed EDSS"),
  arms   = c("NTZ","BCD","Treatment Difference",
             "NTZ","BCD","Treatment Difference",
             "NTZ","BCD","Treatment Difference"),
  rate   = c( imputed_rrms_res_wRTX$SS_ATE_control,  imputed_rrms_res_wRTX$SS_ATE_treat,  imputed_rrms_res_wRTX$SS_ATE,
              rrms_res_wRTX$SS_ATE_control,  rrms_res_wRTX$SS_ATE_treat,  rrms_res_wRTX$SS_ATE,
              imputed_rrms_res_wRTX$ATE_control,  imputed_rrms_res_wRTX$ATE_treat,  imputed_rrms_res_wRTX$ATE),  # point estimates
  lower  = c( imputed_rrms_res_wRTX$NORMAL_SS_LOWER_control,  imputed_rrms_res_wRTX$NORMAL_SS_LOWER_treat, imputed_rrms_res_wRTX$NORMAL_SS_LOWER,
              rrms_res_wRTX$NORMAL_SS_LOWER_control,  rrms_res_wRTX$NORMAL_SS_LOWER_treat, rrms_res_wRTX$NORMAL_SS_LOWER,
              imputed_rrms_res_wRTX$NORMAL_LOWER_control,  imputed_rrms_res_wRTX$NORMAL_LOWER_treat, imputed_rrms_res_wRTX$NORMAL_LOWER),  # lower bounds
  upper  = c( imputed_rrms_res_wRTX$NORMAL_SS_UPPER_control,  imputed_rrms_res_wRTX$NORMAL_SS_UPPER_treat,  imputed_rrms_res_wRTX$NORMAL_SS_UPPER,
              rrms_res_wRTX$NORMAL_SS_UPPER_control,  rrms_res_wRTX$NORMAL_SS_UPPER_treat,  rrms_res_wRTX$NORMAL_SS_UPPER,
              imputed_rrms_res_wRTX$NORMAL_UPPER_control,  imputed_rrms_res_wRTX$NORMAL_UPPER_treat,  imputed_rrms_res_wRTX$NORMAL_UPPER)   # upper bounds
)

df <- df %>%
  mutate(
    arms = recode(arms, "BCD" = "BCD"),  # unify labels if needed
    method = recode(method,
                    "EHR patient w Imputed EDSS"      = "Imputed RRMS cohort\n(Imputed EDSS)",
                    "Registry w Imputed EDSS"         = "Observed RRMS cohort\n(Imputed EDSS)",
                    "Registry w Observed EDSS"        = "Observed RRMS cohort\n(Observed EDSS)"),
    arms = factor(arms, levels = c("BCD", "NTZ", "Treatment Difference"))
  )

shape_vals <- c("BCD" = 1, "NTZ" = 2, "Treatment Difference" = 5)
custom_colors <- c("BCD" = "skyblue3", "NTZ" = "deeppink", "Treatment Difference" = "black")

p2 <- ggplot(df, aes(x = arms, y = rate, shape = arms, color = arms)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_point(size = 3, stroke = 1.1, fill = "white") +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, linewidth = 0.7) +
  facet_wrap(~method, strip.position = "top") +
  scale_shape_manual(values = shape_vals) +
  scale_color_manual(values = custom_colors) +
  theme_classic() +
  theme(
    strip.background = element_rect(fill = "gray90", color = NA),
    strip.text = element_text(face = "bold"),
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  ) +
  labs(y = "Likelihood of Moderate/Severe Disability in 2 years", color = "Treatment", shape = "Treatment")


ggsave(
  filename = "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/ATE/noRTX.png",
  plot     = p1,
  width    = 6,
  height   = 6,
  units    = "in",
  dpi      = 300,
  bg       = "white"
)

ggsave(
  filename = "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/ATE/RTX.png",
  plot     = p2,
  width    = 6,
  height   = 6,
  units    = "in",
  dpi      = 300,
  bg       = "white"
)

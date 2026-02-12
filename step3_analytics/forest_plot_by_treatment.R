.libPaths("/home/feh370/R-4.3.1/library")
library(ggplot2)

results_subdir <- "BCD_NTZ_0525"
file_key="imputed_rrms_2012_2020_noRTX"
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_summary",".RData")))
imputed_rrms_res_noRTX <- res_file
file_key="rrms_2012_2020_noRTX"#"rrms_2012_2020_noRTX"
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_summary",".RData")))
rrms_res_noRTX <- res_file
file_key="imputed_rrms_2012_2020_wRTX"
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_summary",".RData")))
imputed_rrms_res_wRTX <- res_file
file_key="rrms_2012_2020_wRTX"
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_summary",".RData")))
rrms_res_wRTX <- res_file

file_key="imputed_rrms_2012_2020_wRTX"
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_all_allRTX.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_summary_allRTX",".RData")))
imputed_rrms_res_wRTX_allRTX <- res_file
file_key="rrms_2012_2020_wRTX"
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_all_allRTX.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_summary_allRTX",".RData")))
rrms_res_wRTX_allRTX <- res_file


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

# Custom color mapping (red for MOA, teal for TNFi, black for Overall)

custom_colors <- c(
  "BCD" = "#00A8B5",
  "OCR" = "#00A8B5",
  "NTZ" = "#E84A5F",
  "Treatment Difference" = "black"
)

df <- df %>%
  mutate(
    method = recode(method,
                    "EHR patient w Imputed EDSS"      = "Imputed RRMS cohort\n(Imputed EDSS)",
                    "Registry w Imputed EDSS"         = "Observed RRMS cohort\n(Imputed EDSS)",
                    "Registry w Observed EDSS"        = "Observed RRMS cohort\n(Observed EDSS)"),
    arms = factor(arms, levels = c("OCR", "NTZ", "Treatment Difference"))  # Order for legend
  )

# Plot
ggplot(df, aes(x = method, y = rate, color = arms)) +
  geom_point(position = position_dodge(width = 0.6), size = 3) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    position = position_dodge(width = 0.6),
    width = 0.15, size = 1.2
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = 0.8) +
  scale_color_manual(values = custom_colors) +
  labs(
    title = "Population: OCR and NTZ Patients",  # or "NTZ and OCR Patients" depending on plot
    x = "Method",
    y = "Rate of Moderate/High Disability",
    color = "Treatment"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    axis.title = element_text(size = 14),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 12),
    panel.grid.major.y = element_line(color = "grey90"),
    panel.grid.major.x = element_blank(),
    legend.position = "right"
  )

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

# Custom color mapping (red for MOA, teal for TNFi, black for Overall)

df <- df %>%
  mutate(
    method = recode(method,
                    "EHR patient w Imputed EDSS"      = "Imputed RRMS cohort\n(Imputed EDSS)",
                    "Registry w Imputed EDSS"         = "Observed RRMS cohort\n(Imputed EDSS)",
                    "Registry w Observed EDSS"        = "Observed RRMS cohort\n(Observed EDSS)"),
    arms = factor(arms, levels = c("BCD", "NTZ", "Treatment Difference"))  # Order for legend
  )

# Plot
ggplot(df, aes(x = method, y = rate, color = arms)) +
  geom_point(position = position_dodge(width = 0.6), size = 3) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    position = position_dodge(width = 0.6),
    width = 0.15, size = 1.2
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = 0.8) +
  scale_color_manual(values = custom_colors) +
  labs(
    title = "Population: BCD and NTZ Patients",  # or "NTZ and OCR Patients" depending on plot
    x = "Method",
    y = "Rate of Moderate/High Disability",
    color = "Treatment"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    axis.title = element_text(size = 14),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 12),
    panel.grid.major.y = element_line(color = "grey90"),
    panel.grid.major.x = element_blank(),
    legend.position = "right"
  )

# # Save with narrower width
# ggsave("narrower_plot.png", width = 6, height = 5, dpi = 300)


df <- data.frame(
  method = c("EHR patient w Imputed EDSS","EHR patient w Imputed EDSS","EHR patient w Imputed EDSS",
             "Registry w Imputed EDSS","Registry w Imputed EDSS","Registry w Imputed EDSS",
             "Registry w Observed EDSS","Registry w Observed EDSS","Registry w Observed EDSS"),
  arms   = c("NTZ","BCD","Treatment Difference",
             "NTZ","BCD","Treatment Difference",
             "NTZ","BCD","Treatment Difference"),
  rate   = c( imputed_rrms_res_wRTX_allRTX$SS_ATE_control,  imputed_rrms_res_wRTX_allRTX$SS_ATE_treat,  imputed_rrms_res_wRTX_allRTX$SS_ATE,
              rrms_res_wRTX_allRTX$SS_ATE_control,  rrms_res_wRTX_allRTX$SS_ATE_treat,  rrms_res_wRTX_allRTX$SS_ATE,
              imputed_rrms_res_wRTX_allRTX$ATE_control,  imputed_rrms_res_wRTX_allRTX$ATE_treat,  imputed_rrms_res_wRTX_allRTX$ATE),  # point estimates
  lower  = c( imputed_rrms_res_wRTX_allRTX$NORMAL_SS_LOWER_control,  imputed_rrms_res_wRTX_allRTX$NORMAL_SS_LOWER_treat, imputed_rrms_res_wRTX_allRTX$NORMAL_SS_LOWER,
              rrms_res_wRTX_allRTX$NORMAL_SS_LOWER_control,  rrms_res_wRTX_allRTX$NORMAL_SS_LOWER_treat, rrms_res_wRTX_allRTX$NORMAL_SS_LOWER,
              imputed_rrms_res_wRTX_allRTX$NORMAL_LOWER_control,  imputed_rrms_res_wRTX_allRTX$NORMAL_LOWER_treat, imputed_rrms_res_wRTX_allRTX$NORMAL_LOWER),  # lower bounds
  upper  = c( imputed_rrms_res_wRTX_allRTX$NORMAL_SS_UPPER_control,  imputed_rrms_res_wRTX_allRTX$NORMAL_SS_UPPER_treat,  imputed_rrms_res_wRTX_allRTX$NORMAL_SS_UPPER,
              rrms_res_wRTX_allRTX$NORMAL_SS_UPPER_control,  rrms_res_wRTX_allRTX$NORMAL_SS_UPPER_treat,  rrms_res_wRTX_allRTX$NORMAL_SS_UPPER,
              imputed_rrms_res_wRTX_allRTX$NORMAL_UPPER_control,  imputed_rrms_res_wRTX_allRTX$NORMAL_UPPER_treat,  imputed_rrms_res_wRTX_allRTX$NORMAL_UPPER)   # upper bounds
)

# Custom color mapping (red for MOA, teal for TNFi, black for Overall)

df <- df %>%
  mutate(
    method = recode(method,
                    "EHR patient w Imputed EDSS"      = "Imputed RRMS cohort\n(Imputed EDSS)",
                    "Registry w Imputed EDSS"         = "Observed RRMS cohort\n(Imputed EDSS)",
                    "Registry w Observed EDSS"        = "Observed RRMS cohort\n(Observed EDSS)"),
    arms = factor(arms, levels = c("BCD", "NTZ", "Treatment Difference"))  # Order for legend
  )

# Plot
ggplot(df, aes(x = method, y = rate, color = arms)) +
  geom_point(position = position_dodge(width = 0.6), size = 3) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    position = position_dodge(width = 0.6),
    width = 0.15, size = 1.2
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = 0.8) +
  scale_color_manual(values = custom_colors) +
  labs(
    title = "Population: BCD and NTZ Patients (all RTX included)",  # or "NTZ and OCR Patients" depending on plot
    x = "Method",
    y = "Rate of Moderate/High Disability",
    color = "Treatment"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    axis.title = element_text(size = 14),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 12),
    panel.grid.major.y = element_line(color = "grey90"),
    panel.grid.major.x = element_blank(),
    legend.position = "right"
  )

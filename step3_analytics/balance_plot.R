.libPaths("/home/feh370/R-4.3.1/library")
setwd("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/")
library(readr)
library(here)
library(ggplot2)
library(dplyr)
library(Matrix)
library(glmnet)
library(stringr)
library(tidyr)
library(forcats)

select <- dplyr::select # Resolve conflict with MASS ridge function
summarize <- dplyr::summarize # Resolve conflict with Hmisc
union = dplyr::union # silent conflict with lubridate
`%nin%` <- Negate(`%in%`)
coef = glmnet::coef.glmnet

evaluation_yrs <- 2
input_filename <- here("Data", "cohort", paste0("causal_cohort_dict_complete_demo_", evaluation_yrs, "yr_baseline_mean_adjusted.RDS"))
load(input_filename) # load dict_cohort

rename_dict <-  data.frame(
  old_name = c(
    "White_NonHispanic",         "subject_sex_ch",               
    "Age_at_DMT_Initiation",     "Yr_Earliest_DMT_to_Study_DMT",             
    "Followup_Duration",         "Disease_Duration",            
    "Utilization_EHR",           "calendar_time",        
    "PreDMT_ensemble_edss",      "PreDMT_ensemble_pdds",
    "enrollment_subtype", "C5203119"
  ),
  new_name = c(
    "Non-Hispanic White",        # <- CHANGED HERE
    "sex: female", 
    "age at DMT initialization",
    "years since earliest DMT", 
    "years of follow up", 
    "years since first MS diagnosis",
    "EHR code utilization",
    "calendar year", 
    "likelihood of moderate/severe disability (measured by EDSS) pre-DMT", 
    "likelihood of severe disability (measured by PDDS) pre-DMT",
    "MS subtype at enrollment", "(C5203119) severe intensity and distress"
  )
)

# noRTX
noRTX_balance_table_path<-"/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Baseline/IPW_adjusted_Baseline_A_Balance_complete_demo_sub_2012_2020_noRTX_2yrs.csv"
noRTX_balance_table <- read_csv(noRTX_balance_table_path)
noRTX_unbalance_table_path <- "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Baseline/Unadjusted_Baseline_A_Balance_complete_demo_sub_2012_2020_noRTX_2yrs.csv"
noRTX_unbalance_table <- read_csv(noRTX_unbalance_table_path)
noRTX_table_all <- inner_join(noRTX_unbalance_table, noRTX_balance_table[,-2], by = "Var")

PS_noRTX <- readRDS("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Models/complete_demo_sub_2012_2020_noRTX_PS_fit.RDS")
coef_PS_noRTX <- coef(PS_noRTX, s=0.8)
coef_PS_noRTX <- coef_PS_noRTX[Matrix::which(coef_PS_noRTX != 0),]
coef_PS_noRTX <- coef_PS_noRTX[names(coef_PS_noRTX)%nin%c("(Intercept)","Trt","A")]

OR1_noRTX <- readRDS("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Models/complete_demo_sub_2012_2020_noRTX_OR_fit1.RDS")
coef_OR1_noRTX <- coef(OR1_noRTX, s=0.14)
coef_OR1_noRTX <- coef_OR1_noRTX[Matrix::which(coef_OR1_noRTX != 0),]
coef_OR1_noRTX <- coef_OR1_noRTX[names(coef_OR1_noRTX)%nin%c("(Intercept)","Trt","A","Utilization_NLP")]

full_var <- union(names(coef_PS_noRTX), names(coef_OR1_noRTX))
exclude_var <- c("C0449416","C1704241","C0543488","C0871633","C1444648","C0035345","C0311392","C0004448","C0680095","C1522240","C5441521")
full_var <- setdiff(full_var, exclude_var)
noRTX_table_sel <- noRTX_table_all %>% filter(Var %in% full_var)
noRTX_table_sel$Description[noRTX_table_sel$Var%nin%rename_dict$old_name] <- tolower(noRTX_table_sel$Description[noRTX_table_sel$Var%nin%rename_dict$old_name])
noRTX_table_sel$Description[noRTX_table_sel$Var%nin%rename_dict$old_name] <- paste0("(",noRTX_table_sel$Var[noRTX_table_sel$Var%nin%rename_dict$old_name],") ",noRTX_table_sel$Description[noRTX_table_sel$Var%nin%rename_dict$old_name])
noRTX_table_sel$Description[noRTX_table_sel$Var%in%rename_dict$old_name] <- rename_dict$new_name[match(noRTX_table_sel$Var[noRTX_table_sel$Var%in%rename_dict$old_name],rename_dict$old_name)]
noRTX_table_sel$Description <- noRTX_table_sel$Description %>%
  str_replace_all(regex("\\bms\\b", ignore_case = TRUE), "MS") %>%
  str_replace_all(regex("\\bedss\\b", ignore_case = TRUE), "EDSS") %>%
  str_replace_all(regex("\\bpdds\\b", ignore_case = TRUE), "PDDS") %>%
  str_replace_all(regex("\\bdmt\\b", ignore_case = TRUE), "DMT")

noRTX_table_sel <- noRTX_table_sel %>%   mutate(
                    across(
                      c(Crude_Balance, IPW_Balance),
                      ~ as.numeric(gsub("^<\\.?0*1$", "0.001", as.character(.)))
                    )
                  )

write.csv(noRTX_table_sel, file = "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Baseline/complete_demo_sub_2012_2020_noRTX_balance_table_final.csv")

cov_dat <- noRTX_table_sel %>%
  transmute(
    covar = Description,
    p_before = as.numeric(Crude_Balance),   # <- your column names
    p_after  = as.numeric(IPW_Balance)
  ) %>%
  mutate(covar = fct_rev(factor(covar, levels = covar))) %>%
  mutate(covar = forcats::fct_reorder(covar, p_before, .desc = TRUE))

## 2. reshape to long for ggplot ------------------------------------------
plot_dat <- cov_dat %>%
  pivot_longer(cols = c(p_before, p_after),
               names_to = "time",
               values_to = "pval") %>%
  mutate(time = recode(time,
                       p_before = "Before IPW",
                       p_after  = "After IPW"))

## 3. background df for alternating bands ---------------------------------
bg_dat <- cov_dat %>%
  mutate(row = row_number()) %>%
  filter(row %% 2 == 1)

## 4. plot -----------------------------------------------------------------
p_noRTX <- ggplot(plot_dat, aes(x = pval, y = covar)) +
  geom_vline(xintercept = 0.05, color = "grey40", linetype = "dashed", linewidth = 0.4) +
  geom_point(aes(shape = time, fill = time),
             size = 2.7, color = "black") +
  scale_shape_manual(values = c("Before IPW" = 5,   # hollow diamond
                                "After IPW"  = 23)) + # filled diamond
  scale_fill_manual(values = c("Before IPW" = "white",
                               "After IPW"  = "firebrick3")) +
  scale_x_continuous(
    "P value",
    limits = c(0, 1),
    # (2) remove "0.000" tick, start labels at 0.05
    breaks = c(0.05, 0.25, 0.5, 0.75, 1),
    # give a bit of room on both sides so points at 0 / 1 aren’t cut off
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  # (1) add vertical padding so top diamonds aren’t clipped
  scale_y_discrete(expand = expansion(mult = c(0.02, 0.02))) +
  labs(y = NULL, shape = NULL, fill = NULL) +
  theme_minimal(base_size = 12) +   # slightly larger base font for legibility
  theme(
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    axis.text.y = element_text(hjust = 1, size = 9),  # a bit bigger
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.background = element_rect(fill = "white", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, size = 12),
    plot.margin = margin(15, 25, 35, 20)  # extra room on top/left
  ) +
  coord_cartesian(clip = "off")  # allow shapes to extend slightly beyond panel

p_noRTX


# noRTX
RTX_balance_table_path<-"/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Baseline/IPW_adjusted_Baseline_A_Balance_complete_demo_sub_2012_2020_wRTX_2yrs.csv"
RTX_balance_table <- read_csv(RTX_balance_table_path)
RTX_unbalance_table_path <- "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Baseline/Unadjusted_Baseline_A_Balance_complete_demo_sub_2012_2020_wRTX_2yrs.csv"
RTX_unbalance_table <- read_csv(RTX_unbalance_table_path)
RTX_table_all <- inner_join(RTX_unbalance_table, RTX_balance_table[,-2], by = "Var")

PS_wRTX <- readRDS("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Models/complete_demo_sub_2012_2020_wRTX_PS_fit.RDS")
coef_PS_wRTX <- coef(PS_wRTX, s=0.1)
coef_PS_wRTX <- coef_PS_wRTX[Matrix::which(coef_PS_wRTX != 0),]
coef_PS_wRTX <- coef_PS_wRTX[names(coef_PS_wRTX)%nin%c("(Intercept)","Trt","A")]

OR1_wRTX <- readRDS("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Models/complete_demo_sub_2012_2020_wRTX_OR_fit1.RDS")
coef_OR1_wRTX <- coef(OR1_wRTX, s=0.4)
coef_OR1_wRTX <- coef_OR1_wRTX[Matrix::which(coef_OR1_wRTX != 0),]
coef_OR1_wRTX <- coef_OR1_wRTX[names(coef_OR1_wRTX)%nin%c("(Intercept)","Trt","A","Utilization_NLP")]

full_var <- union(names(coef_PS_wRTX), names(coef_OR1_wRTX))
exclude_var <- c("C0449416","C1704241","C0543488","C0871633","C1444648","C0035345","C0311392","C0004448","C0680095","C1522240","C5441521", "C4551887","C0178499")
full_var <- setdiff(full_var, exclude_var)
RTX_table_sel <- RTX_table_all %>% filter(Var %in% full_var)
RTX_table_sel$Description[RTX_table_sel$Var%nin%rename_dict$old_name] <- tolower(RTX_table_sel$Description[RTX_table_sel$Var%nin%rename_dict$old_name])
RTX_table_sel$Description[RTX_table_sel$Var%nin%rename_dict$old_name] <- paste0("(",RTX_table_sel$Var[RTX_table_sel$Var%nin%rename_dict$old_name],") ",RTX_table_sel$Description[RTX_table_sel$Var%nin%rename_dict$old_name])
RTX_table_sel$Description[RTX_table_sel$Var%in%rename_dict$old_name] <- rename_dict$new_name[match(RTX_table_sel$Var[RTX_table_sel$Var%in%rename_dict$old_name],rename_dict$old_name)]
RTX_table_sel$Description <- RTX_table_sel$Description %>%
  str_replace_all(regex("\\bms\\b", ignore_case = TRUE), "MS") %>%
  str_replace_all(regex("\\bedss\\b", ignore_case = TRUE), "EDSS") %>%
  str_replace_all(regex("\\bpdds\\b", ignore_case = TRUE), "PDDS") %>%
  str_replace_all(regex("\\bdmt\\b", ignore_case = TRUE), "DMT")

RTX_table_sel <- RTX_table_sel %>%   mutate(
  across(
    c(Crude_Balance_A0A1, IPW_Balance_A0A1),
    ~ as.numeric(gsub("^<\\.?0*1$", "0.001", as.character(.)))
  )
)

write.csv(RTX_table_sel, file = "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Baseline/complete_demo_sub_2012_2020_RTX_balance_table_final.csv")

cov_dat <- RTX_table_sel %>%
  transmute(
    covar = Description,
    p_before = as.numeric(Crude_Balance_A0A1),   # <- your column names
    p_after  = as.numeric(IPW_Balance_A0A1)
  ) %>%
  mutate(covar = fct_rev(factor(covar, levels = covar))) %>%
  mutate(covar = forcats::fct_reorder(covar, p_before, .desc = TRUE))

## 2. reshape to long for ggplot ------------------------------------------
plot_dat <- cov_dat %>%
  pivot_longer(cols = c(p_before, p_after),
               names_to = "time",
               values_to = "pval") %>%
  mutate(time = recode(time,
                       p_before = "Before IPW",
                       p_after  = "After IPW"))

## 3. background df for alternating bands ---------------------------------
bg_dat <- cov_dat %>%
  mutate(row = row_number()) %>%
  filter(row %% 2 == 1)

## 4. plot -----------------------------------------------------------------
p_RTX <- ggplot(plot_dat, aes(x = pval, y = covar)) +
  geom_vline(xintercept = 0.05, color = "grey40", linetype = "dashed", linewidth = 0.4) +
  geom_point(aes(shape = time, fill = time),
             size = 2.7, color = "black") +
  scale_shape_manual(values = c("Before IPW" = 5,
                                "After IPW"  = 23)) +
  scale_fill_manual(values = c("Before IPW" = "white",
                               "After IPW"  = "firebrick3")) +
  scale_x_continuous(
    "P value",
    limits = c(0, 1),
    breaks = c(0.05, 0.25, 0.5, 0.75, 1),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  scale_y_discrete(expand = expansion(mult = c(0.02, 0.02))) +
  labs(y = NULL, shape = NULL, fill = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    axis.text.y = element_text(hjust = 1, size = 9),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.background = element_rect(fill = "white", color = "black"),
    plot.title = element_text(face = "bold", hjust = 0, size = 12),
    plot.margin = margin(15, 25, 35, 20)
  ) +
  coord_cartesian(clip = "off")

p_RTX

ggsave(
  filename = "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Baseline/noRTX_balance_pvals_300dpi.png",
  plot     = p_noRTX,
  width    = 7,
  height   = 8,
  units    = "in",
  dpi      = 300,
  bg       = "white"
)

ggsave(
  filename = "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Baseline/RTX_balance_pvals_300dpi.png",
  plot     = p_RTX,
  width    = 7,
  height   = 6,
  units    = "in",
  dpi      = 300,
  bg       = "white"
)


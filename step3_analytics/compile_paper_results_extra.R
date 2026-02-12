.libPaths("/home/feh370/R-4.3.1/library")
setwd("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/")
library(here)
library(ggplot2)

evaluation_yrs <- 2
input_filename <- here("Data", "cohort", paste0("causal_cohort_dict_complete_demo_", evaluation_yrs, "yr_baseline_mean_adjusted.RDS"))
load(input_filename) # load dict_cohort

rename_dict <-  data.frame(old_name = c( "White_NonHispanic",        "subject_sex_ch",               
                "Age_at_DMT_Initiation",    "Yr_Earliest_DMT_to_Study_DMT"  ,             
                "Followup_Duration",        "Disease_Duration" ,            
                "Utilization_EHR",         "calendar_time"  ,        
                "PreDMT_ensemble_edss",  "PreDMT_ensemble_pdds",
                "enrollment_subtype"),
  new_name = c(
    "White and nonhispanic", 
    "Sex: Female", 
    "Age at DMT initialization",
    "Years since earliest DMT", 
    "Years of follow up", 
    "Years since first MS diagnosis",
    "Healthcare Utilization",
    "Calendar year", 
    "Probability of EDSS >= 4 pre-DMT", 
    "Probability of PDDS >= 6 pre-DMT",
    "MS subtype at enrollment"
  ))

PS_noRTX <- readRDS("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Models/complete_demo_sub_2012_2020_noRTX_PS_fit.RDS")
coef_PS_noRTX <- coef(PS_noRTX, s=0.8)
coef_PS_noRTX <- coef_PS_noRTX[Matrix::which(coef_PS_noRTX != 0),]
coef_PS_noRTX <- coef_PS_noRTX[names(coef_PS_noRTX)%nin%c("(Intercept)","Trt","A")]
code_names <- dict_cohort$desc[match(names(coef_PS_noRTX),dict_cohort$code)]
which_keep <- which(is.na(code_names))
code_names[which_keep] <- names(coef_PS_noRTX)[which_keep]
code_names[code_names%in%rename_dict$old_name] <- rename_dict$new_name[match(code_names[code_names%in%rename_dict$old_name],rename_dict$old_name)]
names(coef_PS_noRTX) <- tolower(code_names)
coef_PS_noRTX <- round(coef_PS_noRTX,3)

OR1_noRTX <- readRDS("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Models/complete_demo_sub_2012_2020_noRTX_OR_fit1.RDS")
coef_OR1_noRTX <- coef(OR1_noRTX, s=0.14)
coef_OR1_noRTX <- coef_OR1_noRTX[Matrix::which(coef_OR1_noRTX != 0),]
coef_OR1_noRTX <- coef_OR1_noRTX[names(coef_OR1_noRTX)%nin%c("(Intercept)","Trt","A","Utilization_NLP")]
code_names <- dict_cohort$desc[match(names(coef_OR1_noRTX),dict_cohort$code)]
which_keep <- which(is.na(code_names))
code_names[which_keep] <- names(coef_OR1_noRTX)[which_keep]
code_names[code_names%in%rename_dict$old_name] <- rename_dict$new_name[match(code_names[code_names%in%rename_dict$old_name],rename_dict$old_name)]
code_names[which(code_names=="subject_sex_ch_times_PreDMT_ensemble_edss")] = "(sex: female) x (probability of edss >= 4 pre-dmt)"
names(coef_OR1_noRTX) <- tolower(code_names)
coef_OR1_noRTX <- coef_OR1_noRTX[-length(coef_OR1_noRTX)]
coef_OR1_noRTX <- round(coef_OR1_noRTX,3)

PS_wRTX <- readRDS("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Models/complete_demo_sub_2012_2020_wRTX_PS_fit.RDS")
coef_PS_wRTX <- coef(PS_wRTX, s=0.1)
coef_PS_wRTX <- coef_PS_wRTX[Matrix::which(coef_PS_wRTX != 0),]
coef_PS_wRTX <- coef_PS_wRTX[names(coef_PS_wRTX)%nin%c("(Intercept)","Trt","A")]
code_names <- dict_cohort$desc[match(names(coef_PS_wRTX),dict_cohort$code)]
which_keep <- which(is.na(code_names))
code_names[which_keep] <- names(coef_PS_wRTX)[which_keep]
code_names[code_names%in%rename_dict$old_name] <- rename_dict$new_name[match(code_names[code_names%in%rename_dict$old_name],rename_dict$old_name)]
names(coef_PS_wRTX) <- tolower(code_names)
coef_PS_wRTX <- round(coef_PS_wRTX,3)

OR1_wRTX <- readRDS("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Models/complete_demo_sub_2012_2020_wRTX_OR_fit1.RDS")
coef_OR1_wRTX <- coef(OR1_wRTX, s=0.4)
coef_OR1_wRTX <- coef_OR1_wRTX[Matrix::which(coef_OR1_wRTX != 0),]
coef_OR1_wRTX <- coef_OR1_wRTX[names(coef_OR1_wRTX)%nin%c("(Intercept)","Trt","A","Utilization_NLP")]
code_names <- dict_cohort$desc[match(names(coef_OR1_wRTX),dict_cohort$code)]
which_keep <- which(is.na(code_names))
code_names[which_keep] <- names(coef_OR1_wRTX)[which_keep]
code_names[code_names%in%rename_dict$old_name] <- rename_dict$new_name[match(code_names[code_names%in%rename_dict$old_name],rename_dict$old_name)]
names(coef_OR1_wRTX) <- tolower(code_names)
coef_OR1_wRTX <- round(coef_OR1_wRTX,3)

PS_wRTX_allRTX <- readRDS("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Models/complete_demo_sub_2012_2020_wRTX_PS_fit_allRTX.RDS")
coef_PS_wRTX_allRTX <- coef(PS_wRTX_allRTX, s=0.1)
coef_PS_wRTX_allRTX <- coef_PS_wRTX_allRTX[Matrix::which(coef_PS_wRTX_allRTX != 0),]
coef_PS_wRTX_allRTX <- coef_PS_wRTX_allRTX[names(coef_PS_wRTX_allRTX)%nin%c("(Intercept)","Trt","A")]
code_names <- dict_cohort$desc[match(names(coef_PS_wRTX_allRTX),dict_cohort$code)]
which_keep <- which(is.na(code_names))
code_names[which_keep] <- names(coef_PS_wRTX_allRTX)[which_keep]
code_names[code_names%in%rename_dict$old_name] <- rename_dict$new_name[match(code_names[code_names%in%rename_dict$old_name],rename_dict$old_name)]
names(coef_PS_wRTX_allRTX) <- tolower(code_names)
coef_PS_wRTX_allRTX <- round(coef_PS_wRTX_allRTX,3)

OR1_wRTX_allRTX <- readRDS("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0525/Models/complete_demo_sub_2012_2020_wRTX_OR_fit1_allRTX.RDS")
coef_OR1_wRTX_allRTX <- coef(OR1_wRTX_allRTX, s=0.4)
coef_OR1_wRTX_allRTX <- coef_OR1_wRTX_allRTX[Matrix::which(coef_OR1_wRTX_allRTX != 0),]
coef_OR1_wRTX_allRTX <- coef_OR1_wRTX_allRTX[names(coef_OR1_wRTX_allRTX)%nin%c("(Intercept)","Trt","A")]
code_names <- dict_cohort$desc[match(names(coef_OR1_wRTX_allRTX),dict_cohort$code)]
which_keep <- which(is.na(code_names))
code_names[which_keep] <- names(coef_OR1_wRTX_allRTX)[which_keep]
code_names[code_names%in%rename_dict$old_name] <- rename_dict$new_name[match(code_names[code_names%in%rename_dict$old_name],rename_dict$old_name)]
names(coef_OR1_wRTX_allRTX) <- tolower(code_names)
coef_OR1_wRTX_allRTX <- round(coef_OR1_wRTX_allRTX,3)

plot_coefficients <- function(var, filename = "coefficient_plot.png", title="Variable coefficient",width = 10, height = 6, dpi = 300) {
  
  # Create data frame
  coef_data <- data.frame(
    Variable = names(var),
    Coefficient = as.numeric(var),
    Sign = ifelse(var >= 0, "Positive", "Negative"),
    Magnitude = abs(var),
    stringsAsFactors = FALSE
  )

  # Sort by magnitude
  coef_data <- coef_data[order(coef_data$Magnitude), ]

  # Define custom soft colors
  colors <- c("Positive" = "#cce5ff",  # light blue
              "Negative" = "#ccffcc") # light green

  # Create the plot
  p <- ggplot(coef_data, aes(x = reorder(Variable, Magnitude), y = Magnitude, fill = Sign)) +
    geom_bar(stat = "identity", color = "black", width = 0.7) +
    coord_flip() +
    scale_fill_manual(values = colors) +
    labs(title = title,
         x = "Variable",
         y = "Absolute Coefficient") +
    theme_minimal() +
    theme(legend.title = element_blank(),
          plot.title = element_text(face = "bold"))

  # Save the plot
  ggsave(filename, plot = p, width = width, height = height, dpi = dpi)
}

plot_coefficients(coef_PS_noRTX, filename = here("Results/BCD_NTZ_0525/Analytics_data/coef_PS_noRTX.png"),title="Propensity score regression coefficients (OCR vs NTZ)")
plot_coefficients(coef_OR1_noRTX, filename = here("Results/BCD_NTZ_0525/Analytics_data/coef_OR_noRTX.png"),title="Outcome regression coefficients (OCR vs NTZ)")
plot_coefficients(coef_PS_wRTX, filename = here("Results/BCD_NTZ_0525/Analytics_data/coef_PS_wRTX.png"),title="Propensity score regression coefficients (BCD vs NTZ)")
plot_coefficients(coef_OR1_wRTX, filename = here("Results/BCD_NTZ_0525/Analytics_data/coef_OR_wRTX.png"),title="Outcome regression coefficients (BCD vs NTZ)")
plot_coefficients(coef_PS_wRTX_allRTX, filename = here("Results/BCD_NTZ_0525/Analytics_data/coef_PS_wRTX_allRTX.png"),title="Propensity score regression coefficients (BCD vs NTZ)[all RTX]")
plot_coefficients(coef_OR1_wRTX_allRTX, filename = here("Results/BCD_NTZ_0525/Analytics_data/coef_OR_wRTX_allRTX.png"),title="Outcome regression coefficients (BCD vs NTZ)[all RTX]")


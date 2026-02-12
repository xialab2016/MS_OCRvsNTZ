.libPaths("/home/feh370/R-4.3.1/library")
library(here)
library(grid)
library(forestploter)
evaluation_yrs <- 2

results_subdir <- "BCD_NTZ_0217"
file_key="imputed_rrms_2012_2020_wRTX"#"imputed_rrms_2012_2020_noRTX" #imputed_rrms_2012_2020_wRTX
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_summary",".RData")))
imputed_rrms_res <- res_file
file_key="rrms_2012_2020_wRTX"#"rrms_2012_2020_noRTX" #rrms_2012_2020_wRTX
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_",file_key,"_",evaluation_yrs,"yr_summary",".RData")))
rrms_res <- res_file

# Read provided sample example data
dt <- data.frame(Subgroup=c("Imputed Subtype","EHR RRMS Patients w Imputed Outcome ", "EHR RRMS Patients w True Outcome ",
                            "True Subtype","Registry RRMS Patients w Imputed Outcome ","Registry RRMS Patients w True Outcome "),
                 Ocrelizumab=c(NA,imputed_rrms_res$SS_N_treat,imputed_rrms_res$N_treat,NA,rrms_res$SS_N_treat,imputed_rrms_res$N_treat),
                 Natalizumab=c(NA,imputed_rrms_res$SS_N_control,imputed_rrms_res$N_control,NA,rrms_res$SS_N_control,imputed_rrms_res$N_control),
                 N=c(NA,imputed_rrms_res$SS_N_control+imputed_rrms_res$SS_N_treat,imputed_rrms_res$N_control+imputed_rrms_res$N_treat,NA,rrms_res$SS_N_control+rrms_res$SS_N_treat,imputed_rrms_res$N_control+imputed_rrms_res$N_treat),
                 est=c(NA,imputed_rrms_res$SS_ATE,imputed_rrms_res$ATE,NA,rrms_res$SS_ATE,imputed_rrms_res$ATE),
                 low=c(NA,imputed_rrms_res$NORMAL_SS_LOWER,imputed_rrms_res$NORMAL_LOWER,NA,rrms_res$NORMAL_SS_LOWER,imputed_rrms_res$NORMAL_LOWER),
                 hi=c(NA,imputed_rrms_res$NORMAL_SS_UPPER,imputed_rrms_res$NORMAL_UPPER,NA,rrms_res$NORMAL_SS_UPPER,imputed_rrms_res$NORMAL_UPPER),
                 se=c(NA,imputed_rrms_res$SS_SD,imputed_rrms_res$SD,NA,rrms_res$SS_SD,imputed_rrms_res$SD)
                 # `HR (95% CI)`=c("",
                 #   paste0(round(imputed_rrms_res$SS_ATE,2)," ","(",round(imputed_rrms_res$SS_LOWER,2),
                 #                        " to ",round(imputed_rrms_res$SS_UPPER,2),")"),
                 #   paste0(round(imputed_rrms_res$ATE,2)," ","(",round(imputed_rrms_res$LOWER,2),
                 #          " to ",round(imputed_rrms_res$UPPER,2),")"),
                 #   "",
                 #   paste0(round(rrms_res$SS_ATE,2)," ","(",round(rrms_res$SS_LOWER,2),
                 #          " to ",round(rrms_res$SS_UPPER,2),")"),
                 #   paste0(round(rrms_res$ATE,2)," ","(",round(rrms_res$LOWER,2),
                 #          " to ",round(rrms_res$UPPER,2),")")
                 #                 )
                 )

# Indent the subgroup if there is a number in the placebo column
dt$Subgroup <- ifelse(is.na(dt$Natalizumab),
                      dt$Subgroup,
                      paste0("   ", dt$Subgroup))

# NA to blank or NA will be transformed to carachter.
dt$Ocrelizumab <- ifelse(is.na(dt$Ocrelizumab), "", dt$Ocrelizumab)
dt$Natalizumab <- ifelse(is.na(dt$Natalizumab), "", dt$Natalizumab)
dt$N <- ifelse(is.na(dt$N), "", dt$N)

# Add a blank column for the forest plot to display CI.
# Adjust the column width with space, and increase the number of spaces below
# to have a larger area to draw the CI.
dt$` ` <- paste(rep(" ", 20), collapse = " ")

# Create a confidence interval column to display
dt$`ATE (95% CI)` <- ifelse(is.na(dt$se), "",
                           sprintf("%.3f (%.4f to %.4f)",
                                   dt$est, dt$low, dt$hi))
head(dt)
dt_sub<-dt[c(1:2,4:6),]
p <- forest(dt_sub[,c(1:4, 9:10)],
            est = dt_sub$est,
            lower = dt_sub$low,
            upper = dt_sub$hi,
            sizes = 1,
            ci_column = 5,
            ref_line = 0,
            arrow_lab = c("Ocrelizumab Better", "Natalizumab Better"),
            xlim = c(-0.2,0.1),
            ticks_at = seq(-0.06,0.06,0.06))

# Print plot
plot(p)


# # Read provided sample example data
# dt <- data.frame(Subgroup=c("Imputed Subtype","EHR RRMS Patients w Imputed Outcome ", "EHR RRMS Patients w True Outcome ",
#                             "True Subtype","Registry RRMS Patients w Imputed Outcome ","Registry RRMS Patients w True Outcome "),
#                  Ocrelizumab=c(NA,t3$resSS$n_treat,t3$res$n_treat,NA,t4$resSS$n_treat,t3$res$n_treat),
#                  Natalizumab=c(NA,t3$resSS$n_control,t3$res$n_control,NA,t4$resSS$n_control,t3$res$n_control),
#                  N=c(NA,imputed_rrms_res$SS_N,imputed_rrms_res$N,NA,rrms_res$SS_N,imputed_rrms_res$N),
#                  est=c(NA,imputed_rrms_res$SS_ATE,imputed_rrms_res$ATE,NA,rrms_res$SS_ATE,imputed_rrms_res$ATE),
#                  low=c(NA,imputed_rrms_res$NORMAL_SS_LOWER,imputed_rrms_res$NORMAL_LOWER,NA,rrms_res$NORMAL_SS_LOWER,imputed_rrms_res$NORMAL_LOWER),
#                  hi=c(NA,imputed_rrms_res$NORMAL_SS_UPPER,imputed_rrms_res$NORMAL_UPPER,NA,rrms_res$NORMAL_SS_UPPER,imputed_rrms_res$NORMAL_UPPER),
#                  se=c(NA,imputed_rrms_res$SS_SD,imputed_rrms_res$SD,NA,rrms_res$SS_SD,imputed_rrms_res$SD)
#                  # `HR (95% CI)`=c("",
#                  #   paste0(round(imputed_rrms_res$SS_ATE,2)," ","(",round(imputed_rrms_res$SS_LOWER,2),
#                  #                        " to ",round(imputed_rrms_res$SS_UPPER,2),")"),
#                  #   paste0(round(imputed_rrms_res$ATE,2)," ","(",round(imputed_rrms_res$LOWER,2),
#                  #          " to ",round(imputed_rrms_res$UPPER,2),")"),
#                  #   "",
#                  #   paste0(round(rrms_res$SS_ATE,2)," ","(",round(rrms_res$SS_LOWER,2),
#                  #          " to ",round(rrms_res$SS_UPPER,2),")"),
#                  #   paste0(round(rrms_res$ATE,2)," ","(",round(rrms_res$LOWER,2),
#                  #          " to ",round(rrms_res$UPPER,2),")")
#                  #                 )
# )
# 
# # Indent the subgroup if there is a number in the placebo column
# dt$Subgroup <- ifelse(is.na(dt$Natalizumab), 
#                       dt$Subgroup,
#                       paste0("   ", dt$Subgroup))
# 
# # NA to blank or NA will be transformed to carachter.
# dt$Ocrelizumab <- ifelse(is.na(dt$Ocrelizumab), "", dt$Ocrelizumab)
# dt$Natalizumab <- ifelse(is.na(dt$Natalizumab), "", dt$Natalizumab)
# dt$N <- ifelse(is.na(dt$N), "", dt$N)
# 
# # Add a blank column for the forest plot to display CI.
# # Adjust the column width with space, and increase the number of spaces below 
# # to have a larger area to draw the CI. 
# dt$` ` <- paste(rep(" ", 20), collapse = " ")
# 
# # Create a confidence interval column to display
# dt$`ATE (95% CI)` <- ifelse(is.na(dt$se), "",
#                             sprintf("%.3f (%.4f to %.4f)",
#                                     dt$est, dt$low, dt$hi))
# head(dt)
# dt_sub<-dt[c(1:2,4:6),]
# p <- forest(dt_sub[,c(1,4, 9:10)],
#             est = dt_sub$est,
#             lower = dt_sub$low, 
#             upper = dt_sub$hi,
#             sizes = 1,
#             ci_column = 3,
#             ref_line = 0,
#             arrow_lab = c("Ocrelizumab Better", "Natalizumab Better"),
#             xlim = c(-0.2,0.1),
#             ticks_at = seq(-0.06,0.06,0.06))
# 
# # Print plot
# plot(p)
# 

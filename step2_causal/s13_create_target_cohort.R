.libPaths("/home/feh370/R-4.3.1/library")

if("pacman" %in% installed.packages()[,1]){
  library(pacman)
}else{
  install.packages("pacman")
  library(pacman)
}

pacman::p_load(here,dplyr,PRROC, pROC, readr)

select <- dplyr::select # Resolve conflict with MASS ridge function
summarize <- dplyr::summarize # Resolve conflict with Hmisc
union = dplyr::union # silent conflict with lubridate
`%nin%` <- Negate(`%in%`)

threshold_edss<-4
cate <- FALSE

source(here("Code","step2_causal","f_adalasso.R"))
source(here("Code","step2_causal","f_transform_var.R"))
source(here("Code","step2_causal","f_other_func.R"))
source(here("Code","step2_causal","f_create_analytic_object.R"))
source(here("Code","step2_causal","f_select_lambda.R"))
source(here("Code","step2_causal","f_table_baseline.R"))
source(here("Code","step2_causal","f_DR_causal_inference_v2.R"))
source(here("Code","step2_causal","f_DR_causal_inference_boot_v2.R"))

seed <- 12345
results_subdir <- "BCD_NTZ_0525"
evaluation_yrs <- 2
outcome <- "PostDMT_edss"
n_bootstrap <- 0


load_and_run_causal_inference <- function(file1, file2, file_key, start_date, outcome = "PostDMT_edss",
                                          lambda.min.no.RTX = NULL,
                                          PS_lambda = 0.1, OR_lambda = 3, CR_lambda = 3, 
                                          load_model_dir = NULL,
                                          PS_dir = NULL, OR_dir = NULL, CR_dir  = NULL, Sstat_dir = NULL, ps_keep_dir = NULL,
                                          results_subdir = "BCD_NTZ_0916",
                                          n_bootstrap = 0, add_transform_var = T, exclude_rituximab = FALSE, date_before = FALSE,
                                          evaluation_yrs = 2, seed = seed, trim=F, impute_subtype=F, Chen=F,
                                          share_patient = F, share_patient_num = NULL) {
  # Load cohort
  if(impute_subtype==T){
    cohort <- rbind(
      read_csv(here("Data", "cohort", file1)),
      read_csv(here("Data", "cohort", file2))
    ) %>%
      mutate(subtype=impute_subtype)%>%
      select(PATIENT_NUM, treatment_desc, treatment_start_month, subtype) %>%
      filter(subtype==1)
  }else{
    cohort <- rbind(
      read_csv(here("Data", "cohort", file1)),
      read_csv(here("Data", "cohort", file2))
    ) %>%
      select(PATIENT_NUM, treatment_desc, treatment_start_month, subtype) 
  }
  
  # Apply date filtering
  if (date_before) {
    cohort <- cohort %>% filter(treatment_start_month < as.Date(start_date))
  } else {
    cohort <- cohort %>% filter(treatment_start_month >= as.Date(start_date))
  }
  
  # Exclude RITUXIMAB if needed
  if (exclude_rituximab) {
    cohort <- cohort %>% filter(treatment_desc != "RITUXIMAB")
  }
  
  # Run causal inference with SS = TRUE and SS = FALSE
  resSS<-DR_causal_inference(
    file_key = file_key,
    exclude_rituximab = exclude_rituximab,
    evaluation_yrs = evaluation_yrs,
    outcome = outcome,
    target_cohort = cohort,
    lambda.min.no.RTX = lambda.min.no.RTX,
    load_model_dir = load_model_dir,
    PS_lambda = PS_lambda,
    OR_lambda = OR_lambda,
    CR_lambda = CR_lambda,
    PS_dir = PS_dir, 
    OR_dir = OR_dir, 
    CR_dir  = CR_dir,
    Sstat_dir = Sstat_dir,
    ps_keep_dir = ps_keep_dir,
    results_subdir = results_subdir,
    SS = TRUE,
    n_bootstrap = 0,
    add_transform_var = add_transform_var,
    seed = seed,
    trim = trim,
    Chen = Chen,
    share_patient = share_patient,
    share_patient_num = share_patient_num
  )
  
  res<-DR_causal_inference(
    file_key = file_key,
    exclude_rituximab = exclude_rituximab,
    evaluation_yrs = evaluation_yrs,
    outcome = outcome,
    target_cohort = cohort,
    lambda.min.no.RTX = lambda.min.no.RTX,
    PS_lambda = PS_lambda,
    OR_lambda = OR_lambda,
    CR_lambda = CR_lambda,
    load_model_dir = load_model_dir,
    PS_dir = PS_dir, 
    OR_dir = OR_dir, 
    CR_dir  = CR_dir,
    Sstat_dir = Sstat_dir,
    ps_keep_dir = ps_keep_dir,
    results_subdir = results_subdir,
    SS = FALSE,
    n_bootstrap = 0,
    add_transform_var = add_transform_var,
    seed = seed,
    trim = trim,
    Chen = Chen,
    share_patient = share_patient,
    share_patient_num = share_patient_num
  )

  if(n_bootstrap > 0){
    res_boot<-DR_causal_inference_boot(
      file_key = file_key,
      exclude_rituximab = exclude_rituximab,
      evaluation_yrs = evaluation_yrs,
      outcome = outcome,
      target_cohort = cohort,
      lambda.min.no.RTX = lambda.min.no.RTX,
      load_model_dir = load_model_dir,
      PS_lambda = PS_lambda,
      OR_lambda = OR_lambda,
      CR_lambda = CR_lambda,
      PS_dir = PS_dir, 
      OR_dir = OR_dir, 
      CR_dir  = CR_dir,
      Sstat_dir = Sstat_dir,
      ps_keep_dir = ps_keep_dir,
      results_subdir = results_subdir,
      n_bootstrap = n_bootstrap,
      add_transform_var = add_transform_var,
      seed = seed,
      trim = trim,
      Chen = Chen,
      share_patient = share_patient,
      share_patient_num = share_patient_num
    )
  }else{
    res_boot=NULL
  }
  return(list(res=res,resSS=resSS,res_boot=res_boot))
}

calculate_res_file <- function(output) {
  res_file <- list(
    # Supervised (S) estimates
    ATE = output$res$ATE_object$ATE,
    ATE_control = output$res$ATE_object$m0,
    ATE_treat = output$res$ATE_object$m1,
    SD = sd(output$res_boot$ATE_boot_S),
    NORMAL_LOWER = output$res$ATE_object$ATE - 1.96 * sd(output$res_boot$ATE_boot_S),
    NORMAL_UPPER = output$res$ATE_object$ATE + 1.96 * sd(output$res_boot$ATE_boot_S),
    EMP_LOWER = quantile(output$res_boot$ATE_boot_S, 0.025),
    EMP_UPPER = quantile(output$res_boot$ATE_boot_S, 0.975),
    NORMAL_LOWER_control = output$res$ATE_object$m0 - 1.96 * sd(output$res_boot$ATE_boot_S_m0),
    NORMAL_UPPER_control = output$res$ATE_object$m0 + 1.96 * sd(output$res_boot$ATE_boot_S_m0),
    NORMAL_LOWER_treat = output$res$ATE_object$m1 - 1.96 * sd(output$res_boot$ATE_boot_S_m1),
    NORMAL_UPPER_treat = output$res$ATE_object$m1 + 1.96 * sd(output$res_boot$ATE_boot_S_m1),
    EMP_LOWER_control = quantile(output$res_boot$ATE_boot_S_m0, 0.025),
    EMP_UPPER_control = quantile(output$res_boot$ATE_boot_S_m0, 0.975),
    EMP_LOWER_treat = quantile(output$res_boot$ATE_boot_S_m1, 0.025),
    EMP_UPPER_treat = quantile(output$res_boot$ATE_boot_S_m1, 0.975),
    N_control = output$res$n_control,
    N_treat = output$res$n_treat,
    
    # Semi-supervised (SS) estimates
    SS_ATE = output$resSS$ATE_object$ATE,
    SS_ATE_control = output$resSS$ATE_object$m0,
    SS_ATE_treat = output$resSS$ATE_object$m1,
    SS_SD = sd(output$res_boot$ATE_boot_SS),
    NORMAL_SS_LOWER = output$resSS$ATE_object$ATE - 1.96 * sd(output$res_boot$ATE_boot_SS),
    NORMAL_SS_UPPER = output$resSS$ATE_object$ATE + 1.96 * sd(output$res_boot$ATE_boot_SS),
    EMP_SS_LOWER = quantile(output$res_boot$ATE_boot_SS, 0.025),
    EMP_SS_UPPER = quantile(output$res_boot$ATE_boot_SS, 0.975),
    NORMAL_SS_LOWER_control = output$resSS$ATE_object$m0 - 1.96 * sd(output$res_boot$ATE_boot_SS_m0),
    NORMAL_SS_UPPER_control = output$resSS$ATE_object$m0 + 1.96 * sd(output$res_boot$ATE_boot_SS_m0),
    NORMAL_SS_LOWER_treat = output$resSS$ATE_object$m1 - 1.96 * sd(output$res_boot$ATE_boot_SS_m1),
    NORMAL_SS_UPPER_treat = output$resSS$ATE_object$m1 + 1.96 * sd(output$res_boot$ATE_boot_SS_m1),
    EMP_SS_LOWER_control = quantile(output$res_boot$ATE_boot_SS_m0, 0.025),
    EMP_SS_UPPER_control = quantile(output$res_boot$ATE_boot_SS_m0, 0.975),
    EMP_SS_LOWER_treat = quantile(output$res_boot$ATE_boot_SS_m1, 0.025),
    EMP_SS_UPPER_treat = quantile(output$res_boot$ATE_boot_SS_m1, 0.975),
    SS_N_control = output$resSS$n_control,
    SS_N_treat = output$resSS$n_treat
  )
  
  return(res_file)
}

# Load input data (assuming the input filename is needed here)
input_filename <- here("Data", "cohort", paste0("causal_cohort_dict_complete_demo_", evaluation_yrs, "yr_baseline_mean_adjusted.RDS"))
load(input_filename)

## Impute 2012-2020 No RTX
seed=0

# t1<-load_and_run_causal_inference(
#   file1 = "cohort_bcd_complete_demo_sub_2006_2020.csv",
#   file2 = "cohort_ntz_complete_demo_sub_2006_2020.csv",
#   file_key = "complete_demo_sub_2012_2020_noRTX",
#   start_date = "2012-01-01",
#   exclude_rituximab = TRUE,
#   outcome = outcome,
#   PS_lambda = 0.077, #0.105
#   OR_lambda = c(0.0501,0.5), #0.105,0.09
#   CR_lambda = 10, #4
#   load_model_dir = NULL,
#   PS_dir = "complete_demo_sub_2012_2020_noRTX_PS_fit.RDS",
#   OR_dir = c("complete_demo_sub_2012_2020_noRTX_OR_fit1.RDS",
#              "complete_demo_sub_2012_2020_noRTX_OR_fit2.RDS"),
#   CR_dir = "complete_demo_sub_2012_2020_noRTX_CR_fit.RDS",
#   results_subdir = results_subdir,
#   n_bootstrap = n_bootstrap,
#   evaluation_yrs = evaluation_yrs,
#   add_transform_var = T,
#   seed = seed,
#   trim = T,
#   impute_subtype = T,
#   Chen = T
# )
n_bootstrap <- 0
t1<-load_and_run_causal_inference(
  file1 = "cohort_bcd_complete_demo_sub_2006_2020.csv",
  file2 = "cohort_ntz_complete_demo_sub_2006_2020.csv",
  file_key = "complete_demo_sub_2012_2020_noRTX",
  start_date = "2012-01-01",
  exclude_rituximab = TRUE,
  outcome = outcome,
  PS_lambda = .8, #0.8
  OR_lambda = c(.14,0.14), #0.1,0.0025
  CR_lambda = 10, #4
  load_model_dir = NULL,
  PS_dir = "complete_demo_sub_2012_2020_noRTX_PS_fit.RDS",
  OR_dir = c("complete_demo_sub_2012_2020_noRTX_OR_fit1.RDS",
             "complete_demo_sub_2012_2020_noRTX_OR_fit2.RDS"),
  Sstat_dir = "complete_demo_sub_2012_2020_noRTX_S_summary_stat.RDS",
  ps_keep_dir = "complete_demo_sub_2012_2020_noRTX_ps.RDS",
  CR_dir = "complete_demo_sub_2012_2020_noRTX_CR_fit.RDS",
  results_subdir = results_subdir,
  n_bootstrap = n_bootstrap,
  evaluation_yrs = evaluation_yrs,
  add_transform_var = T,
  seed = seed,
  trim = T,
  impute_subtype = T,
  Chen = T
)

res_file <- calculate_res_file(t1)
# save(t1,file=here("Results",results_subdir,"ATE",paste0("causal_cohort_","imputed_rrms_2012_2020_noRTX_",evaluation_yrs,"yr_all.RData")))
# save(res_file,file=here("Results",results_subdir,"ATE",paste0("causal_cohort_","imputed_rrms_2012_2020_noRTX_",evaluation_yrs,"yr_summary.RData")))
# load(here("Results",results_subdir,"ATE",paste0("causal_cohort_","imputed_rrms_2012_2020_noRTX_",evaluation_yrs,"yr_all.RData")))


n_bootstrap <- 0
set.seed(0)
### RRMS 2012-2020 No RTX
t2<-load_and_run_causal_inference(
  file1 = "cohort_bcd_rrms.csv",
  file2 = "cohort_ntz_rrms.csv",
  file_key = "rrms_2012_2020_noRTX",
  start_date = "2012-01-01",
  exclude_rituximab = TRUE,
  outcome = outcome,
  PS_lambda = 0.59, #0.077
  OR_lambda = c(0.14,0.155), #0.0501,0.5
  CR_lambda = 10,
  load_model_dir = c("complete_demo_sub_2012_2020_noRTX_PS_fit.RDS","complete_demo_sub_2012_2020_noRTX_OR_fit1.RDS"),
  PS_dir = "rrms_2012_2020_noRTX_PS_fit.RDS",
  OR_dir = c("rrms_2012_2020_noRTX_OR_fit1.RDS",
             "rrms_2012_2020_noRTX_OR_fit2.RDS"),
  CR_dir = "rrms_2012_2020_noRTX_CR_fit.RDS",
  results_subdir = results_subdir,
  n_bootstrap = n_bootstrap,
  evaluation_yrs = evaluation_yrs,
  add_transform_var = T,
  seed = seed,
  trim = F,
  Chen = T,
  share_patient=T,
  share_patient_num=t1$resSS$ATE_object$patient_id_keep
)

res_file <- calculate_res_file(t2)
# save(t2,file=here("Results",results_subdir,"ATE",paste0("causal_cohort_","rrms_2012_2020_noRTX_",evaluation_yrs,"yr_all.RData")))
# save(res_file,file=here("Results",results_subdir,"ATE",paste0("causal_cohort_","rrms_2012_2020_noRTX_",evaluation_yrs,"yr_summary.RData")))

n_bootstrap <- 0
set.seed(0)
### Impute 2012-2020 With RTX
t3<-load_and_run_causal_inference(
  file1 = "cohort_bcd_complete_demo_sub_2006_2020.csv",
  file2 = "cohort_ntz_complete_demo_sub_2006_2020.csv",
  file_key = "complete_demo_sub_2012_2020_wRTX",
  start_date = "2012-01-01",
  exclude_rituximab = FALSE,
  outcome = outcome,
  lambda.min.no.RTX = NULL, # 0.077,0.0501
  PS_lambda = 1.0, # 0.1
  OR_lambda = c(0.8,0.15), #0.4,0.5
  CR_lambda = 0.003, # 10
  load_model_dir = c("complete_demo_sub_2012_2020_noRTX_PS_fit.RDS","complete_demo_sub_2012_2020_noRTX_OR_fit1.RDS","complete_demo_sub_2012_2020_noRTX_S_summary_stat.RDS","complete_demo_sub_2012_2020_noRTX_ps.RDS"),
  PS_dir = "complete_demo_sub_2012_2020_wRTX_PS_fit.RDS",
  OR_dir = c("complete_demo_sub_2012_2020_wRTX_OR_fit1.RDS",
             "complete_demo_sub_2012_2020_wRTX_OR_fit2.RDS"),
  CR_dir = "complete_demo_sub_2012_2020_wRTX_CR_fit.RDS",
  Sstat_dir = "complete_demo_sub_2012_2020_noRTX_S_summary_stat.RDS",
  ps_keep_dir = "complete_demo_sub_2012_2020_noRTX_ps.RDS",
  results_subdir = results_subdir,
  n_bootstrap = n_bootstrap,
  evaluation_yrs = evaluation_yrs,
  add_transform_var = T,
  seed = seed,
  trim = T,
  impute_subtype = T,
  Chen = T,
  share_patient=T,
  share_patient_num=t1$resSS$ATE_object$patient_id_keep
)

res_file <- calculate_res_file(t3)

# save(t3,file=here("Results",results_subdir,"ATE",paste0("causal_cohort_","imputed_rrms_2012_2020_wRTX_",evaluation_yrs,"yr_all.RData")))
# save(res_file,file=here("Results",results_subdir,"ATE",paste0("causal_cohort_","imputed_rrms_2012_2020_wRTX_",evaluation_yrs,"yr_summary.RData")))

n_bootstrap <- 100
set.seed(0)
### RRMS 2012-2020 With RTX
t4<-load_and_run_causal_inference(
  file1 = "cohort_bcd_rrms.csv",
  file2 = "cohort_ntz_rrms.csv",
  file_key = "rrms_2012_2020_wRTX",
  start_date = "2012-01-01",
  exclude_rituximab = FALSE,
  outcome = outcome,
  lambda.min.no.RTX = NULL, #0.82,0.15
  PS_lambda = .79, # 0.1
  OR_lambda = c(0.6,0.4), #0.4,0.5
  CR_lambda = 0.009, # 10
  load_model_dir = c("complete_demo_sub_2012_2020_noRTX_PS_fit.RDS","complete_demo_sub_2012_2020_noRTX_OR_fit1.RDS","complete_demo_sub_2012_2020_noRTX_S_summary_stat.RDS","complete_demo_sub_2012_2020_noRTX_ps.RDS"),
  PS_dir = "complete_demo_sub_2012_2020_wRTX_PS_fit.RDS",
  OR_dir = c("complete_demo_sub_2012_2020_wRTX_OR_fit1.RDS",
             "complete_demo_sub_2012_2020_wRTX_OR_fit2.RDS"),
  CR_dir = "complete_demo_sub_2012_2020_wRTX_CR_fit.RDS",
  Sstat_dir = "complete_demo_sub_2012_2020_noRTX_S_summary_stat.RDS",
  ps_keep_dir = "complete_demo_sub_2012_2020_noRTX_ps.RDS",
  results_subdir = results_subdir,
  n_bootstrap = n_bootstrap,
  evaluation_yrs = evaluation_yrs,
  add_transform_var = T,
  seed = seed,
  trim = T,
  Chen = T,
  share_patient=T,
  share_patient_num=t3$resSS$ATE_object$patient_id_keep
)

res_file <- calculate_res_file(t4)

# save(t4,file=here("Results",results_subdir,"ATE",paste0("causal_cohort_","rrms_2012_2020_wRTX_",evaluation_yrs,"yr_all.RData")))
# save(res_file,file=here("Results",results_subdir,"ATE",paste0("causal_cohort_","rrms_2012_2020_wRTX_",evaluation_yrs,"yr_summary.RData")))

print("The following code is for producing the heterogeneity table, in order to run the table please change f_DR_causal_inference_v2.R to use F_table_baseline_wRTX_exploration_table.R")
# Additional test considering all RTX
n_bootstrap <- 0
set.seed(0)
### Impute 2012-2020 With RTX
t5<-load_and_run_causal_inference(
  file1 = "cohort_bcd_complete_demo_sub_2006_2020.csv",
  file2 = "cohort_ntz_complete_demo_sub_2006_2020.csv",
  file_key = "complete_demo_sub_2012_2020_wRTX",
  start_date = "2012-01-01",
  exclude_rituximab = FALSE,
  outcome = outcome,
  lambda.min.no.RTX = NULL, # 0.077,0.0501
  PS_lambda = 1.0, # 0.1
  OR_lambda = c(0.8,0.5), #0.4,0.5
  CR_lambda = 0.0115, # 10
  load_model_dir = c("complete_demo_sub_2012_2020_noRTX_PS_fit.RDS","complete_demo_sub_2012_2020_noRTX_OR_fit1.RDS","complete_demo_sub_2012_2020_noRTX_S_summary_stat.RDS","complete_demo_sub_2012_2020_noRTX_ps.RDS"),
  PS_dir = "complete_demo_sub_2012_2020_wRTX_PS_fit_allRTX.RDS",
  OR_dir = c("complete_demo_sub_2012_2020_wRTX_OR_fit1_allRTX.RDS",
             "complete_demo_sub_2012_2020_wRTX_OR_fit2_allRTX.RDS"),
  CR_dir = "complete_demo_sub_2012_2020_wRTX_CR_fit_allRTX.RDS",
  Sstat_dir = "complete_demo_sub_2012_2020_noRTX_S_summary_stat.RDS",
  ps_keep_dir = "complete_demo_sub_2012_2020_noRTX_ps.RDS",
  results_subdir = results_subdir,
  n_bootstrap = n_bootstrap,
  evaluation_yrs = evaluation_yrs,
  add_transform_var = T,
  seed = seed,
  trim = T,
  impute_subtype = T,
  Chen = T,
  share_patient=T,
  share_patient_num=t1$resSS$ATE_object$patient_id_keep
)

res_file <- calculate_res_file(t5)

# save(t5,file=here("Results",results_subdir,"ATE",paste0("causal_cohort_","imputed_rrms_2012_2020_wRTX_",evaluation_yrs,"yr_all_allRTX.RData")))
# save(res_file,file=here("Results",results_subdir,"ATE",paste0("causal_cohort_","imputed_rrms_2012_2020_wRTX_",evaluation_yrs,"yr_summary_allRTX.RData")))

n_bootstrap <- 100
set.seed(0)
### RRMS 2012-2020 With RTX
t6<-load_and_run_causal_inference(
  file1 = "cohort_bcd_rrms.csv",
  file2 = "cohort_ntz_rrms.csv",
  file_key = "rrms_2012_2020_wRTX",
  start_date = "2012-01-01",
  exclude_rituximab = FALSE,
  outcome = outcome,
  lambda.min.no.RTX = NULL, #0.82,0.15
  PS_lambda = 0.9, # 0.1
  OR_lambda = c(0.7,0.09), #0.4,0.5
  CR_lambda = 0.021, # 10
  load_model_dir = c("complete_demo_sub_2012_2020_noRTX_PS_fit.RDS","complete_demo_sub_2012_2020_noRTX_OR_fit1.RDS","complete_demo_sub_2012_2020_noRTX_S_summary_stat.RDS","complete_demo_sub_2012_2020_noRTX_ps.RDS"),
  PS_dir = "complete_demo_sub_2012_2020_wRTX_PS_fit_allRTX.RDS",
  OR_dir = c("complete_demo_sub_2012_2020_wRTX_OR_fit1_allRTX.RDS",
             "complete_demo_sub_2012_2020_wRTX_OR_fit2_allRTX.RDS"),
  CR_dir = "complete_demo_sub_2012_2020_wRTX_CR_fit_allRTX.RDS",
  Sstat_dir = "complete_demo_sub_2012_2020_noRTX_S_summary_stat.RDS",
  ps_keep_dir = "complete_demo_sub_2012_2020_noRTX_ps.RDS",
  results_subdir = results_subdir,
  n_bootstrap = n_bootstrap,
  evaluation_yrs = evaluation_yrs,
  add_transform_var = T,
  seed = seed,
  trim = T,
  Chen = T,
  share_patient=T,
  share_patient_num=t5$resSS$ATE_object$patient_id_keep
)

res_file <- calculate_res_file(t6)

# save(t6,file=here("Results",results_subdir,"ATE",paste0("causal_cohort_","rrms_2012_2020_wRTX_",evaluation_yrs,"yr_all_allRTX.RData")))
# save(res_file,file=here("Results",results_subdir,"ATE",paste0("causal_cohort_","rrms_2012_2020_wRTX_",evaluation_yrs,"yr_summary_allRTX.RData")))

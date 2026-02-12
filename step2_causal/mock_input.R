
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
  PS_lambda = 0.8, #0.8
  OR_lambda = c(0.14,0.000001), #0.1,0.0025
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

# Environment variable assignments
file1 <- "cohort_bcd_complete_demo_sub_2006_2020.csv"
file2 <- "cohort_ntz_complete_demo_sub_2006_2020.csv"
file_key <- "complete_demo_sub_2012_2020_wRTX"
start_date <- "2012-01-01"
exclude_rituximab <- FALSE

lambda.min.no.RTX <- c(0.8, 0.149)   # optional: 0.077, 0.0501
PS_lambda <- 0.5                     # optional: 0.66
OR_lambda <- c(0.5, 0.00001)         # optional: 0.055, 0.001
CR_lambda <- 10                     # optional: 10

load_model_dir <- c(
  "complete_demo_sub_2012_2020_noRTX_PS_fit.RDS",
  "complete_demo_sub_2012_2020_noRTX_OR_fit1.RDS",
  "complete_demo_sub_2012_2020_noRTX_S_summary_stat.RDS",
  "complete_demo_sub_2012_2020_noRTX_ps.RDS"
)

PS_dir <- "complete_demo_sub_2012_2020_wRTX_PS_fit.RDS"

OR_dir <- c(
  "complete_demo_sub_2012_2020_wRTX_OR_fit1.RDS",
  "complete_demo_sub_2012_2020_wRTX_OR_fit2.RDS"
)

CR_dir <- "complete_demo_sub_2012_2020_wRTX_CR_fit.RDS"
Sstat_dir <- "complete_demo_sub_2012_2020_noRTX_S_summary_stat.RDS"
ps_keep_dir <- "complete_demo_sub_2012_2020_noRTX_ps.RDS"

add_transform_var <- TRUE
trim <- FALSE
impute_subtype <- TRUE
Chen <- TRUE
share_patient <- TRUE
share_patient_num <- t1$resSS$ATE_object$patient_id_keep


date_before = FALSE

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


if(exclude_rituximab == F){
  source(here("Code", "step2_causal", "f_SS_DR_mean_chen_wRTX_v3.R"))
  source(here("Code", "step2_causal", "f_table_baseline_wRTX.R"))
}else{
  source(here("Code", "step2_causal", "f_SS_DR_mean_chen_v3.R")) #_chen
}

# Load input data
input_filename <- here("Data", "cohort", paste0("causal_cohort_dict_complete_demo_", evaluation_yrs, "yr_baseline_mean_adjusted.RDS"))
load(input_filename)
target_cohort = cohort
if(is.null(target_cohort)){
  target_cohort=input_data
}

input_data <- input_data %>% filter(PATIENT_NUM %in% target_cohort$PATIENT_NUM)

if(share_patient == T & exclude_rituximab == T){
  input_data <- input_data %>% filter(PATIENT_NUM %in% share_patient_num)
}else if(share_patient == T & exclude_rituximab == F){
  rtx_patient <- input_data%>%filter(treatment_desc == "RITUXIMAB")%>%select(PATIENT_NUM)%>%unlist(.)
  input_data <- input_data %>% filter(PATIENT_NUM %in% c(share_patient_num,rtx_patient))
}

print(paste("dimension of input data is", dim(input_data)))

if(!grepl("subtype", file_key)){
  input_data$subtype <- NULL
}

message("Before input, make sure it contains columns: PATIENT_NUM, treatment_desc, A, outcome, first_treatment_month (calendar date), list of variables for W, and baseline covariates, all in numeric or binary form.")

if (outcome == "PostDMT_edss") {
  true_outcome_edss <- input_data$PostDMT_edss
  true_outcome_edss[true_outcome_edss < threshold_edss] <- 0
  true_outcome_edss[true_outcome_edss >= threshold_edss] <- 1
  input_data$outcome <- true_outcome_edss
  input_data[[outcome]] <- NULL
}

# transform counts into log-counts
input_data <- input_data %>%
  select(-relative_calendar_yrs)%>%
  mutate(across(all_of(c("Disease_Duration", "Utilization_EHR", "Utilization_NLP", feature_set3)), ~ log(. + 1))) %>% #"relative_calendar_yrs",
  mutate(Age_at_DMT_Initiation = log(Age_at_DMT_Initiation))%>%
  mutate(rtx_indx =  as.numeric(treatment_desc == "RITUXIMAB"))%>%
  as.data.frame()

if (add_transform_var == TRUE) {
  
  op_mat <- NULL  # Placeholder for transformation variables
  
  # Define initial interaction pairs
  interaction_pairs_1 <- c("PreDMT_ensemble_edss", 
                           "subject_sex_ch", 
                           "Age_at_DMT_Initiation", 
                           "White_NonHispanic", 
                           "subtype")
  
  # Remove "subtype" if not in file_key
  if (!grepl("subtype", file_key)) {
    interaction_pairs_1 <- setdiff(interaction_pairs_1, "subtype")
  }
  
  # Function to generate interaction pairs and transform variables
  generate_transformed_data <- function(input_vars) {
    combinations <- expand.grid(input_vars, input_vars) %>%
      filter(Var1 != Var2)
    interaction_pairs <- split(combinations, seq(nrow(combinations)))
    transform_var(input_data, op_mat, interaction_pairs)
  }
  
  # Generate transformed data
  add_transform_X_oc <- generate_transformed_data(interaction_pairs_1)
  
  ## Add "rtx_indx" to interaction pairs and repeat transformation
  # interaction_pairs_1 <- c("rtx_indx", interaction_pairs_1)
  add_transform_X_ps <- generate_transformed_data(interaction_pairs_1)
  
} else {
  add_transform_X_ps <- NULL
  add_transform_X_oc <- NULL
}

# filter out rtx for no rtx case
if(exclude_rituximab == TRUE){
  add_transform_X_ps <- add_transform_X_ps[, !grepl("rtx", colnames(add_transform_X_ps))]
  add_transform_X_oc <- add_transform_X_oc[, !grepl("rtx", colnames(add_transform_X_oc))]
  input_data <- input_data[, !grepl("rtx", colnames(input_data))]
}

add_transform_X <- list(add_transform_X_ps=add_transform_X_ps, add_transform_X_oc=add_transform_X_oc)

# Create analytic object
surrogate_variables_ls <- c("PostDMT_ensemble_edss", "PostDMT_ensemble_pdds")
delete_variables_ls <- c("binary_PreDMT_pdds_ensemble","binary_PreDMT_edss_ensemble","PreDMT_edss","PreDMT_pdds",
                         "PostDMT_pdds")

analytic_object <- create_analytic_object(input_data, SS = TRUE, surrogate_variables_ls = surrogate_variables_ls, delete_variables_ls = delete_variables_ls)

# Select lambda
lambda.min <- c(PS_lambda, OR_lambda, CR_lambda) # select_lambda_PS(analytic_object, nfold = 5)

if(!is.null(load_model_dir)){
  if(length(load_model_dir)==2){
    load_model_dir<-c(here("Results", results_subdir,"Models",load_model_dir[1]), here("Results", results_subdir,"Models",load_model_dir[2]))
  }else if(length(load_model_dir)==4){
    load_model_dir<-c(here("Results", results_subdir,"Models",load_model_dir[1]), here("Results", results_subdir,"Models",load_model_dir[2]), here("Results", results_subdir,"Models",load_model_dir[3]), here("Results", results_subdir,"Models",load_model_dir[4]))
  }
}

PS_dir<-here("Results", results_subdir, "Models", PS_dir)
OR_dir<-c(here("Results", results_subdir, "Models", OR_dir[1]),
          here("Results", results_subdir, "Models", OR_dir[2]))
CR_dir<-here("Results", results_subdir, "Models", CR_dir)
if(!is.null(Sstat_dir) & !is.null(ps_keep_dir)){
  Sstat_dir <- here("Results", results_subdir, "Models", Sstat_dir)
  ps_keep_dir <- here("Results", results_subdir, "Models", ps_keep_dir)
  save_model_dir<-c(PS_dir, OR_dir, CR_dir, Sstat_dir, ps_keep_dir)
}else{
  save_model_dir<-c(PS_dir, OR_dir, CR_dir)
}

if(exclude_rituximab == F){
  keep_set<-c("subject_sex_ch","Age_at_DMT_Initiation","Disease_Duration","White_NonHispanic","Utilization_EHR","PreDMT_ensemble_edss","PreDMT_ensemble_pdds","C0036605", #"rtx_indx",
              "PheCode:335","C0231170","C0043143","C0679575","C0024485")
}else{
  keep_set<-c("subject_sex_ch","Age_at_DMT_Initiation","Disease_Duration","White_NonHispanic","Utilization_EHR","PreDMT_ensemble_edss","PreDMT_ensemble_pdds","C0036605",
              "PheCode:335","C0231170","C0043143","C0679575","C0024485")
}

which_keep_patients <- which(analytic_object$PATIENT_NUM %in% share_patient_num)

source(here("Code","step2_causal","f_SS_DR_mean_chen_wRTX_v4.R"))

SS <- TRUE
trim <- TRUE

ATE_object <- SS_DR_mean(
  analytic_object, # list of object: PATIENT_NUM, treatment_desc, X, A, W
  .outcome = "outcome",
  pweights = rep(1, nrow(analytic_object$X)),
  add_transform_X = add_transform_X, # add_transform_X
  PS.model = "adalasso",
  load_model_dir = load_model_dir,
  trim = trim,
  SS = SS, # semi-supervised
  lambda.min.no.RTX = lambda.min.no.RTX,
  lambda.min = lambda.min,
  save_model_dir = save_model_dir,
  keep_set = keep_set,
  which_keep_patients = which_keep_patients
)

baseline_output_dir <- here("Results", results_subdir, "Baseline")
table_versions <- c("unbal_A", "bal_A") # "unbal_A", "unbal_Y", "bal_A", "bal_Y"

for (table_choice in table_versions) {
  if(grepl("A",table_choice)){
    table_input_data = ATE_object$input_data$A
  }else{
    table_input_data = ATE_object$input_data$Y
  }
  
  table_baseline(
    input_data = table_input_data,
    dict_cohort = dict_subset,
    A = ATE_object$A,
    Y = ATE_object$Y,
    pwA12 = ATE_object$pwA12,
    pwA0 = ATE_object$pwA0,
    EY = ATE_object$EY,
    version = paste0(file_key,"_",evaluation_yrs,"yrs"),
    tab_dir = baseline_output_dir,
    table_choice = table_choice
  )
} 

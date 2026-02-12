# Load required packages
.libPaths("/home/feh370/R-4.3.1/library")

if ("pacman" %in% installed.packages()[, 1]) {
  library(pacman)
} else {
  install.packages("pacman")
  library(pacman)
}

pacman::p_load(here, dplyr, PRROC, pROC)

select <- dplyr::select # Resolve conflict with MASS ridge function
summarize <- dplyr::summarize # Resolve conflict with Hmisc
union <- dplyr::union # Silent conflict with lubridate
`%nin%` <- Negate(`%in%`)

# Source required scripts
source(here("Code", "step2_causal", "f_adalasso.R"))
source(here("Code", "step2_causal", "f_transform_var.R"))
source(here("Code", "step2_causal", "f_other_func.R"))
source(here("Code", "step2_causal", "f_create_analytic_object.R"))
source(here("Code", "step2_causal", "f_select_lambda.R"))
source(here("Code", "step2_causal", "f_table_baseline.R"))
source(here("Code","step2_causal","f_orthogonalize.R"))
source(here("Code","step2_causal","f_balance_baseline_warning.R"))

seed <- 12345
results_subdir <- "BCD_NTZ_0525"
evaluation_yrs <- 2
outcome <- "PostDMT_edss"
n_bootstrap <- 0

file1 = "cohort_bcd_complete_demo_sub_2006_2020.csv"
file2 = "cohort_ntz_complete_demo_sub_2006_2020.csv"
file_key = "complete_demo_sub_2012_2020_wRTX"
start_date = "2012-01-01"
exclude_rituximab = FALSE
outcome = outcome
lambda.min.no.RTX = NULL # 0.077,0.0501
PS_lambda = 1.0 # 0.1
OR_lambda = c(0.8,0.15) #0.4,0.5
CR_lambda = 0.003 # 10
load_model_dir = c("complete_demo_sub_2012_2020_noRTX_PS_fit.RDS","complete_demo_sub_2012_2020_noRTX_OR_fit1.RDS","complete_demo_sub_2012_2020_noRTX_S_summary_stat.RDS","complete_demo_sub_2012_2020_noRTX_ps.RDS")
PS_dir = "complete_demo_sub_2012_2020_wRTX_PS_fit.RDS"
OR_dir = c("complete_demo_sub_2012_2020_wRTX_OR_fit1.RDS",
           "complete_demo_sub_2012_2020_wRTX_OR_fit2.RDS")
CR_dir = "complete_demo_sub_2012_2020_wRTX_CR_fit.RDS"
Sstat_dir = "complete_demo_sub_2012_2020_noRTX_S_summary_stat.RDS"
ps_keep_dir = "complete_demo_sub_2012_2020_noRTX_ps.RDS"
results_subdir = results_subdir
n_bootstrap = n_bootstrap
evaluation_yrs = evaluation_yrs
add_transform_var = T
seed = seed
trim = T
impute_subtype = T
Chen = T
share_patient=T
share_patient_num=t1$resSS$ATE_object$patient_id_keep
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

# Load input data
input_filename <- here("Data", "cohort", paste0("causal_cohort_dict_complete_demo_", evaluation_yrs, "yr_baseline_mean_adjusted.RDS"))
load(input_filename)

target_cohort = cohort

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

# cohort_setting <- list(c("(0) total number of patients in current cohort",dim(input_data)[1]),
#                        c("(1a) labeled number is",length(which(!is.na(input_data$outcome)))))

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


set.seed(seed)
dict_subset <- dict_cohort[dict_cohort$code %in% colnames(analytic_object$X), ]

baseline_output_dir <- here("Results", results_subdir, "Exploratory")
table_choice <- "unbal_A"
table_input_data = analytic_object$X

source(here("Code", "step2_causal", "f_table_baseline_wRTX_exploration_table.R")) 

table_baseline(
  input_data = table_input_data,
  dict_cohort = dict_subset,
  A = input_data$A,
  Y = input_data$outcome,
  pwA12 = 1,
  pwA0 = 1,
  EY = 1,
  version = paste0(file_key,"_",evaluation_yrs,"yrs"),
  tab_dir = baseline_output_dir,
  table_choice = table_choice
)

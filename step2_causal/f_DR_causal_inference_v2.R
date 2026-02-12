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
if(cate == T){
  source(here("Code", "step2_causal", "f_SS_DR_mean_chen_cate.R")) #_chen
  source(here("Code", "step2_causal", "f_SS_DR_mean_boot_chen_cate.R")) #_chen
}else{
  source(here("Code", "step2_causal", "f_SS_DR_mean_chen_v3.R")) #_chen
  source(here("Code", "step2_causal", "f_SS_DR_mean_boot_chen_v3.R")) #_chen
}

DR_causal_inference <- function(file_key = "rrms", exclude_rituximab = F, evaluation_yrs = 2, outcome = "PostDMT_edss", target_cohort = NULL, 
                                lambda.min.no.RTX = NULL,
                                PS_lambda = 3, OR_lambda = 3, CR_lambda = 3, 
                                load_model_dir = NULL,
                                PS_dir = NULL, OR_dir = NULL, CR_dir  = NULL, Sstat_dir = NULL, ps_keep_dir = NULL,
                                results_subdir = "BCD_NTZ_0916",
                                SS=TRUE, n_bootstrap=0, add_transform_var=FALSE, seed = 0, trim=F, Chen=F, share_patient=FALSE, share_patient_num=NULL) {
  if(exclude_rituximab == F){
    source(here("Code", "step2_causal", "f_SS_DR_mean_chen_wRTX_v4.R"))
    source(here("Code", "step2_causal", "f_table_baseline_wRTX_v4.R")) # If we want to generate heterogeneity table, use "f_table_baseline_wRTX_exploration_table.R" instead.
  }else{
    source(here("Code", "step2_causal", "f_SS_DR_mean_chen_v3.R")) #_chen
  }
  
  # Load input data
  input_filename <- here("Data", "cohort", paste0("causal_cohort_dict_complete_demo_", evaluation_yrs, "yr_baseline_mean_adjusted.RDS"))
  load(input_filename)
  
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
  
  # Estimate ATE
  if(exclude_rituximab == F){
    which_keep_patients <- which(analytic_object$PATIENT_NUM %in% share_patient_num)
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
  }else{
    ATE_object <- SS_DR_mean(
      analytic_object, # list of object: PATIENT_NUM, treatment_desc, X, A, W
      .outcome = "outcome",
      pweights = rep(1, nrow(analytic_object$X)),
      add_transform_X = add_transform_X, # add_transform_X
      PS.model = "adalasso",
      load_model_dir = load_model_dir,
      trim = trim,
      SS = SS, # semi-supervised
      lambda.min = lambda.min,
      save_model_dir = save_model_dir,
      keep_set = keep_set
    )
  }
  
  final_cohort <- input_data[ATE_object$keep_untrim_index,]
  final_cohort$Age_at_DMT_Initiation = exp(final_cohort$Age_at_DMT_Initiation)
  final_cohort$Disease_Duration = exp(final_cohort$Disease_Duration)-1
  print(paste("female:",sum(final_cohort$subject_sex_ch)))
  print(paste("Age_at_DMT_Initiation",median(final_cohort$Age_at_DMT_Initiation)))
  print(summary(final_cohort$Age_at_DMT_Initiation))
  print(paste("ethnicity",sum(final_cohort$White_NonHispanic)))
  print(paste("duration",median(final_cohort$Disease_Duration)))
  print(summary(final_cohort$Disease_Duration))
  print(paste("EDSS",median(final_cohort$PreDMT_ensemble_edss)))
  print(summary(final_cohort$PreDMT_ensemble_edss))
  
  if(SS == T){
    
    set.seed(seed)
    
    # Create baseline tables
    colnames(ATE_object$input_data$A)<-gsub("PheCode.", "PheCode:", colnames(ATE_object$input_data$A))
    colnames(ATE_object$input_data$A)<-gsub("RXNORM.", "RXNORM:", colnames(ATE_object$input_data$A))
    colnames(ATE_object$input_data$A)<-gsub("CCS.", "CCS:", colnames(ATE_object$input_data$A))
    colnames(ATE_object$input_data$A)<-gsub("LOINC.", "LOINC:", colnames(ATE_object$input_data$A))
    
    colnames(ATE_object$input_data$Y)<-gsub("PheCode.", "PheCode:", colnames(ATE_object$input_data$Y))
    colnames(ATE_object$input_data$Y)<-gsub("RXNORM.", "RXNORM:", colnames(ATE_object$input_data$Y))
    colnames(ATE_object$input_data$Y)<-gsub("CCS.", "CCS:", colnames(ATE_object$input_data$Y))
    colnames(ATE_object$input_data$Y)<-gsub("LOINC.", "LOINC:", colnames(ATE_object$input_data$Y))
    
    dict_subset <- dict_cohort[dict_cohort$code %in% colnames(ATE_object$input_data$A), ]
    
    # # Warning of unbalanced baseline
    # bool_unbalance_baseline<-balance_baseline_warning(
    #   input_data = ATE_object$input_data$A,
    #   dict_cohort = dict_subset,
    #   keep_set = keep_set,
    #   A = ATE_object$A,
    #   pwA1 = ATE_object$pwA1)
    # print(paste("bool_unbalance_baseline",bool_unbalance_baseline))
    # if(bool_unbalance_baseline == T & substr(file_key,1,4) != "rrms"){
    #   stop("Unbalanced baseline covariates detected! Program execution has been terminated.")
    # }
    
    baseline_output_dir <- here("Results", results_subdir, "Baseline")
    table_versions <- c("unbal_A", "bal_A") # "unbal_A", "unbal_Y", "bal_A", "bal_Y"
    
    for (table_choice in table_versions) {
      if(grepl("A",table_choice)){
        table_input_data = ATE_object$input_data$A
      }else{
        table_input_data = ATE_object$input_data$Y
      }
      print(paste("exclude_rituximab",exclude_rituximab))
      if(!exclude_rituximab){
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
      }else{
        table_baseline(
          input_data = table_input_data,
          dict_cohort = dict_subset,
          A = ATE_object$A,
          Y = ATE_object$Y,
          pwA1 = ATE_object$pwA1,
          EY = ATE_object$EY,
          version = paste0(file_key,"_",evaluation_yrs,"yrs"),
          tab_dir = baseline_output_dir,
          table_choice = table_choice
        )
      }
    } 
  }

    save(ATE_object,file = here("Results", results_subdir, "ATE", paste0("causal_cohort_",file_key,"_",evaluation_yrs, "yr_ATE_SS",as.numeric(SS),".RData")))
    
    if(SS==F){
      return(list(ATE_object=ATE_object,
                  n_control=ATE_object$n_control,
                  n_treat=ATE_object$n_treat))
    }else{
      return(list(ATE_object=ATE_object,
                  n_control=ATE_object$n_control,
                  n_treat=ATE_object$n_treat))
    }
  
  
}

# Example usage:
# create_analytic_object_function(file_key = "rrms", evaluation_yrs = 2, outcome = "PostDMT_edss", OR_lambda = 3, CR_lambda = 3, results_subdir = "BCD_NTZ_0916")

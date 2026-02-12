
.libPaths("/home/feh370/R-4.3.1/library")
# Library Loading ####
# including installation if not installed 
if("pacman" %in% installed.packages()[,1]){
  library(pacman)
}else{
  install.packages("pacman")
  library(pacman)
}

pacman::p_load(sparsegl, ggplot2, weights, Ecume
               , lubridate
               , stringr
               , here)


source(here("Code", "step2_causal", "util", "utility.R"))
source(here("Code", "step2_causal", "util", "table_cell.R"))

balance_baseline_warning <- function(input_data, dict_cohort, keep_set, A = NULL, pwA1 = NULL) {
  
  # transform back those baselines taken log(.)
  if("relative_calendar_yrs"%in%colnames(input_data)){
    input_data$relative_calendar_yrs = exp(input_data$relative_calendar_yrs)-1
  }
  input_data$Age_at_DMT_Initiation = exp(input_data$Age_at_DMT_Initiation)
  input_data$Disease_Duration = exp(input_data$Disease_Duration)-1
  
    tab_A_Balance <- data.frame(
      Var = dict_cohort$code,
      Description = dict_cohort$desc,
      IPW_A1 = 0, 
      IPW_A0 = 0, 
      IPW_Balance = 0
    )
    A <- as.numeric(A)
    A0 <- A == 0
    A1 <- A == 1
    
    ipwA <- A1 / pwA1 + A0 / (1 - pwA1)
    ipwA <- ipwA / mean(ipwA)
    ipwA1 <- 1 / pwA1[A1]
    ipwA1 <- ipwA1 / mean(ipwA1)
    ipwA0 <- 1 / (1 - pwA1[A0])
    ipwA0 <- ipwA0 / mean(ipwA0)
    
    for (i in 1:nrow(dict_cohort)) {
      ivar <- dict_cohort$code[i]
      var_vec <- c(unlist(input_data[, ivar]))
      
      if (all(var_vec %in% 0:1)) {
        tab_A_Balance$IPW_A1[i] <- wgt.cnt.rate(var_vec[A1], ipwA1)
        tab_A_Balance$IPW_A0[i] <- wgt.cnt.rate(var_vec[A0], ipwA0)
        tab_A_Balance$IPW_Balance[i] <- wtd.chi.sq(A, var_vec, weight = ipwA)["p.value"]
      } else {
        tab_A_Balance$IPW_A1[i] <- wgt.mean.sd(var_vec[A1], ipwA1, digits = 2)
        tab_A_Balance$IPW_A0[i] <- wgt.mean.sd(var_vec[A0], ipwA0, digits = 2)
        tab_A_Balance$IPW_Balance[i] <- ks_test(var_vec[A1], var_vec[A0], w_x = ipwA1, w_y = ipwA0)[["p.value"]]
      }
    
    }

    #tab_A_Balance$IPW_Balance <- pval(tab_A_Balance$IPW_Balance)
    tab_A_Balance_selected <- tab_A_Balance%>%filter(Var%in%keep_set)
    tab_A_Balance_selected$IPW_Balance <- as.numeric(tab_A_Balance_selected$IPW_Balance)
    # Check for conversion issues
    if (any(is.na(tab_A_Balance_selected$IPW_Balance))) {
      stop("The column 'IPW_Balance' contains non-numeric values that could not be converted.")
    }
    bool_unbalance_baseline<-FALSE
    # Check the condition
    if (any(tab_A_Balance_selected$IPW_Balance <= 0.05, na.rm = TRUE)) {
      bool_unbalance_baseline<-TRUE
    }
    
    return(bool_unbalance_baseline)
}

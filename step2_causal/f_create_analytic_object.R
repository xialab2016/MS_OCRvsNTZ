

create_analytic_object <- function(input_data, indx = NULL, SS = FALSE, surrogate_variables_ls = c(), delete_variables_ls = c()) {
  
  analytic_object <- list()
  
  if (is.null(indx)) {
    indx <- 1:nrow(input_data)
  }
  
  analytic_object$PATIENT_NUM <- input_data$PATIENT_NUM[indx]
  analytic_object$treatment_desc<-input_data$treatment_desc[indx]
  analytic_object$A <- input_data$A[indx]
  analytic_object$first_treatment_month <- input_data$first_treatment_month[indx]
  
  analytic_object$X <- input_data[indx, ] %>%
    select(-c("PATIENT_NUM","treatment_desc", "A", "first_treatment_month","outcome", all_of(surrogate_variables_ls), all_of(delete_variables_ls)))
  
  analytic_object$outcome <- input_data$outcome[indx]
  
  if (SS == TRUE) {
    analytic_object$W <- input_data[indx, ] %>%
      select(all_of(surrogate_variables_ls))  
  }
  
  return(analytic_object)
}

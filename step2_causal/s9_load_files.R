# EDSS Causal
### Amiee_Huang

# Note that the following file is same as here("Code","step1_precausal_imputation","s4_load_files.R")

# Only load data-related external files once for all codes in this folder,
# It is allowed to load external dict in other files, not necessarily in this one.
# If Quality_Check == TRUE, we need to shift t0 to right
Quality_Check=FALSE

.libPaths("/home/feh370/R-4.3.1/library")
setwd("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/")
library(here)
# library(np)
library(dplyr)
library(readr)
library(arrow)
library(ggplot2)

select <- dplyr::select # Resolve conflict with MASS ridge function
summarize <- dplyr::summarize # Resolve conflict with Hmisc
union = dplyr::union # silent conflict with lubridate
`%nin%` <- Negate(`%in%`)

# source(here("Code","Data_and_Benchmark", "setup.R"))
share_dir<-"/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/00SHARE_created"

source(here(share_dir,"Code/s6_load_data_from_created.R")) #all_ehr_cleaned_ms,all_nlp_cleaned_ms,ms_drug_dict,MS_t0
source(here(share_dir,"Code/s0_load_packages.R")) 
source(here(share_dir,"Code/s2_load_files.R"))
set.seed(0)
ehr_raw <- all_ehr_cleaned_ms
NLP_raw <- all_nlp_cleaned_ms

rm(age,all_ehr_cleaned_ms,all_nlp_cleaned_ms,demo,df_all_patient,ms_patient_t0,ms_treatment_all,relapse,test,treatment,treatment_tmp)

if (Quality_Check == TRUE){
  rm(MS_t0)
  source(here("Code","step4_qc","qc1_cohort_construction.R"))
  source(here("Code","step4_qc","qc2_cohort_reconstruction.R")) # align_reference_data
  
  
  # ehr_raw, NLP_raw
  ehr_raw_tmp<-ehr_raw%>%filter(PATIENT_NUM%in%align_reference_data$PATIENT_NUM)%>%
    left_join(align_reference_data[,c("PATIENT_NUM","reference_t0")],by="PATIENT_NUM")%>%
    mutate(months_since_t0 = months_since_t0 - reference_t0)
  
  NLP_raw_tmp<-NLP_raw%>%filter(PATIENT_NUM%in%align_reference_data$PATIENT_NUM)%>%
    left_join(align_reference_data[,c("PATIENT_NUM","reference_t0")],by="PATIENT_NUM")%>%
    mutate(months_since_t0 = months_since_t0 - reference_t0)
  
  # visit
  visit_tmp<-visit%>%filter(PATIENT_NUM%in%align_reference_data$PATIENT_NUM)%>%
    left_join(align_reference_data[,c("PATIENT_NUM","reference_t0")],by="PATIENT_NUM")%>%
    mutate(days_since_t0 = days_since_t0 - reference_t0*30)
  
  
  ehr_raw<-ehr_raw_tmp
  NLP_raw<-NLP_raw_tmp
  visit<-visit_tmp
  rm(ehr_raw_tmp,NLP_raw_tmp,visit_tmp)
  
}
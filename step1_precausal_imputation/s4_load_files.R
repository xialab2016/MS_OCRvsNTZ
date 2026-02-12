# EDSS Causal
### Amiee_Huang

# Only load data-related external files once for all codes in this folder,
# It is allowed to load external dict in other files, not necessarily in this one.
# If Quality_Check == TRUE, we need to shift t0 to right
Quality_Check=FALSE

.libPaths("/home/feh370/R-4.3.1/library")
if("pacman" %in% installed.packages()[,1]){
  library(pacman)
}else{
  install.packages("pacman")
  library(pacman)
}

pacman::p_load(here,dplyr,readr,arrow,ggplot2)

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

pull_dir<-"/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/00SHARE_pulls"
demo_ehr<-read_csv(here(pull_dir,"MS_EHR_demographics.csv"))%>%
  mutate(PATIENT_NUM=PatientNum)%>%
  mutate(is.registry=as.numeric(PATIENT_NUM%in%unique(visit$PATIENT_NUM)))%>% 
  mutate(female_gender = 
           as.factor(
             case_when(Gender_Legal_Sex %in% c("1", "Female") ~ "F"
                       , Gender_Legal_Sex %in% c("2", "Male") ~ "M"
                       , T ~ NA_character_)
           )
         , white_race = 
           case_when(Race1 == "White" ~ 1
                     , !is.na(Race1) ~ 0)
         , nonhispanic_ethnicity  = 
           case_when(
             Ethnic_Group == "HISPANIC" ~ 0
             , !is.na(Ethnic_Group) ~ 1
           )
  ) %>% 
  rowwise() %>% 
  mutate(White_NonHispanic = white_race*nonhispanic_ethnicity) %>% 
  select(PATIENT_NUM,white_race,age_at_t0,age_at_death,nonhispanic_ethnicity, White_NonHispanic, subject_sex_ch = female_gender)

demo_cohort <- demo_ehr %>% filter(PATIENT_NUM %in% c(ehr_patients$PATIENT_NUM))

rm(age,all_ehr_cleaned_ms,all_nlp_cleaned_ms,df_all_patient,ms_patient_t0,MS_t0,ms_treatment_all,relapse,test,treatment,treatment_tmp)

if (Quality_Check == TRUE){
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
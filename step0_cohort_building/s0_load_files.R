# EDSS Causal
### Amiee_Huang

# Only load external files once for all codes in this folder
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
source(here("Code","step0_cohort_building","f_summarize_progression.R"))
source(here(share_dir,"Code/s2_load_files.R"))
set.seed(0)
ehr_raw <- all_ehr_cleaned_ms
NLP_raw <- all_nlp_cleaned_ms

pull_dir<-"/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/00SHARE_pulls"
demo_ehr<-read_csv(here(pull_dir,"MS_EHR_demographics.csv"))%>%
  mutate(PATIENT_NUM=PatientNum)%>%
  mutate(is.registry=as.numeric(PATIENT_NUM%in%demo$PATIENT_NUM))%>% 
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

registry_patients <- unique(visit$PATIENT_NUM)

rm(all_ehr_cleaned_ms,all_nlp_cleaned_ms,treatment,ms_patient_t0,test)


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
    
  # df_all_patient
  df_all_patient_tmp<-df_all_patient%>%filter(PATIENT_NUM%in%align_reference_data$PATIENT_NUM)%>%
    left_join(align_reference_data[,c("PATIENT_NUM","reference_t0")],by="PATIENT_NUM")%>%
    select(PATIENT_NUM,id_participant.x,month,subtype,subtype_desc,reference_t0,YOB)%>%
    mutate(
      id_participant=id_participant.x,
      month=month-reference_t0
    )%>%
    select(-id_participant.x)
    
  # demo_cohort
  MS_t0<-MS_t0%>%mutate(PATIENT_NUM=PatientNum)%>%select(-PatientNum)

  demo_tmp <- demo_cohort %>%
    filter(PATIENT_NUM %in% align_reference_data$PATIENT_NUM) %>%
    left_join(align_reference_data[, c("PATIENT_NUM", "reference_t0", "MS_t0", "DMT_Initialization", "First_EHR_Encounter_to_DMT_Initialization")], by = "PATIENT_NUM") %>%
    left_join(MS_t0, by = "PATIENT_NUM") %>%
    mutate(
      t0 = as.numeric(format(t0, "%Y")),
      YOB_approx = floor(t0 - age_at_t0)  # Calculate YOB_approx
    ) %>%
    left_join(df_all_patient_tmp[, c("PATIENT_NUM", "YOB")], by = "PATIENT_NUM") %>%
    mutate(
      YOB_diff = abs(YOB - YOB_approx)  # Calculate YOB_diff
    ) %>%
    { print(c("Number of patients with YOB difference greater than 2:", n_distinct(.$PATIENT_NUM[.$YOB_diff > 2]))); . } 

  demo_tmp$YOB_date <- ifelse(is.na(demo_tmp$YOB_approx), as.Date(NA), ymd(paste0(demo_tmp$YOB_approx, "-01-01")))
  demo_tmp$age_at_t0 <- ifelse(is.na(demo_tmp$YOB_date) | is.na(demo_tmp$MS_t0), NA, time_length(interval(demo_tmp$YOB_date, demo_tmp$MS_t0), "years"))
  demo_tmp$Disease_Duration <- ifelse(is.na(demo_tmp$MS_t0) | is.na(demo_tmp$DMT_Initialization), NA, time_length(interval(demo_tmp$MS_t0, demo_tmp$DMT_Initialization), "years"))
  
  demo_tmp<-demo_tmp %>%
    select(-c("YOB_date", "YOB", "YOB_approx", "YOB_diff"))
  
  # ms_treatment_all
  ms_treatment_all_tmp<-ms_treatment_all%>%filter(PATIENT_NUM%in%align_reference_data$PATIENT_NUM)%>%
    filter(document=="codified")%>%
    mutate(PATIENT_NUM=as.numeric(PATIENT_NUM))%>%
    left_join(align_reference_data[,c("PATIENT_NUM","reference_t0")],by="PATIENT_NUM")%>%
    mutate(
      treatment_start_month=treatment_start_month-reference_t0,
      treatment_end_month=treatment_end_month-reference_t0,
      treatment_record_month=treatment_record_month-reference_t0
    )
  
  ehr_raw<-ehr_raw_tmp
  NLP_raw<-NLP_raw_tmp
  df_all_patient<-df_all_patient_tmp
  demo_cohort<-demo_tmp
  ms_treatment_all<-ms_treatment_all_tmp
  rm(MS_t0)
  rm(ehr_raw_tmp,NLP_raw_tmp,df_all_patient_tmp,demo_tmp,ms_treatment_all_tmp)
}
  
  
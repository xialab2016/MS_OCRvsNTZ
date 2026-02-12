# Data_preparation: baseline and outcome (imputed & raw)
## Modified by Amiee
## You need to run s9_load_files.R first before running this file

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

share_dir<-"/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/00SHARE_created"
.results_subdir <- "BCD_NTZ_1028"
version<-"v1"
.month <- .month_subtype <- 24
subtype_cutoff<-0.63
code_dir <- "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS"

source(here(share_dir,"Code/s6_load_data_from_created.R")) #all_ehr_cleaned_ms,all_nlp_cleaned_ms,ms_drug_dict,MS_t0

imputed_subtype_emsemble<-readRDS(here(code_dir,"Results",.results_subdir,"Ensemble_result","subtype",
                                       paste0("subtype_",.month_subtype,".RDS")))%>%
  mutate(PATIENT_NUM=ID,impute_subtype_ensemble=ensemble_pred)%>%
  select(PATIENT_NUM,impute_subtype_ensemble)

registry_patients<-unique(visit$PATIENT_NUM)[unique(visit$PATIENT_NUM)%in%imputed_subtype_emsemble$PATIENT_NUM]

cohort_ntz_complete_demo_sub_2006_2020<-read_csv(here("Data","cohort","cohort_ntz_complete_demo_sub_2006_2020.csv")) %>% 
  left_join(read_csv(here("Data","cohort","cohort_ntz_subtype.csv"))[,c("PATIENT_NUM","subtype")],
            by="PATIENT_NUM")%>%left_join(imputed_subtype_emsemble,by="PATIENT_NUM") %>%
            mutate(subtype = as.numeric(subtype=="1"),
              impute_subtype = as.numeric(impute_subtype_ensemble>subtype_cutoff))%>%
            select(-impute_subtype_ensemble)%>%
            mutate(impute_subtype=coalesce(subtype,impute_subtype))%>%
            select(-subtype)
cohort_bcd_complete_demo_sub_2006_2020<-read_csv(here("Data","cohort","cohort_bcd_complete_demo_sub_2006_2020.csv")) %>% 
  left_join(read_csv(here("Data","cohort","cohort_bcd_subtype.csv"))[,c("PATIENT_NUM","subtype")],
            by="PATIENT_NUM")%>%left_join(imputed_subtype_emsemble,by="PATIENT_NUM") %>%
            mutate(subtype = as.numeric(subtype=="1"),
                   impute_subtype = as.numeric(impute_subtype_ensemble>subtype_cutoff))%>%
            select(-impute_subtype_ensemble)%>%
            mutate(impute_subtype=coalesce(subtype,impute_subtype))%>%
            select(-subtype)

cohort_ntz_complete_demo_sub_2012_2020 <- cohort_ntz_complete_demo_sub_2006_2020%>%filter(treatment_start_month>=as.Date("2012-01-01"))
cohort_bcd_complete_demo_sub_2012_2020 <- cohort_bcd_complete_demo_sub_2006_2020%>%filter(treatment_start_month>=as.Date("2012-01-01"))

cohort_ntz_complete_demo_sub_2012_2020_registry<-cohort_ntz_complete_demo_sub_2012_2020%>%filter(PATIENT_NUM%in%registry_patients)
cohort_bcd_complete_demo_sub_2012_2020_registry<-cohort_bcd_complete_demo_sub_2012_2020%>%filter(PATIENT_NUM%in%registry_patients)

cohort_steps_rrms <- rbind(data.frame(
                        list(
                          Step = c("(6a) 2012 and later (OCR)",
                                   "(6b) 2012 and later (NTZ)",
                                   "(6c) in registry (OCR)",
                                   "(6d) in registry (NTZ)"),
                          N = c(n_distinct(cohort_bcd_complete_demo_sub_2012_2020$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020$treatment_desc!="RITUXIMAB"]),
                                n_distinct(cohort_ntz_complete_demo_sub_2012_2020$PATIENT_NUM),
                                n_distinct(cohort_bcd_complete_demo_sub_2012_2020_registry$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_registry$treatment_desc!="RITUXIMAB"]),
                                n_distinct(cohort_ntz_complete_demo_sub_2012_2020_registry$PATIENT_NUM)
                          )
                        )
                      )
)

cohort_ntz_complete_demo_sub_2012_2020_rrms<-cohort_ntz_complete_demo_sub_2012_2020%>%filter(impute_subtype==1)
cohort_bcd_complete_demo_sub_2012_2020_rrms<-cohort_bcd_complete_demo_sub_2012_2020%>%filter(impute_subtype==1)

cohort_ntz_complete_demo_sub_2012_2020_rrms_registry<-cohort_ntz_complete_demo_sub_2012_2020_rrms%>%filter(PATIENT_NUM%in%registry_patients)
cohort_bcd_complete_demo_sub_2012_2020_rrms_registry<-cohort_bcd_complete_demo_sub_2012_2020_rrms%>%filter(PATIENT_NUM%in%registry_patients)

cohort_steps_rrms <- rbind(cohort_steps_rrms,data.frame(
  list(
    Step = c("(7a) Imputed RRMS (OCR)",
             "(7b) Imputed RRMS (NTZ)",
             "(7c) in registry (OCR)",
             "(7d) in registry (NTZ)"),
    N = c(n_distinct(cohort_bcd_complete_demo_sub_2012_2020_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_rrms$treatment_desc!="RITUXIMAB"]),
          n_distinct(cohort_ntz_complete_demo_sub_2012_2020_rrms$PATIENT_NUM),
          n_distinct(cohort_bcd_complete_demo_sub_2012_2020_rrms_registry$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_rrms_registry$treatment_desc!="RITUXIMAB"]),
          n_distinct(cohort_ntz_complete_demo_sub_2012_2020_rrms_registry$PATIENT_NUM)
    )
  )
)
)

cohort_bcd_complete_demo_sub_2012_2020_rrms_noRTX<-cohort_bcd_complete_demo_sub_2012_2020_rrms%>%filter(treatment_desc!="RITUXIMAB")

write.csv(cohort_bcd_complete_demo_sub_2006_2020,file=here("Data","cohort","cohort_bcd_complete_demo_sub_2006_2020.csv"),row.names = F)
write.csv(cohort_ntz_complete_demo_sub_2006_2020,file=here("Data","cohort","cohort_ntz_complete_demo_sub_2006_2020.csv"),row.names = F)

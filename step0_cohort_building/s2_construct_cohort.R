# EDSS Causal
### Amiee_Huang

# Prepare the cohort based on medication history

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

# To run this file, you have to run source(here("Code","step0_cohort_building", "s0_load_files.R")) first.

# # source(here("Code","Data_and_Benchmark", "setup.R"))
# share_dir<-"/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/00SHARE_created"
# 
# source(here(share_dir,"Code/s6_load_data_from_created.R")) #all_ehr_cleaned_ms,all_nlp_cleaned_ms,ms_drug_dict,MS_t0
# source(here(share_dir,"Code/s0_load_packages.R")) 
# source(here("Code","step0_cohort_building","f_summarize_progression.R"))
# source(here(share_dir,"Code/s2_load_files.R"))
# set.seed(0)
# ehr_raw <- all_ehr_cleaned_ms
# NLP_raw <- all_nlp_cleaned_ms

# constructing & filtering criteria
bcd_drug<-ms_drug_dict%>%filter(Treatment_Class == "B cell depletion")%>%filter(!is.na(code))%>%filter(GenericName!="INEBILIZUMAB-CDON")
ntz_drug<-ms_drug_dict%>%filter(Treatment_Class == "alpha4-integrin blocker")
other_higheff_drug<-ms_drug_dict%>%filter(Treatment_Eff=="high_eff")%>%
  filter(code%nin%c(bcd_drug$code,ntz_drug$code))%>%
  filter(!is.na(code)) # includes 2 chemo drugs as high_eff

# Note that "1" = RRMS

cohort_steps <- data.frame(list(Step = c("(0) Total MS Patients in EHR","(0) Total MS Patients in Reg"
)
, N=c(n_distinct(ehr_patients$PATIENT_NUM), n_distinct(ehr_patients$PATIENT_NUM[ehr_patients$PATIENT_NUM%in%registry_patients]))
)
)

cohort_all_treat<-ms_treatment_all%>%filter(document=="codified")%>%
                  filter(treatment%in%c(bcd_drug$code,ntz_drug$code,other_higheff_drug$code))%>%
                  mutate(PATIENT_NUM=as.numeric(PATIENT_NUM))%>%
                  filter(!(treatment_start_month<0&treatment_end_month<0))

cohort_ever_bcd_or_ntz_treat<-cohort_all_treat%>%filter(treatment%in%c(bcd_drug$code,ntz_drug$code))

cohort_steps <- rbind(cohort_steps
                      , data.frame(list(Step = c("(1) Ever bcd or ntz treated after first MS ICD code","(1) Ever bcd or ntz treated after first MS ICD code registry")
                      )
                      , N=c(n_distinct(cohort_ever_bcd_or_ntz_treat$PATIENT_NUM), n_distinct(cohort_ever_bcd_or_ntz_treat$PATIENT_NUM[cohort_ever_bcd_or_ntz_treat$PATIENT_NUM%in%registry_patients]))
                      ))

cohort_ever_bcd_or_ntz_treat_after_first_icd<-cohort_ever_bcd_or_ntz_treat

cohort_ever_bcd <- cohort_all_treat %>% filter(treatment%in%bcd_drug$code)
cohort_ever_ntz <- cohort_all_treat %>% filter(treatment%in%ntz_drug$code)

cohort_steps <- rbind(cohort_steps
                      , data.frame(list(Step = c("(2a) Ever bcd","(2b) Ever ntz")
                      )
                      , N=c(n_distinct(cohort_ever_bcd$PATIENT_NUM),n_distinct(cohort_ever_ntz$PATIENT_NUM))
                      ))

cohort_first_bcd <- cohort_all_treat %>%
                filter(PATIENT_NUM%in%unique(cohort_ever_bcd$PATIENT_NUM))%>%
                rowwise() %>%
                mutate(month = list(seq(from = treatment_start_month, to = treatment_end_month))) %>%
                unnest(month)

cohort_first_bcd_wide <- cohort_first_bcd %>%
                mutate(value = 1,rownumber = 1:nrow(cohort_first_bcd)) %>%
                select(-c(treatment,treatment_eff,treatment_class,document,
                          PATIENT_NUM,month)) %>%
                pivot_wider(names_from = treatment_desc, values_from = value, values_fill = 0)

cohort_first_bcd_wide <- cbind(cohort_first_bcd[,c("PATIENT_NUM","month")],
                                         cohort_first_bcd_wide%>%select(-rownumber))

cohort_first_bcd_final <- cohort_first_bcd_wide%>%
                filter(PATIENT_NUM%in%unique(cohort_ever_bcd$PATIENT_NUM))%>%
                arrange(PATIENT_NUM,month)%>%
                mutate(ever_bcd_treat=RITUXIMAB+OCRELIZUMAB,# No OFATUMUMAB is found from EHR
                       other_higheff=rowSums(across(c('NATALIZUMAB',other_higheff_drug$GenericName)),na.rm=T))%>%
                group_by(PATIENT_NUM) %>%
                mutate(first_treatment_index = min(which(ever_bcd_treat>0), na.rm = TRUE),
                       first_treatment_month = month[first_treatment_index])%>%
                filter(row_number() <= first_treatment_index)%>%
                group_by(PATIENT_NUM) %>%
                summarise(other_higheff=sum(other_higheff,na.rm = T),
                          first_treatment_index=first(first_treatment_index),
                          first_treatment_month=first(first_treatment_month))%>%
                filter(other_higheff==0)

cohort_first_bcd_treatment_desc<-cohort_first_bcd %>%
  filter(PATIENT_NUM %in% cohort_first_bcd_final$PATIENT_NUM) %>%
  arrange(PATIENT_NUM, treatment_start_month) %>%
  group_by(PATIENT_NUM) %>%
  slice_head(n = 1) %>%  # Using slice_head() instead of slice(1)
  ungroup()

cohort_first_bcd_final<-left_join(cohort_first_bcd_final,cohort_first_bcd_treatment_desc[,c("PATIENT_NUM","treatment_desc")],by="PATIENT_NUM")

cohort_first_ntz <- cohort_all_treat %>%
                              filter(PATIENT_NUM%in%unique(cohort_ever_ntz$PATIENT_NUM))%>%
                              select(-c(treatment_record_month)) %>%
                              rowwise() %>%
                              mutate(month = list(seq(from = treatment_start_month, to = treatment_end_month))) %>%
                              unnest(month)

cohort_first_ntz_wide <- cohort_first_ntz %>%
                              mutate(value = 1,rownumber = 1:nrow(cohort_first_ntz)) %>%
                              select(-c(treatment,treatment_eff,treatment_class,document,
                                        PATIENT_NUM,month)) %>%
                              pivot_wider(names_from = treatment_desc, values_from = value, values_fill = 0)

cohort_first_ntz_wide <- cbind(cohort_first_ntz[,c("PATIENT_NUM","month")],
                               cohort_first_ntz_wide%>%select(-rownumber))

cohort_first_ntz_final <- cohort_first_ntz_wide%>%
                              filter(PATIENT_NUM%in%unique(cohort_ever_ntz$PATIENT_NUM))%>%
                              arrange(PATIENT_NUM,month)%>%
                              mutate(ever_ntz_treat=NATALIZUMAB,
                                     other_higheff=rowSums(across(c('RITUXIMAB','OCRELIZUMAB',other_higheff_drug$GenericName)),na.rm=T))%>%
                              group_by(PATIENT_NUM) %>%
                              mutate(first_treatment_index = min(which(ever_ntz_treat>0), na.rm = TRUE),
                                     first_treatment_month = month[first_treatment_index])%>%
                              filter(row_number() <= first_treatment_index)%>%
                              group_by(PATIENT_NUM) %>%
                              summarise(other_higheff=sum(other_higheff,na.rm = T),
                                        first_treatment_index=first(first_treatment_index),
                                        first_treatment_month=first(first_treatment_month))%>%
                              filter(other_higheff==0)

cohort_first_ntz_treatment_desc<-cohort_first_ntz %>%
  filter(PATIENT_NUM %in% cohort_first_ntz_final$PATIENT_NUM) %>%
  arrange(PATIENT_NUM, treatment_start_month) %>%
  group_by(PATIENT_NUM) %>%
  slice_head(n = 1) %>%  # Using slice_head() instead of slice(1)
  ungroup()

cohort_first_ntz_final<-left_join(cohort_first_ntz_final,cohort_first_ntz_treatment_desc[,c("PATIENT_NUM","treatment_desc")],by="PATIENT_NUM")

cohort_steps <- rbind(cohort_steps
                      , data.frame(list(Step = c("(3a) No other high eff prior to first bcd treat","(3b) No other high eff prior to first ntz treat","registry bcd","registry ntz")
                      )
                      , N=c(n_distinct(cohort_first_bcd_final$PATIENT_NUM),n_distinct(cohort_first_ntz_final$PATIENT_NUM),
                            n_distinct(cohort_first_bcd_final$PATIENT_NUM[cohort_first_bcd_final$PATIENT_NUM%in%registry_patients]),
                            n_distinct(cohort_first_ntz_final$PATIENT_NUM[cohort_first_ntz_final$PATIENT_NUM%in%registry_patients]))
                      ))


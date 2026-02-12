# EDSS Causal
### Amiee_Huang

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

# Prepare the cohort by adding on demo & clinical features

# source(here("Code","step0_cohort_building", "s2_construct_cohort.R"))
# share_dir<-"/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/00SHARE_created"
# 
# source(here(share_dir,"Code/s2_load_files.R")) #all_ehr_cleaned_ms,all_nlp_cleaned_ms,ms_drug_dict,MS_t0

num_patient<-nrow(ehr_patients) # these are the MS patients at 90spec with any EHR codified or NLP codes

demo_clinical_fts_timefixed<-c("White_NonHispanic","subject_sex_ch") 
demo_clincal_fts_timeshifted<-c("age_at_t0")
demo_clincal_fts_special<-c("subtype") # take the closest at baseline

nlp_raw <- NLP_raw %>% mutate(feature_id=CUI) %>% select(-CUI)
clinic_followup_min <- rbind(ehr_raw,nlp_raw)%>%filter(PATIENT_NUM%in%c(cohort_first_bcd_final$PATIENT_NUM,cohort_first_ntz_final$PATIENT_NUM))%>%
                   arrange(PATIENT_NUM,months_since_t0)%>%
                   group_by(PATIENT_NUM)%>%
                   slice_head(n=1)%>% 
                   mutate(first_ehr_encounter_month=months_since_t0)%>%
                   select(PATIENT_NUM,first_ehr_encounter_month)

clinic_followup_max <- rbind(ehr_raw,nlp_raw)%>%filter(PATIENT_NUM%in%c(cohort_first_bcd_final$PATIENT_NUM,cohort_first_ntz_final$PATIENT_NUM))%>%
                    arrange(PATIENT_NUM,desc(months_since_t0))%>%
                    group_by(PATIENT_NUM)%>%
                    slice_head(n=1)%>% 
                    mutate(last_ehr_encounter_month=months_since_t0)%>%
                    select(PATIENT_NUM,last_ehr_encounter_month)

cohort_bcd_complete_demo <- left_join(cohort_first_bcd_final,demo_cohort,by="PATIENT_NUM") %>%
                   left_join(clinic_followup_min,by="PATIENT_NUM")%>%
                   left_join(clinic_followup_max,by="PATIENT_NUM")%>%
                   select(-c(other_higheff,first_treatment_index))%>%
                  left_join(MS_t0,by="PATIENT_NUM")%>%
                  mutate(treatment_start_month = t0 %m+% months(first_treatment_month))%>%
                   filter(across(all_of(c(demo_clinical_fts_timefixed,demo_clincal_fts_timeshifted)),~ !is.na(.)))%>%
                   filter(PATIENT_NUM!="1009862")%>%
                   select(c('PATIENT_NUM','first_treatment_month','treatment_start_month',"treatment_desc","first_ehr_encounter_month","last_ehr_encounter_month",demo_clinical_fts_timefixed,demo_clincal_fts_timeshifted,age_at_death))%>%
                   mutate(treatment_prior_death=(age_at_death-age_at_t0)*12-first_treatment_month)%>%
                   group_by(PATIENT_NUM)%>%
                   slice_head(n=1)%>% 
                   mutate(Age_at_DMT_Initiation=age_at_t0+first_treatment_month/12,
                           Disease_Duration=first_treatment_month/12,
                           First_EHR_Encounter_to_DMT_Initialization=(first_treatment_month-first_ehr_encounter_month)/12,
                           Last_EHR_Encounter_since_DMT_Initialization=(last_ehr_encounter_month-first_treatment_month)/12
                    )
                  # %>%
                  # mutate(disease_duration_firstsymp_unitmon = floor(disease_duration_firstsymp/30),
                  #        disease_duration_firstdiag_unitmon = floor(disease_duration_firstdiag/30))%>%
                  # select(-c(disease_duration_firstsymp,disease_duration_firstdiag))


cohort_ntz_complete_demo <- left_join(cohort_first_ntz_final,demo_cohort,by="PATIENT_NUM") %>%
                    left_join(clinic_followup_min,by="PATIENT_NUM")%>%
                    left_join(clinic_followup_max,by="PATIENT_NUM")%>%
                    select(-c(other_higheff,first_treatment_index))%>%
                    left_join(MS_t0,by="PATIENT_NUM")%>%
                    mutate(treatment_start_month = t0 %m+% months(first_treatment_month))%>%
                    filter(across(all_of(c(demo_clinical_fts_timefixed,demo_clincal_fts_timeshifted)),~ !is.na(.)))%>%
                    filter(PATIENT_NUM!="1009862")%>% # patient 1009862 is born in 2048... needs to be eliminated
                    select(c('PATIENT_NUM','first_treatment_month','treatment_start_month',"treatment_desc","first_ehr_encounter_month","last_ehr_encounter_month",demo_clinical_fts_timefixed,demo_clincal_fts_timeshifted,age_at_death))%>%
                    mutate(treatment_prior_death=(age_at_death-age_at_t0)*12-first_treatment_month)%>%
                    group_by(PATIENT_NUM)%>%
                    slice_head(n=1)%>% 
                   mutate(Age_at_DMT_Initiation=age_at_t0+first_treatment_month/12,
                          Disease_Duration=first_treatment_month/12,
                          First_EHR_Encounter_to_DMT_Initialization=(first_treatment_month-first_ehr_encounter_month)/12,
                          Last_EHR_Encounter_since_DMT_Initialization=(last_ehr_encounter_month-first_treatment_month)/12
                    )
                    # %>%
                    # mutate(disease_duration_firstsymp_unitmon = floor(disease_duration_firstsymp/30),
                    #        disease_duration_firstdiag_unitmon = floor(disease_duration_firstdiag/30))%>%
                    # select(-c(disease_duration_firstsymp,disease_duration_firstdiag))


cohort_steps <- rbind(cohort_steps
                      , data.frame(list(Step = c("(4a) Complete demo clinical bcd",
                                                 "(4b) Complete demo clinical ntz",
                                                 "registry bcd",
                                                 "registry ntz"
                      )
                      , N=c(n_distinct(cohort_bcd_complete_demo$PATIENT_NUM), 
                            n_distinct(cohort_ntz_complete_demo$PATIENT_NUM),
                            n_distinct(cohort_bcd_complete_demo$PATIENT_NUM[cohort_bcd_complete_demo$PATIENT_NUM%in%registry_patients]),
                            n_distinct(cohort_ntz_complete_demo$PATIENT_NUM[cohort_ntz_complete_demo$PATIENT_NUM%in%registry_patients])))
                      ))

cohort_bcd_complete_demo_sub <- cohort_bcd_complete_demo%>%filter(First_EHR_Encounter_to_DMT_Initialization>=0.5)%>%
  filter(first_treatment_month>=0)
cohort_ntz_complete_demo_sub <- cohort_ntz_complete_demo%>%filter(First_EHR_Encounter_to_DMT_Initialization>=0.5)%>%
  filter(first_treatment_month>=0)


cohort_steps <- rbind(cohort_steps
                      , data.frame(list(Step = c("(4a) First treatment month>=0&Less than 6 mon followup bcd",
                                                 "(4b) First treatment month>=0&Less than 6 mon followup ntz"
                      )
                      , N=c(n_distinct(cohort_bcd_complete_demo_sub$PATIENT_NUM), 
                            n_distinct(cohort_ntz_complete_demo_sub$PATIENT_NUM)))
                      ))


cohort_bcd_complete_demo_sub <- cohort_bcd_complete_demo_sub%>%filter(Last_EHR_Encounter_since_DMT_Initialization>=0.5)
cohort_ntz_complete_demo_sub <- cohort_ntz_complete_demo_sub%>%filter(Last_EHR_Encounter_since_DMT_Initialization>=0.5)


cohort_steps <- rbind(cohort_steps
                      , data.frame(list(Step = c("(4a) At least 6 mon after DMT initialization remains in the system bcd",
                                                 "(4b) At least 6 mon after DMT initialization remains in the system ntz",
                                                 "(4c) registry bcd","(4d) registry ntz"
                      )
                      , N=c(n_distinct(cohort_bcd_complete_demo_sub$PATIENT_NUM), 
                            n_distinct(cohort_ntz_complete_demo_sub$PATIENT_NUM),
                            n_distinct(cohort_bcd_complete_demo_sub$PATIENT_NUM[cohort_bcd_complete_demo_sub$PATIENT_NUM%in%registry_patients]),
                            n_distinct(cohort_ntz_complete_demo_sub$PATIENT_NUM[cohort_ntz_complete_demo_sub$PATIENT_NUM%in%registry_patients])
                      ))
                      ))

# cohort_bcd_subtype <- df_all_patient%>%
#                       filter(PATIENT_NUM%in%cohort_bcd_complete_demo_sub$PATIENT_NUM)%>%
#                       select(PATIENT_NUM,month,subtype,subtype_desc)%>%
#                       filter(!is.na(subtype))%>%
#                       full_join(cohort_bcd_complete_demo_sub,by="PATIENT_NUM")%>%
#                       filter(!is.na(subtype))%>%
#                       mutate(subtype_month_gap=abs(first_treatment_month-month))%>%
#                       group_by(PATIENT_NUM)%>%
#                       arrange(subtype_month_gap)%>%
#                       slice_head(n=1)
# 
# cohort_ntz_subtype <- df_all_patient%>%
#                     filter(PATIENT_NUM%in%cohort_ntz_complete_demo_sub$PATIENT_NUM)%>%
#                     select(PATIENT_NUM,month,subtype,subtype_desc)%>%
#                     filter(!is.na(subtype))%>%
#                     full_join(cohort_ntz_complete_demo_sub,by="PATIENT_NUM")%>%
#                     filter(!is.na(subtype))%>%
#                     mutate(subtype_month_gap=abs(first_treatment_month-month))%>%
#                     group_by(PATIENT_NUM)%>%
#                     arrange(subtype_month_gap)%>%
#                     slice_head(n=1)
# 
# cohort_rtx_subtype<-cohort_bcd_subtype%>%filter(treatment_desc=="RITUXIMAB")
# cohort_ocr_subtype<-cohort_bcd_subtype%>%filter(treatment_desc=="OCRELIZUMAB")
# 
# cohort_steps <- rbind(cohort_steps
#                       , data.frame(list(Step = c("(5a) Has subtype bcd",
#                                                  "(5b) Has subtype ntz"
#                       )
#                       , N=c(n_distinct(cohort_bcd_subtype$PATIENT_NUM), 
#                             n_distinct(cohort_ntz_subtype$PATIENT_NUM)))
#                       ))
# 
# 
# cohort_bcd_rrms <- cohort_bcd_subtype %>% filter(subtype=="1")
# cohort_ntz_rrms <- cohort_ntz_subtype %>% filter(subtype=="1")
# 
# cohort_steps <- rbind(cohort_steps
#                       , data.frame(list(Step = c("(6a) Has RRMS subtype bcd (%)",
#                                                  "(6a) Has RRMS subtype rtx (%)",
#                                                  "(6a) Has RRMS subtype ocr (%)",
#                                                  "(6b) Has RRMS subtype ntz (%)"
#                       )
#                       , N=c(paste0(n_distinct(cohort_bcd_rrms$PATIENT_NUM),"(",length(which(cohort_bcd_subtype$subtype == "1"))/nrow(cohort_bcd_subtype),")"), 
#                             paste0(n_distinct(cohort_rtx_rrms$PATIENT_NUM),"(",length(which(cohort_rtx_subtype$subtype == "1"))/nrow(cohort_rtx_subtype),")"), 
#                             paste0(n_distinct(cohort_ocr_rrms$PATIENT_NUM),"(",length(which(cohort_ocr_subtype$subtype == "1"))/nrow(cohort_ocr_subtype),")"), 
#                             paste0(n_distinct(cohort_ntz_rrms$PATIENT_NUM),"(",length(which(cohort_ntz_subtype$subtype == "1"))/nrow(cohort_ntz_subtype),")")))
#                       ))
# 
# write.csv(cohort_bcd_complete_demo,file=here("Data","cohort","cohort_bcd_complete_demo.csv"),row.names = F)
# write.csv(cohort_ntz_complete_demo,file=here("Data","cohort","cohort_ntz_complete_demo.csv"),row.names = F)
# write.csv(cohort_bcd_complete_demo_sub,file=here("Data","cohort","cohort_bcd_complete_demo_sub.csv"),row.names = F)
# write.csv(cohort_ntz_complete_demo_sub,file=here("Data","cohort","cohort_ntz_complete_demo_sub.csv"),row.names = F)
# write.csv(cohort_bcd_subtype,file=here("Data","cohort","cohort_bcd_subtype.csv"),row.names = F)
# write.csv(cohort_ntz_subtype,file=here("Data","cohort","cohort_ntz_subtype.csv"),row.names = F)
# write.csv(cohort_bcd_rrms,file=here("Data","cohort","cohort_bcd_rrms.csv"),row.names = F)
# write.csv(cohort_ntz_rrms,file=here("Data","cohort","cohort_ntz_rrms.csv"),row.names = F)
# 

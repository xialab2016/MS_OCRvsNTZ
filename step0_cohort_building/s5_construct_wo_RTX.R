.libPaths("/home/feh370/R-4.3.1/library")
library(here)
source(here("Code","step0_cohort_building","s0_load_files.R"))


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
                      , data.frame(list(Step = c("(1) Ever bcd or ntz treated after first MS ICD code","(1) Ever bcd or ntz treated after first MS ICD code registry","(1) Ever ocr or ntz treated after first MS ICD code","(1) Ever ocr or ntz treated after first MS ICD code registry")
                      )
                      , N=c(n_distinct(cohort_ever_bcd_or_ntz_treat$PATIENT_NUM), n_distinct(cohort_ever_bcd_or_ntz_treat$PATIENT_NUM[cohort_ever_bcd_or_ntz_treat$PATIENT_NUM%in%registry_patients]),n_distinct(cohort_ever_bcd_or_ntz_treat$PATIENT_NUM[cohort_ever_bcd_or_ntz_treat$treatment_desc!= "RITUXIMAB"]), n_distinct(cohort_ever_bcd_or_ntz_treat$PATIENT_NUM[cohort_ever_bcd_or_ntz_treat$PATIENT_NUM%in%registry_patients & cohort_ever_bcd_or_ntz_treat$treatment_desc!= "RITUXIMAB"]))
                      ))

cohort_ever_bcd_or_ntz_treat_after_first_icd<-cohort_ever_bcd_or_ntz_treat

cohort_ever_bcd <- cohort_all_treat %>% filter(treatment%in%bcd_drug$code)
cohort_ever_ntz <- cohort_all_treat %>% filter(treatment%in%ntz_drug$code)
cohort_ever_ocr <- cohort_all_treat %>% filter(treatment_desc == "OCRELIZUMAB")
cohort_ever_rtx <- cohort_all_treat %>% filter(treatment_desc == "RITUXIMAB")

cohort_steps <- rbind(cohort_steps
                      , data.frame(list(Step = c("(2a) Ever bcd","(2b) Ever ntz", "(2a) Ever ocr", "(2a) Ever rtx")
                      )
                      , N=c(n_distinct(cohort_ever_bcd$PATIENT_NUM),n_distinct(cohort_ever_ntz$PATIENT_NUM),n_distinct(cohort_ever_ocr$PATIENT_NUM),n_distinct(cohort_ever_rtx$PATIENT_NUM))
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
                      , data.frame(list(Step = c("(3a) No other high eff prior to first bcd treat","(3b) No other high eff prior to first ntz treat","(3a) No other high eff prior to first ocr treat","(3b) No other high eff prior to first rtx treat","registry bcd","registry ntz","registry ocr","registry rtx")
                      )
                      , N=c(n_distinct(cohort_first_bcd_final$PATIENT_NUM),n_distinct(cohort_first_ntz_final$PATIENT_NUM),n_distinct(cohort_first_bcd_final$PATIENT_NUM[cohort_first_bcd_final$treatment_desc == "OCRELIZUMAB"]),n_distinct(cohort_first_bcd_final$PATIENT_NUM[cohort_first_bcd_final$treatment_desc == "RITUXIMAB"]),
                            n_distinct(cohort_first_bcd_final$PATIENT_NUM[cohort_first_bcd_final$PATIENT_NUM%in%registry_patients]),
                            n_distinct(cohort_first_ntz_final$PATIENT_NUM[cohort_first_ntz_final$PATIENT_NUM%in%registry_patients]),
                            n_distinct(cohort_first_bcd_final$PATIENT_NUM[cohort_first_bcd_final$PATIENT_NUM%in%registry_patients & cohort_first_bcd_final$treatment_desc == "OCRELIZUMAB"]),
                n_distinct(cohort_first_bcd_final$PATIENT_NUM[cohort_first_bcd_final$PATIENT_NUM%in%registry_patients & cohort_first_bcd_final$treatment_desc == "RITUXIMAB"])        
                      )))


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
                                                 "(4a) Complete demo clinical ocr",
                                                 "(4a) Complete demo clinical rtx",
                                                 "registry bcd",
                                                 "registry ntz",
                                                 "registry ocr",
                                                 "registry rtx"
                      )
                      , N=c(n_distinct(cohort_bcd_complete_demo$PATIENT_NUM), 
                            n_distinct(cohort_ntz_complete_demo$PATIENT_NUM),
                            n_distinct(cohort_bcd_complete_demo$PATIENT_NUM[cohort_bcd_complete_demo$treatment_desc == "OCRELIZUMAB"]),
                            n_distinct(cohort_bcd_complete_demo$PATIENT_NUM[cohort_bcd_complete_demo$treatment_desc == "RITUXIMAB"]),
                            n_distinct(cohort_bcd_complete_demo$PATIENT_NUM[cohort_bcd_complete_demo$PATIENT_NUM%in%registry_patients]),
                            n_distinct(cohort_ntz_complete_demo$PATIENT_NUM[cohort_ntz_complete_demo$PATIENT_NUM%in%registry_patients]),
                            n_distinct(cohort_bcd_complete_demo$PATIENT_NUM[cohort_bcd_complete_demo$PATIENT_NUM%in%registry_patients & cohort_bcd_complete_demo$treatment_desc == "OCRELIZUMAB"]),
                            n_distinct(cohort_bcd_complete_demo$PATIENT_NUM[cohort_bcd_complete_demo$PATIENT_NUM%in%registry_patients & cohort_bcd_complete_demo$treatment_desc == "RITUXIMAB"])))
                      ))

cohort_bcd_complete_demo_sub <- cohort_bcd_complete_demo%>%filter(First_EHR_Encounter_to_DMT_Initialization>=0.5)%>%
  filter(first_treatment_month>=0)
cohort_ntz_complete_demo_sub <- cohort_ntz_complete_demo%>%filter(First_EHR_Encounter_to_DMT_Initialization>=0.5)%>%
  filter(first_treatment_month>=0)


cohort_steps <- rbind(cohort_steps
                      , data.frame(list(Step = c("(4a) First treatment month>=0&Less than 6 mon followup bcd",
                                                 "(4b) First treatment month>=0&Less than 6 mon followup ntz",
                                                 "(4a) First treatment month>=0&Less than 6 mon followup ocr",
                                                 "(4a) First treatment month>=0&Less than 6 mon followup rtx"
                      )
                      , N=c(n_distinct(cohort_bcd_complete_demo_sub$PATIENT_NUM), 
                            n_distinct(cohort_ntz_complete_demo_sub$PATIENT_NUM),
                           n_distinct(cohort_bcd_complete_demo_sub$PATIENT_NUM[cohort_bcd_complete_demo_sub$treatment_desc == "OCRELIZUMAB"]),
                           n_distinct(cohort_bcd_complete_demo_sub$PATIENT_NUM[cohort_bcd_complete_demo_sub$treatment_desc == "RITUXIMAB"])))
                      ))


cohort_bcd_complete_demo_sub <- cohort_bcd_complete_demo_sub%>%filter(Last_EHR_Encounter_since_DMT_Initialization>=0.5)
cohort_ntz_complete_demo_sub <- cohort_ntz_complete_demo_sub%>%filter(Last_EHR_Encounter_since_DMT_Initialization>=0.5)


cohort_steps <- rbind(cohort_steps
                      , data.frame(list(Step = c("(4a) At least 6 mon after DMT initialization remains in the system bcd",
                                                 "(4b) At least 6 mon after DMT initialization remains in the system ntz",
                                                 "(4a) At least 6 mon after DMT initialization remains in the system ocr",
                                                 "(4a) At least 6 mon after DMT initialization remains in the system rtx",
                                                 "(4c) registry bcd","(4d) registry ntz","(4c) registry ocr","(4c) registry rtx"
                      )
                      , N=c(n_distinct(cohort_bcd_complete_demo_sub$PATIENT_NUM), 
                            n_distinct(cohort_ntz_complete_demo_sub$PATIENT_NUM),
                            n_distinct(cohort_bcd_complete_demo_sub$PATIENT_NUM[cohort_bcd_complete_demo_sub$treatment_desc == "OCRELIZUMAB"]), 
                            n_distinct(cohort_bcd_complete_demo_sub$PATIENT_NUM[cohort_bcd_complete_demo_sub$treatment_desc == "RITUXIMAB"]), 
                            n_distinct(cohort_bcd_complete_demo_sub$PATIENT_NUM[cohort_bcd_complete_demo_sub$PATIENT_NUM%in%registry_patients]),
                            n_distinct(cohort_ntz_complete_demo_sub$PATIENT_NUM[cohort_ntz_complete_demo_sub$PATIENT_NUM%in%registry_patients]),
                            n_distinct(cohort_bcd_complete_demo_sub$PATIENT_NUM[cohort_bcd_complete_demo_sub$PATIENT_NUM%in%registry_patients & cohort_bcd_complete_demo_sub$treatment_desc == "OCRELIZUMAB"]),
                            n_distinct(cohort_bcd_complete_demo_sub$PATIENT_NUM[cohort_bcd_complete_demo_sub$PATIENT_NUM%in%registry_patients & cohort_bcd_complete_demo_sub$treatment_desc == "RITUXIMAB"])
                      ))
                      ))


cohort_bcd_complete_demo_sub_2012_2020 <- cohort_bcd_complete_demo_sub%>%
                                # left_join(MS_t0,by="PATIENT_NUM")%>%
                                # mutate(treatment_start_month = t0 %m+% months(first_treatment_month))%>%
                                filter(treatment_start_month>=as.Date("2012-01-01"))%>%
                                filter(treatment_start_month<as.Date("2021-01-01"))

cohort_ntz_complete_demo_sub_2012_2020 <- cohort_ntz_complete_demo_sub%>%
                                  # left_join(MS_t0,by="PATIENT_NUM")%>%
                                  # mutate(treatment_start_month = t0 %m+% months(first_treatment_month))%>%
                                  filter(treatment_start_month>=as.Date("2012-01-01"))%>%
                                  filter(treatment_start_month<as.Date("2021-01-01"))


# Modify cohort_steps with the new step labels
cohort_steps <- rbind(cohort_steps,
                      data.frame(
                        list(
                          Step = c("(5a) 2012 and 2020 (BCD)",
                                   "(5b) 2012 and 2020 (NTZ)",
                                   "(5a) 2012 and 2020 (OCR)",
                                   "(5a) 2012 and 2020 (RTX)",
                                   "(5c) in registry (BCD)",
                                   "(5d) in registry (NTZ)",
                                   "(5c) in registry (OCR)",
                                   "(5c) in registry (RTX)"),
                          N = c(n_distinct(cohort_bcd_complete_demo_sub_2012_2020$PATIENT_NUM),
                                n_distinct(cohort_ntz_complete_demo_sub_2012_2020$PATIENT_NUM),
                                n_distinct(cohort_bcd_complete_demo_sub_2012_2020$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020$treatment_desc == "OCRELIZUMAB"]),
                                n_distinct(cohort_bcd_complete_demo_sub_2012_2020$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020$treatment_desc == "RITUXIMAB"]),
                                n_distinct(cohort_bcd_complete_demo_sub_2012_2020$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020$PATIENT_NUM%in%registry_patients]),
                                n_distinct(cohort_ntz_complete_demo_sub_2012_2020$PATIENT_NUM[cohort_ntz_complete_demo_sub_2012_2020$PATIENT_NUM%in%registry_patients]),
                                n_distinct(cohort_bcd_complete_demo_sub_2012_2020$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020$PATIENT_NUM%in%registry_patients & cohort_bcd_complete_demo_sub_2012_2020$treatment_desc == "OCRELIZUMAB"]),
                                n_distinct(cohort_bcd_complete_demo_sub_2012_2020$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020$PATIENT_NUM%in%registry_patients & cohort_bcd_complete_demo_sub_2012_2020$treatment_desc == "RITUXIMAB"])
                          )
                        )
                      )
)


.month_subtype <- 24
subtype_cutoff<-0.63
imputed_subtype_emsemble<-readRDS(here("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS","Results","BCD_NTZ_1028","Ensemble_result","subtype",
                                       paste0("subtype_",.month_subtype,".RDS")))%>%
  mutate(PATIENT_NUM=ID,impute_subtype_ensemble=ensemble_pred)%>%
  select(PATIENT_NUM,impute_subtype_ensemble)

cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms<-cohort_ntz_complete_demo_sub_2012_2020 %>% 
  left_join(read_csv(here("Data","cohort","cohort_ntz_subtype.csv"))[,c("PATIENT_NUM","subtype")],
            by="PATIENT_NUM")%>%left_join(imputed_subtype_emsemble,by="PATIENT_NUM") %>%
            mutate(subtype = as.numeric(subtype=="1"),
              impute_subtype = as.numeric(impute_subtype_ensemble>subtype_cutoff))%>%
            select(-impute_subtype_ensemble)%>%
            mutate(impute_subtype=coalesce(subtype,impute_subtype))%>%
            select(-subtype)
cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms<-cohort_bcd_complete_demo_sub_2012_2020 %>% 
  left_join(read_csv(here("Data","cohort","cohort_bcd_subtype.csv"))[,c("PATIENT_NUM","subtype")],
            by="PATIENT_NUM")%>%left_join(imputed_subtype_emsemble,by="PATIENT_NUM") %>%
            mutate(subtype = as.numeric(subtype=="1"),
                   impute_subtype = as.numeric(impute_subtype_ensemble>subtype_cutoff))%>%
            select(-impute_subtype_ensemble)%>%
            mutate(impute_subtype=coalesce(subtype,impute_subtype))%>%
            select(-subtype)

cohort_steps <- rbind(cohort_steps,
                      data.frame(
                          list(
                            Step = c("(6a) BCD other subtype",
                                    "(6a) BCD RRMS",
                                    "(6a) NTZ other subtype",
                                    "(6a) NTZ RRMS",
                                    "(6a) OCR other subtype",
                                    "(6a) OCR RRMS",
                                    "(6a) RTX other subtype",
                                    "(6a) RTX RRMS"),
                            N = c(n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 0]),
                                  n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 1]),
                                 n_distinct(cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 0]),
                                 n_distinct(cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 1]),
                                 n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$treatment_desc == "OCRELIZUMAB" & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 0]),
                                  n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$treatment_desc == "OCRELIZUMAB" & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 1]),
                                 n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$treatment_desc == "RITUXIMAB"  & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 0]),
                                  n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$treatment_desc == "RITUXIMAB"  & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 1]))
                          )
                      ))

cohort_steps <- rbind(cohort_steps,
                      data.frame(
                          list(
                            Step = c("(6a) registry: BCD other subtype",
                                    "(6a) registry: BCD RRMS",
                                    "(6a) registry: NTZ other subtype",
                                    "(6a) registry: NTZ RRMS",
                                    "(6a) registry: OCR other subtype",
                                    "(6a) registry: OCR RRMS",
                                    "(6a) registry: RTX other subtype",
                                    "(6a) registry: RTX RRMS"),
                            N = c(n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 0 & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%registry_patients]),
                                  n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 1 & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%registry_patients]),
                                 n_distinct(cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 0 & cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%registry_patients]),
                                 n_distinct(cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 1 & cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%registry_patients]),
                                 n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$treatment_desc == "OCRELIZUMAB" & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 0 & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%registry_patients]),
                                  n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$treatment_desc == "OCRELIZUMAB" & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 1 & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%registry_patients]),
                                 n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$treatment_desc == "RITUXIMAB"  & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 0 & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%registry_patients]),
                                  n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$treatment_desc == "RITUXIMAB"  & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 1 & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%registry_patients]))
                          )
                      ))

evaluation_yrs <- 2
input_filename <- here("Data", "cohort", paste0("causal_cohort_dict_complete_demo_", evaluation_yrs, "yr_baseline_mean_adjusted.RDS"))
load(input_filename)
patient_w_labels <- input_data$PATIENT_NUM[!is.na(input_data$PostDMT_edss)]

cohort_steps <- rbind(cohort_steps,
                      data.frame(
                          list(
                            Step = c("(7a) registry: BCD RRMS has labels",
                                    "(7a) registry: NTZ RRMS has labels",
                                    "(7a) registry: OCR RRMS has labels",
                                    "(7a) registry: RTX RRMS has labels"),
                            N = c(
                                  n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 1 & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%registry_patients & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%patient_w_labels]),
                                 n_distinct(cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 1 & cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%registry_patients & cohort_ntz_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%patient_w_labels]),
                                  n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$treatment_desc == "OCRELIZUMAB" & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 1 & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%registry_patients  & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%patient_w_labels]),
                                  n_distinct(cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM[cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$treatment_desc == "RITUXIMAB"  & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$impute_subtype == 1 & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%registry_patients  & cohort_bcd_complete_demo_sub_2012_2020_imputed_rrms$PATIENT_NUM%in%patient_w_labels]))
                          )
                      ))


cohort_bcd_complete_demo_sub_2006_2020 <- cohort_bcd_complete_demo_sub%>%
                                # left_join(MS_t0,by="PATIENT_NUM")%>%
                                # mutate(treatment_start_month = t0 %m+% months(first_treatment_month))%>%
                                filter(treatment_start_month>=as.Date("2006-01-01"))%>%
                                filter(treatment_start_month<as.Date("2021-01-01"))

cohort_ntz_complete_demo_sub_2006_2020 <- cohort_ntz_complete_demo_sub%>%
                                  # left_join(MS_t0,by="PATIENT_NUM")%>%
                                  # mutate(treatment_start_month = t0 %m+% months(first_treatment_month))%>%
                                  filter(treatment_start_month>=as.Date("2006-01-01"))%>%
                                  filter(treatment_start_month<as.Date("2021-01-01"))


# Modify cohort_steps with the new step labels
cohort_steps <- rbind(cohort_steps,
                      data.frame(
                        list(
                          Step = c("(5a) 2006 and later (BCD)",
                                   "(5b) 2006 and later (NTZ)",
                                   "(5c) in registry (BCD)",
                                   "(5d) in registry (NTZ)"),
                          N = c(n_distinct(cohort_bcd_complete_demo_sub_2006_2020$PATIENT_NUM),
                                n_distinct(cohort_ntz_complete_demo_sub_2006_2020$PATIENT_NUM),
                                n_distinct(cohort_bcd_complete_demo_sub_2006_2020$PATIENT_NUM[cohort_bcd_complete_demo_sub_2006_2020$PATIENT_NUM%in%registry_patients]),
                                n_distinct(cohort_ntz_complete_demo_sub_2006_2020$PATIENT_NUM[cohort_ntz_complete_demo_sub_2006_2020$PATIENT_NUM%in%registry_patients])
                          )
                        )
                      )
)

cohort_bcd_subtype <- df_all_patient%>%
  filter(PATIENT_NUM%in%cohort_bcd_complete_demo_sub_2006_2020$PATIENT_NUM)%>%
  select(PATIENT_NUM,month,subtype,subtype_desc)%>%
  filter(!is.na(subtype))%>%
  full_join(cohort_bcd_complete_demo_sub_2006_2020,by="PATIENT_NUM")%>%
  filter(!is.na(subtype))%>%
  mutate(subtype_month_gap=abs(first_treatment_month-month))%>%
  group_by(PATIENT_NUM)%>%
  arrange(subtype_month_gap)%>%
  slice_head(n=1)

cohort_rtx_subtype<-cohort_bcd_subtype%>%filter(treatment_desc=="RITUXIMAB")
cohort_ocr_subtype<-cohort_bcd_subtype%>%filter(treatment_desc=="OCRELIZUMAB")

cohort_ntz_subtype <- df_all_patient%>%
  filter(PATIENT_NUM%in%cohort_ntz_complete_demo_sub_2006_2020$PATIENT_NUM)%>%
  select(PATIENT_NUM,month,subtype,subtype_desc)%>%
  filter(!is.na(subtype))%>%
  full_join(cohort_ntz_complete_demo_sub_2006_2020,by="PATIENT_NUM")%>%
  filter(!is.na(subtype))%>%
  mutate(subtype_month_gap=abs(first_treatment_month-month))%>%
  group_by(PATIENT_NUM)%>%
  arrange(subtype_month_gap)%>%
  slice_head(n=1)


cohort_steps <- rbind(cohort_steps
                      , data.frame(list(Step = c("(5a) Has subtype bcd",
                                                 "(5b) Has subtype ntz"
                      )
                      , N=c(n_distinct(cohort_bcd_subtype$PATIENT_NUM), 
                            n_distinct(cohort_ntz_subtype$PATIENT_NUM)))
                      ))


cohort_steps <- rbind(cohort_steps
                      , data.frame(list(Step = c("(6a) Has RRMS subtype bcd (%)",
                                                 "(6a) Has RRMS subtype rtx (%)",
                                                 "(6a) Has RRMS subtype ocr (%)",
                                                 "(6b) Has RRMS subtype ntz (%)"
                      )
                      , N=c(paste0(length(which(cohort_bcd_subtype$subtype == "1")),"(",round(length(which(cohort_bcd_subtype$subtype == "1"))/nrow(cohort_bcd_subtype),4),")"), 
                            paste0(length(which(cohort_rtx_subtype$subtype == "1")),"(",round(length(which(cohort_rtx_subtype$subtype == "1"))/nrow(cohort_rtx_subtype),4),")"), 
                            paste0(length(which(cohort_ocr_subtype$subtype == "1")),"(",round(length(which(cohort_ocr_subtype$subtype == "1"))/nrow(cohort_ocr_subtype),4),")"), 
                            paste0(length(which(cohort_ntz_subtype$subtype == "1")),"(",round(length(which(cohort_ntz_subtype$subtype == "1"))/nrow(cohort_ntz_subtype),4),")")))
                      ))

cohort_bcd_rrms <- cohort_bcd_subtype %>% filter(subtype=="1")
cohort_ntz_rrms <- cohort_ntz_subtype %>% filter(subtype=="1")

write.csv(cohort_bcd_complete_demo,file=here("Data","cohort","cohort_bcd_complete_demo.csv"),row.names = F)
write.csv(cohort_ntz_complete_demo,file=here("Data","cohort","cohort_ntz_complete_demo.csv"),row.names = F)
write.csv(cohort_bcd_complete_demo_sub_2006_2020,file=here("Data","cohort","cohort_bcd_complete_demo_sub_2006_2020.csv"),row.names = F)
write.csv(cohort_ntz_complete_demo_sub_2006_2020,file=here("Data","cohort","cohort_ntz_complete_demo_sub_2006_2020.csv"),row.names = F)
write.csv(cohort_bcd_subtype,file=here("Data","cohort","cohort_bcd_subtype.csv"),row.names = F)
write.csv(cohort_ntz_subtype,file=here("Data","cohort","cohort_ntz_subtype.csv"),row.names = F)
write.csv(cohort_bcd_rrms,file=here("Data","cohort","cohort_bcd_rrms.csv"),row.names = F)
write.csv(cohort_ntz_rrms,file=here("Data","cohort","cohort_ntz_rrms.csv"),row.names = F)


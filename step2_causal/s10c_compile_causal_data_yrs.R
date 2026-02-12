# Data_preparation: baseline and outcome (imputed & raw)
## Modified by Amiee
## You need to run s9_load_files.R first before running this file

bool_relabel_death=TRUE # do we mark those as dead?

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

threshold_edss<-4
threshold_pdds<-4

source(here("Code","step0_cohort_building","analytic_wrangling_4Latte_unsuper.R"))
source(here("Code","step2_causal","f_relabel_death.R"))


cohort_ntz<-read_csv(here("Data","cohort","cohort_ntz_complete_demo.csv"))
cohort_bcd<-read_csv(here("Data","cohort","cohort_bcd_complete_demo.csv"))
cohort_join<-rbind(cohort_ntz,cohort_bcd)%>%
             arrange(PATIENT_NUM,first_treatment_month)%>%
             mutate(months_since_t0=first_treatment_month,
                    month_since_first_MS_day=months_since_t0)
cohort_time<-rbind(cohort_ntz,cohort_bcd)%>%
                  select(PATIENT_NUM,first_treatment_month)%>%
                  arrange(PATIENT_NUM,first_treatment_month)%>%
                  mutate(months_since_t0=first_treatment_month,
                         month_since_first_MS_day=months_since_t0)
evaluation_yrs<-1 #yrs

if(evaluation_yrs==1){PreDMT_period=c(5,6);PostDMT_period=c(8,9)}else if(evaluation_yrs==2){PreDMT_period=c(3,4,5,6);PostDMT_period=c(7,8,9,10)}

# All EHR features
edss_fts_dir<-"/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/01EDSS_Imputation_new"
.edss_incl_fts <- read.csv(here(edss_fts_dir,"Data","Forlatte","EDSS","edss_latte_df_lookback6mo_KG_fts.csv"))$x
.edss_incl_nlp_fts <- read.csv(here(edss_fts_dir,"Data","Forlatte","EDSS","edss_latte_df_lookback6mo_KG_ONCE_fts.csv"))%>%
  filter(substr(x, 1, 4) %nin% c("PheC", "RXNO", "LOIN", "CCS:")) %>% select(x) %>% unlist()
names(.edss_incl_nlp_fts) <- NULL

pdds_fts_dir<-"/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/04PDDS_Imputation"
.pdds_incl_fts <- read.csv(here(pdds_fts_dir,"Data","Forlatte","PDDS","PDDS_latte_df_lookback6mo_KG_fts.csv"))$x
.pdds_incl_nlp_fts <- read.csv(here(pdds_fts_dir,"Data","Forlatte","PDDS","PDDS_latte_df_lookback6mo_KG_ONCE_fts.csv"))%>%
  filter(substr(x, 1, 4) %nin% c("PheC", "RXNO", "LOIN", "CCS:")) %>% select(x) %>% unlist()
names(.pdds_incl_nlp_fts) <- NULL

.incl_fts<-unique(c(.edss_incl_fts,.pdds_incl_fts))
.incl_nlp_fts<-unique(c(.edss_incl_nlp_fts,.pdds_incl_nlp_fts))

print(paste("There are",length(.incl_fts),
            "codified features and",length(.incl_nlp_fts),"NLP features."))

disability_baseline <- analytic_wrangling_unsuper(.analytic_df = cohort_time
                                                         , pre_process = F
                                                         , .EHR_trim = 0.9
                                                         , .NLP = T
                                                         , .EHR_all = F
                                                         , .NLP_all = F
                                                         , .import_NLP = F
                                                         , .lookback_window = 12*evaluation_yrs
                                                         , .lookforward_window = 0
                                                         , .phenotyping_features = F
                                                         , .is_a_large_dataset = F
)

# All imputed features
impute_edss<-readRDS("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_1028/Ensemble_result/edss/EDSS_6_threshold_4.RDS")
impute_pdds<-readRDS("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0916/Ensemble_result/pdds/PDDS_6.RDS")
impute_subtype<-readRDS("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_1028/Ensemble_result/subtype/subtype_24.RDS")


impute_base_edss<-impute_edss%>%
  filter(T%in%PreDMT_period)%>%
  group_by(ID)%>%
  summarize(PreDMT_ensemble_edss=1-prod(1-ensemble_pred),
            PreDMT_ordinalNet_edss=1-prod(1-ordinalNet_pred),
            PreDMT_rf_edss=1-prod(1-rf_pred),
            PreDMT_xgb_edss=1-prod(1-xgb_pred))

impute_base_pdds<-impute_pdds%>%
  filter(T%in%PreDMT_period)%>%
  group_by(ID)%>%
  summarize(PreDMT_ensemble_pdds=1-prod(1-ensemble_pred),
            PreDMT_ordinalNet_pdds=1-prod(1-ordinalNet_pred),
            PreDMT_rf_pdds=1-prod(1-rf_pred),
            PreDMT_xgb_pdds=1-prod(1-xgb_pred))

impute_outcome_edss<-impute_edss%>%
  filter(T%in%PostDMT_period)%>%
  group_by(ID)%>%
  summarize(PostDMT_ensemble_edss=1-prod(1-ensemble_pred),
            PostDMT_ordinalNet_edss=1-prod(1-ordinalNet_pred),
            PostDMT_rf_edss=1-prod(1-rf_pred),
            PostDMT_xgb_edss=1-prod(1-xgb_pred))

impute_outcome_pdds<-impute_pdds%>%
  filter(T%in%PostDMT_period)%>%
  group_by(ID)%>%
  summarize(PostDMT_ensemble_pdds=1-prod(1-ensemble_pred),
            PostDMT_ordinalNet_pdds=1-prod(1-ordinalNet_pred),
            PostDMT_rf_pdds=1-prod(1-rf_pred),
            PostDMT_xgb_pdds=1-prod(1-xgb_pred))

impute_base_subtype<-impute_subtype%>%
  group_by(ID)%>%
  summarize(PreDMT_ensemble_subtype=1-prod(1-ensemble_pred),
            PreDMT_ordinalNet_subtype=1-prod(1-ordinalNet_pred),
            PreDMT_rf_subtype=1-prod(1-rf_pred),
            PreDMT_xgb_subtype=1-prod(1-xgb_pred))

# real baseline
visit_raw<-visit
visit <- visit_raw %>% filter(PATIENT_NUM %in% c(cohort_time$PATIENT_NUM)) %>% 
  mutate(month = floor(days_since_t0/30))

if(bool_relabel_death==T){
  death_tmp<-relabel_death(visit) 
  visit<-left_join(visit,death_tmp,by=c("PATIENT_NUM","month"))
}else{
  visit$death_month<-NA
}

edss <- visit%>%select(PATIENT_NUM,month,EDSS,death_month)
edss_causal<-left_join(edss,cohort_time,by=c("PATIENT_NUM"))%>%
  filter(month >= first_treatment_month - evaluation_yrs*12
         & month <= first_treatment_month
  )%>%
  arrange(PATIENT_NUM, first_treatment_month, month) %>% 
  group_by(PATIENT_NUM,first_treatment_month) %>% 
  summarize(Average_edss = mean(EDSS)
            , Min_edss = min(EDSS)
            , Max_edss = max(EDSS)
            , Median_edss = median(EDSS)
            , N_edss = n()
            , First_edss = EDSS[which.min(month)]
            , First_edss_date = min(month)
            , Recent_edss_date = max(month)
            , death_month = first(death_month)
  ) %>% 
  ungroup()

cohort_edss<-edss_causal%>%
  mutate(months_since_t0=first_treatment_month)%>%
  select(PATIENT_NUM,months_since_t0,Median_edss,death_month)%>%
  right_join(cohort_time,by=c("PATIENT_NUM","months_since_t0"))%>%
  mutate(score=Median_edss)%>%
  select(-Median_edss)%>%
  arrange(PATIENT_NUM,months_since_t0)

pdds <- visit%>%select(PATIENT_NUM,month,PDDS,death_month)
pdds_causal<-left_join(pdds,cohort_time,by=c("PATIENT_NUM"))%>%
  filter(month >= first_treatment_month - evaluation_yrs*12
         & month <= first_treatment_month
  )%>%
  arrange(PATIENT_NUM, first_treatment_month, month) %>% 
  group_by(PATIENT_NUM,first_treatment_month) %>% 
  summarize(Average_pdds = mean(PDDS)
            , Min_pdds = min(PDDS)
            , Max_pdds = max(PDDS)
            , Median_pdds = median(PDDS)
            , N_pdds = n()
            , First_pdds = PDDS[which.min(month)]
            , First_pdds_date = min(month)
            , Recent_pdds_date = max(month)
            , death_month = first(death_month)
  ) %>% 
  ungroup()

cohort_pdds<-pdds_causal%>%
  mutate(months_since_t0=first_treatment_month)%>%
  select(PATIENT_NUM,months_since_t0,Median_pdds,death_month)%>%
  right_join(cohort_time,by=c("PATIENT_NUM","months_since_t0"))%>%
  mutate(score=Median_pdds)%>%
  select(-Median_pdds)%>%
  arrange(PATIENT_NUM,months_since_t0)

real_base_edss<-cohort_edss%>%
  mutate(PreDMT_edss=score,
         ID=PATIENT_NUM)%>%
  select(ID,PreDMT_edss)

real_base_pdds<-cohort_pdds%>%
  mutate(PreDMT_pdds=score,
         ID=PATIENT_NUM)%>%
  select(ID,PreDMT_pdds)

# real outcome

visit <- visit_raw %>% filter(PATIENT_NUM %in% c(cohort_time$PATIENT_NUM)) %>%
  mutate(month = floor(days_since_t0/30))

if(bool_relabel_death==T){
  death_tmp<-relabel_death(visit) 
  visit<-left_join(visit,death_tmp,by=c("PATIENT_NUM","month"))
}else{
  visit$death_month<-NA
}

edss <- visit%>%select(PATIENT_NUM,month,EDSS,death_month)
edss_causal<-left_join(edss,cohort_time,by=c("PATIENT_NUM"))%>%
  filter(month >= first_treatment_month + evaluation_yrs*6
         & month <= first_treatment_month + evaluation_yrs*18
  )%>%
  arrange(PATIENT_NUM, first_treatment_month, month) %>% 
  group_by(PATIENT_NUM,first_treatment_month) %>% 
  summarize(Average_edss = mean(EDSS,na.rm=T)
            , Min_edss = min(EDSS,na.rm=T)
            , Max_edss = max(EDSS,na.rm=T)
            , Median_edss = median(EDSS,na.rm=T)
            , N_edss = n()
            , First_edss = EDSS[which.min(month)]
            , First_edss_date = min(month)
            , Recent_edss_date = max(month)
            , death_month = first(death_month)
  )%>% 
  ungroup()

# cohort_edss<-edss_causal%>%
#   mutate(months_since_t0=first_treatment_month)%>%
#   select(PATIENT_NUM,months_since_t0,Median_edss,death_month,Recent_edss_date)%>%
#   right_join(cohort_time,by=c("PATIENT_NUM","months_since_t0"))%>%
#   mutate(score=Median_edss)%>%
#   select(-Median_edss)%>%
#   arrange(PATIENT_NUM,months_since_t0)

cohort_edss <- edss_causal %>%
  mutate(months_since_t0 = first_treatment_month) %>%
  select(PATIENT_NUM, months_since_t0, Median_edss, death_month, Recent_edss_date) %>%
  right_join(cohort_time, by = c("PATIENT_NUM", "months_since_t0")) %>%
  mutate(
    score = ifelse(
      !is.na(death_month) & !is.na(Recent_edss_date) & Median_edss>=threshold_edss & Recent_edss_date < death_month & death_month <= first_treatment_month + 12 * evaluation_yrs,
      10,  # Assign score of 10 if condition is met and both death_month and Recent_edss_date are not NA
      Median_edss  # Otherwise, use the original Median_edss value
    )
  ) %>%
  select(-Median_edss) %>%
  arrange(PATIENT_NUM, months_since_t0)


pdds <- visit%>%select(PATIENT_NUM,month,PDDS,death_month)
pdds_causal<-left_join(pdds,cohort_time,by=c("PATIENT_NUM"))%>%
  filter(month >= first_treatment_month + evaluation_yrs*6
         & month <= first_treatment_month + evaluation_yrs*18
  )%>%
  arrange(PATIENT_NUM, first_treatment_month, month) %>% 
  group_by(PATIENT_NUM,first_treatment_month) %>% 
  summarize(Average_pdds = mean(PDDS)
            , Min_pdds = min(PDDS)
            , Max_pdds = max(PDDS)
            , Median_pdds = median(PDDS)
            , N_pdds = n()
            , First_pdds = PDDS[which.min(month)]
            , First_pdds_date = min(month)
            , Recent_pdds_date = max(month)
            , death_month = first(death_month)
  ) %>% 
  ungroup()

# cohort_pdds<-pdds_causal%>%
#   mutate(months_since_t0=first_treatment_month)%>%
#   select(PATIENT_NUM,months_since_t0,Median_pdds,death_month)%>%
#   right_join(cohort_time,by=c("PATIENT_NUM","months_since_t0"))%>%
#   mutate(score=Median_pdds)%>%
#   select(-Median_pdds)%>%
#   arrange(PATIENT_NUM,months_since_t0)

cohort_pdds <- pdds_causal %>%
  mutate(months_since_t0 = first_treatment_month) %>%
  select(PATIENT_NUM, months_since_t0, Median_pdds, death_month, Recent_pdds_date) %>%
  right_join(cohort_time, by = c("PATIENT_NUM", "months_since_t0")) %>%
  mutate(
    score = ifelse(
      !is.na(death_month) & !is.na(Recent_pdds_date) & Median_pdds>=threshold_pdds & Recent_pdds_date < death_month & death_month <= first_treatment_month + 12 * evaluation_yrs,
      10,  # Assign score of 10 if condition is met and death_month is not NA
      Median_pdds  # Otherwise, use the original Median_pdds value
    )
  ) %>%
  #select(-Median_pdds) %>%
  arrange(PATIENT_NUM, months_since_t0)


cohort_pdds$score[which(cohort_edss$score==10)]=10

real_outcome_edss<-cohort_edss%>%
  mutate(PostDMT_edss=score,
         ID=PATIENT_NUM)%>%
  select(ID,PostDMT_edss)

real_outcome_pdds<-cohort_pdds%>%
  mutate(PostDMT_pdds=score,
         ID=PATIENT_NUM)%>%
  select(ID,PostDMT_pdds)

# organize
base_outcome_impute_real<-Reduce(function(x, y) {
                            left_join(x, y, by = "ID")
                          }, list(impute_base_subtype,impute_base_edss,impute_outcome_edss,
                                  real_base_edss,real_outcome_edss,
                                  impute_base_pdds,impute_outcome_pdds,
                                  real_base_pdds,real_outcome_pdds))

causal_cohort <- disability_baseline$X %>% select(c(disability_baseline$EHR_fts,disability_baseline$NLP_fts,"Utilization_EHR","Utilization_NLP"))
causal_cohort <- cbind(data.frame(ID = disability_baseline$ID,
                                      T=disability_baseline$T), causal_cohort)
causal_cohort <- left_join(causal_cohort,base_outcome_impute_real,by="ID")%>%
                        mutate(PATIENT_NUM=ID)%>%
                        select(-c(ID,T))

# add demographics
cohort_bcd_complete_demo<-read_csv(here("Data","cohort","cohort_bcd_complete_demo.csv"))
cohort_ntz_complete_demo<-read_csv(here("Data","cohort","cohort_ntz_complete_demo.csv"))
cohort_ntz_bcd_complete_demo<-rbind(cohort_bcd_complete_demo,cohort_ntz_complete_demo)

causal_cohort<-left_join(cohort_ntz_bcd_complete_demo,causal_cohort,by="PATIENT_NUM")
causal_cohort$relative_calendar_yrs<-time_length(interval(as.Date("2012-01-01"),
                                                          causal_cohort$treatment_start_month), unit = "years")

saveRDS(causal_cohort,here("Data","cohort",paste0("causal_cohort_complete_demo_",evaluation_yrs,"yr.RDS")))

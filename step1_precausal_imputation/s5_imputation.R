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

source(here("Code","step0_cohort_building","f_summarize_progression.R"))
source(here("Code","step1_precausal_imputation","f_calculate_mode.R"))
source(here("Code","step0_cohort_building","analytic_wrangling_4Latte_unsuper.R"))

set.seed(0)

cohort_ntz<-read_csv(here("Data","cohort","cohort_ntz_complete_demo.csv"))
cohort_bcd<-read_csv(here("Data","cohort","cohort_bcd_complete_demo.csv"))
cohort_time<-rbind(cohort_ntz,cohort_bcd)%>%select(PATIENT_NUM,first_treatment_month)

# set up dataframe for imputation: prior 3 yrs post 2 yrs (e.g. first_treatment_month=10, 10-6x5,10-6x4,10-6x3,10-6x2,10-6x1,10,10+6x1,10+6x2,10+6x3,10+6x4)
cohort_time_disability <- cohort_time[rep(1:nrow(cohort_time), times = 10),]%>%
                          arrange(PATIENT_NUM,first_treatment_month)%>%
                          mutate(diff_month=rep(seq(-30,24,6), times = nrow(cohort_time)),
                                 months_since_t0=first_treatment_month+diff_month,
                                 #PATIENT_NUM=as.character(PATIENT_NUM),
                                 month_since_first_MS_day=months_since_t0)%>%
                          select(-diff_month)
                        
# Reset row names
rownames(cohort_time_disability) <- NULL

# EDSS
fts_dir<-"/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/01EDSS_Imputation_new"
.incl_fts <- read.csv(here(fts_dir,"Data","Forlatte","EDSS","edss_latte_df_lookback6mo_KG_fts.csv"))$x
.incl_nlp_fts <- read.csv(here(fts_dir,"Data","Forlatte","EDSS","edss_latte_df_lookback6mo_KG_ONCE_fts.csv"))%>%
                filter(substr(x, 1, 4) %nin% c("PheC", "RXNO", "LOIN", "CCS:")) %>% select(x) %>% unlist()
names(.incl_nlp_fts) <- NULL
print(paste("There are",length(.incl_fts),
            "codified features and",length(.incl_nlp_fts),"NLP features."))

disability_analytic_output <- analytic_wrangling_unsuper(.analytic_df = cohort_time_disability
                                         , pre_process = F
                                         , .EHR_trim = 0.9
                                         , .NLP = T
                                         , .EHR_all = F
                                         , .NLP_all = F
                                         , .import_NLP = F
                                         , .lookback_window = 6
                                         , .lookforward_window = 0
                                         , .phenotyping_features = F
                                         , .is_a_large_dataset = F
                                         )

  visit <- visit %>% filter(PATIENT_NUM %in% c(ehr_patients$PATIENT_NUM)) %>%
    mutate(month = floor(days_since_t0/30))

  .month_EDSS <- 6
  edss <- visit%>%select(PATIENT_NUM,month,EDSS)
  edss_causal<-left_join(edss,cohort_time_disability,by=c("PATIENT_NUM"))%>%
    filter(month >= months_since_t0 - .month_EDSS
           & month <= months_since_t0
    )%>%
    arrange(PATIENT_NUM, months_since_t0, month)%>% 
    group_by(PATIENT_NUM,months_since_t0) %>% 
    summarize(Average_EDSS = mean(EDSS)
              , Min_EDSS = min(EDSS)
              , Max_EDSS = max(EDSS)
              , Median_EDSS = median(EDSS)
              , N_EDSS = n()
              , First_EDSS = EDSS[which.min(month)]
              , First_EDSS_dt = min(month)
              # , Recent_PostDMT_PDDS = max(date)
              , Recent_EDSS_dt = max(month)
    ) %>% 
    ungroup()

  cohort_EDSS<-edss_causal%>%
            select(PATIENT_NUM,months_since_t0,Median_EDSS)%>%
            right_join(cohort_time_disability,by=c("PATIENT_NUM","months_since_t0"))%>%
            mutate(score=Median_EDSS)%>%
            select(-Median_EDSS)%>%
            arrange(PATIENT_NUM,months_since_t0)

  .prefix<-paste0("edss_latte_df_lookback",.month_EDSS,"mo_")
  Latte_df_KG_ONCE <- disability_analytic_output$X %>% select(c(disability_analytic_output$EHR_fts,disability_analytic_output$NLP_fts,"Utilization_EHR","Utilization_NLP"))
  Latte_df_KG_ONCE_EDSS <- cbind(data.frame(ID = disability_analytic_output$ID,
                                       T=disability_analytic_output$T, 
                                       Y = ifelse(cohort_EDSS$score>=0,cohort_EDSS$score,NA)), Latte_df_KG_ONCE)

  Latte_df_KG_ONCE_EDSS$month_since_first_MS_day <- disability_analytic_output$T
  Latte_df_KG_ONCE_EDSS <- Latte_df_KG_ONCE_EDSS %>%
    select(ID, T, Y, month_since_first_MS_day, everything())

  #write.csv(Latte_df_KG_ONCE_EDSS,here("Data","Forlatte","EDSS",paste0(.prefix,"KG_ONCE_test.csv")),row.names = F)
  saveRDS(Latte_df_KG_ONCE_EDSS,file=here("Data","Forlatte","EDSS",paste0(.prefix,"KG_ONCE_test.RDS")))
  
  #write.csv(c(disability_analytic_output$EHR_fts,
  #            disability_analytic_output$NLP_fts),here("Data","Forlatte","EDSS",paste0(.prefix,"KG_ONCE_fts.csv")),row.names = F)
  #write.csv(c("Utilization_EHR","month_since_first_MS_day"),here("Data","Forlatte","EDSS",paste0(.prefix,"demo_KG_fts.csv")),row.names = F)
  #write.csv(c("Utilization_EHR","Utilization_NLP","month_since_first_MS_day"),here("Data","Forlatte","EDSS",paste0(.prefix,"demo_KG_ONCE_fts.csv")),row.names = F)

# PDDS
  fts_dir<-"/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/04PDDS_Imputation"
  .incl_fts <- read.csv(here(fts_dir,"Data","Forlatte","PDDS","PDDS_latte_df_lookback6mo_KG_fts.csv"))$x
  .incl_nlp_fts <- read.csv(here(fts_dir,"Data","Forlatte","PDDS","PDDS_latte_df_lookback6mo_KG_ONCE_fts.csv"))%>%
    filter(substr(x, 1, 4) %nin% c("PheC", "RXNO", "LOIN", "CCS:")) %>% select(x) %>% unlist()
  names(.incl_nlp_fts) <- NULL
  print(paste("There are",length(.incl_fts),
              "codified features and",length(.incl_nlp_fts),"NLP features."))
  
  disability_analytic_output <- analytic_wrangling_unsuper(.analytic_df = cohort_time_disability
                                                           , pre_process = F
                                                           , .EHR_trim = 0.9
                                                           , .NLP = T
                                                           , .EHR_all = F
                                                           , .NLP_all = F
                                                           , .import_NLP = F
                                                           , .lookback_window = 6
                                                           , .lookforward_window = 0
                                                           , .phenotyping_features = F
                                                           , .is_a_large_dataset = F
  )
  
  
  .month_PDDS <- 6
  PDDS <- visit%>%select(PATIENT_NUM,month,PDDS)
  PDDS_causal<-left_join(PDDS,cohort_time_disability,by=c("PATIENT_NUM"))%>%
    filter(month >= months_since_t0 - .month_PDDS
           & month <= months_since_t0
    )%>%
    arrange(PATIENT_NUM, months_since_t0, month) %>% 
    group_by(PATIENT_NUM,months_since_t0) %>% 
    summarize(Average_PDDS = mean(PDDS)
              , Min_PDDS = min(PDDS)
              , Max_PDDS = max(PDDS)
              , Median_PDDS = median(PDDS)
              , N_PDDS = n()
              , First_PDDS = PDDS[which.min(month)]
              , First_PDDS_dt = min(month)
              # , Recent_PostDMT_PDDS = max(date)
              , Recent_PDDS_dt = max(month)
    ) %>% 
    ungroup()
  
  cohort_PDDS<-PDDS_causal%>%
    select(PATIENT_NUM,months_since_t0,Median_PDDS)%>%
    right_join(cohort_time_disability,by=c("PATIENT_NUM","months_since_t0"))%>%
    mutate(score=Median_PDDS)%>%
    select(-Median_PDDS)%>%
    arrange(PATIENT_NUM,months_since_t0)
  
  .prefix<-paste0("PDDS_latte_df_lookback",.month_PDDS,"mo_")
  Latte_df_KG_ONCE <- disability_analytic_output$X %>% select(c(disability_analytic_output$EHR_fts,disability_analytic_output$NLP_fts,"Utilization_EHR","Utilization_NLP"))
  Latte_df_KG_ONCE_PDDS <- cbind(data.frame(ID = disability_analytic_output$ID,
                                            T=disability_analytic_output$T, 
                                            Y = ifelse(cohort_PDDS$score>=0,cohort_PDDS$score,NA)), Latte_df_KG_ONCE)
  
  Latte_df_KG_ONCE_PDDS$month_since_first_MS_day <- disability_analytic_output$T
  Latte_df_KG_ONCE_PDDS <- Latte_df_KG_ONCE_PDDS %>%
    select(ID, T, Y, month_since_first_MS_day, everything()) %>%
    mutate(Y = as.numeric(Y))
  
  saveRDS(Latte_df_KG_ONCE_PDDS,file=here("Data","Forlatte","PDDS",paste0(.prefix,"KG_ONCE_test.RDS")))
  
  
  
  
  # set up dataframe for imputation: prior 3 yrs post 2 yrs (e.g. first_treatment_month=10, 10-6x5,10-6x4,10-6x3,10-6x2,10-6x1,10,10+6x1,10+6x2,10+6x3,10+6x4)
  cohort_time_subtype <- cohort_time%>%
    arrange(PATIENT_NUM,first_treatment_month)%>%
    mutate(months_since_t0=first_treatment_month-12,
           month_since_first_MS_day=months_since_t0)
  
  # Reset row names
  rownames(cohort_time_subtype) <- NULL
  
# subtype
  fts_dir<-"/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/06Subtype_Imputation"
  .incl_fts <- read.csv(here(fts_dir,"Data","Forlatte","subtype","subtype_latte_df_lookback24mo_KG_fts.csv"))$x
  .incl_nlp_fts <- read.csv(here(fts_dir,"Data","Forlatte","subtype","subtype_latte_df_lookback24mo_KG_ONCE_fts.csv"))%>%
    filter(substr(x, 1, 4) %nin% c("PheC", "RXNO", "LOIN", "CCS:")) %>% select(x) %>% unlist()
  names(.incl_nlp_fts) <- NULL
  print(paste("There are",length(.incl_fts),
              "codified features and",length(.incl_nlp_fts),"NLP features."))
  
  subtype_analytic_output <- analytic_wrangling_unsuper(.analytic_df = cohort_time_subtype
                                                        , pre_process = F
                                                        , .EHR_trim = 0.9
                                                        , .NLP = T
                                                        , .EHR_all = F
                                                        , .NLP_all = F
                                                        , .import_NLP = F
                                                        , .lookback_window = 12
                                                        , .lookforward_window = 12
                                                        , .phenotyping_features = F
                                                        , .is_a_large_dataset = F
  )
  
  visit <- visit %>% filter(PATIENT_NUM %in% c(ehr_patients$PATIENT_NUM)) %>%
    mutate(month = floor(days_since_t0/30))
  
  .month_subtype <- 24
  subtype <- visit%>%select(PATIENT_NUM,month,subtype)
  subtype_causal<-left_join(subtype,cohort_time_subtype,by=c("PATIENT_NUM"))%>%
    filter(month >= first_treatment_month - .month_subtype/12
           & month <= first_treatment_month + .month_subtype/12
    )%>%
    arrange(PATIENT_NUM, first_treatment_month, month) %>% 
    group_by(PATIENT_NUM,first_treatment_month) %>% 
    summarize(subtype = calculate_mode(subtype),
              , Recent_subtype_dt = max(month)
    ) %>% 
    ungroup() %>%
    filter(!is.na(subtype))
  
  cohort_subtype<-subtype_causal%>%
    #mutate(months_since_t0=first_treatment_month)%>%
    select(PATIENT_NUM,first_treatment_month,subtype)%>%
    right_join(cohort_time_subtype,by=c("PATIENT_NUM","first_treatment_month"))%>%
    mutate(score=subtype)%>%
    select(-subtype)%>%
    arrange(PATIENT_NUM,months_since_t0)%>%
    select(-months_since_t0)
  
  .prefix<-paste0("subtype_latte_df_lookback",.month_subtype,"mo_")
  Latte_df_KG_ONCE <- subtype_analytic_output$X %>% select(c(subtype_analytic_output$EHR_fts,subtype_analytic_output$NLP_fts,"Utilization_EHR","Utilization_NLP"))
  Latte_df_KG_ONCE_subtype <- cbind(data.frame(ID = subtype_analytic_output$ID,
                                               T=subtype_analytic_output$T, 
                                               Y = ifelse(cohort_subtype$score>=0,cohort_subtype$score,NA)), Latte_df_KG_ONCE)
  
  Latte_df_KG_ONCE_subtype$month_since_first_MS_day <- subtype_analytic_output$T
  Latte_df_KG_ONCE_subtype <- Latte_df_KG_ONCE_subtype %>%
    select(ID, T, Y, month_since_first_MS_day, everything())
  
  #write.csv(Latte_df_KG_ONCE_subtype,here("Data","Forlatte","subtype",paste0(.prefix,"KG_ONCE_test.csv")),row.names = F)
  saveRDS(Latte_df_KG_ONCE_subtype,file=here("Data","Forlatte","subtype",paste0(.prefix,"KG_ONCE_test.RDS")))
  
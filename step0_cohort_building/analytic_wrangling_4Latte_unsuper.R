
analytic_wrangling_unsuper <- function(.analytic_df
                                       , pre_process = T
                                       # , .ehr_cor_threshold = 0.5
                                       # , .nlp_cor_threshold = 0.5
                                       , .lookback_window = dmonths(6)
                                       , .lookforward_window = dmonths(6)
                                       , .EHR_trim = 0.9
                                       , .NLP = T
                                       , .EHR_all = F
                                       , .NLP_all = F
                                       , .import_NLP = F # only T if need to re-import NLP data (slow process, large file)
                                       , .import_ehr = F
                                       , .phenotyping_features = T
                                       , .is_a_large_dataset = T
){
  
  # .incl_demo_fts <- c("disease_duration_firstsymp","disease_duration_firstdiag","nonhispanic_ethnicity","White_NonHispanic","subject_sex_ch","month_since_first_MS_day") 
  .incl_demo_fts <- c("month_since_first_MS_day") 
  
  ms_patients <- unique(.analytic_df$PATIENT_NUM) %>% unlist()
  
  # Used to filter out the useless months from EHR & NLP
  print("Wash out the ehr and nlp data (1) outside the refined date range; (2) features not in the preset list; (3) with prevalence of less than 10% in the refined MS patient cohort+refined date range")
  month_ranges <- .analytic_df %>%
    group_by(PATIENT_NUM) %>%
    summarize(min_month = min(months_since_t0)-.lookback_window, max_month = max(months_since_t0)+.lookforward_window)
  
  
  if("ehr_raw" %nin% ls(envir = .GlobalEnv) | .import_ehr){
    data_dir <- "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/00SHARE_created"
    print("Importing EHR data to Global environment (bottleneck step, ideally set .import_ehr to F and previously import EHR file to avoid redundant, intensive import step")
    ehr_raw <- read_parquet(here(data_dir,"all_ehr_cleaned_ms.parquet"))
    print(paste("There are",length(unique(ehr_raw$PATIENT_NUM)),"patients with at least one MS ICD code in the codified dataset."))
    assign("ehr_raw", ehr_raw, envir=.GlobalEnv)
  }
  ehr = ehr_raw
  ehr$start_month <- ehr$months_since_t0
  ehr$months_since_t0 <- NULL
  # wash out step
  ehr <-  ehr %>% filter(ehr$PATIENT_NUM %in% ms_patients) %>%
    inner_join(month_ranges, by = "PATIENT_NUM") %>%
    filter(start_month >= min_month & start_month <= max_month) %>% 
    filter(feature_id %in% .incl_fts)
  ehr_ft_prevalence <- ehr %>% 
    group_by(feature_id) %>% 
    summarise(patient_count = n_distinct(PATIENT_NUM)) %>%
    filter(patient_count>=(1-.EHR_trim)*length(unique(ehr$PATIENT_NUM)))
  ehr <- ehr %>% filter(feature_id %in% ehr_ft_prevalence$feature_id)
  #.incl_fts <- c(ehr_ft_prevalence$feature_id)
  print(paste("There are",length(unique(ehr$PATIENT_NUM)),"remaining patients that are in the built cohort (w codified)."))
  
  ehr = setDT(ehr) # fread function not completing import, read_csv preferred for now 
  
  if("NLP_raw" %nin% ls(envir = .GlobalEnv) | .import_NLP){
    data_dir <- "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/00SHARE_created"
    print("Importing NLP data to Global environment (bottleneck step, ideally set .import_NLP to F and previously import NLP file to avoid redundant, intensive import step")
    NLP_raw <- read_parquet(here(data_dir,"all_nlp_cleaned_ms.parquet"))
    print(paste("There are",length(unique(NLP_raw$PATIENT_NUM)),"patients with at least one MS ICD code in the nlp dataset."))
    assign("NLP_raw", NLP_raw, envir=.GlobalEnv)
  }
  NLP <- NLP_raw
  NLP$start_month <- NLP$months_since_t0
  NLP$months_since_t0 <- NULL
  NLP$feature_id <- NLP$CUI
  NLP$CUI <- NULL
  NLP <-  NLP %>% filter(NLP$PATIENT_NUM %in% ms_patients) %>%
    inner_join(month_ranges, by = "PATIENT_NUM") %>%
    filter(start_month >= min_month & start_month <= max_month) %>% 
    filter(feature_id %in% .incl_nlp_fts)
  nlp_ft_prevalence <- NLP %>% 
    group_by(feature_id) %>% 
    summarise(patient_count = n_distinct(PATIENT_NUM)) %>%
    filter(patient_count>=(1-.EHR_trim)*length(unique(NLP$PATIENT_NUM)))
  NLP <- NLP %>% filter(feature_id %in% nlp_ft_prevalence$feature_id)
  #.incl_nlp_fts <- c(nlp_ft_prevalence$feature_id)
  print(paste("There are",length(unique(NLP$PATIENT_NUM)),"remaining patients that are in the built cohort (w nlp)."))
  NLP = setDT(NLP) # fread function not completing import, read_csv preferred for now 
  
  ehr.analytic = ehr
  
  ## Codified/Correlated Subset ####
  ehr_valid <- ehr.analytic %>% 
    inner_join(.analytic_df[,c("PATIENT_NUM", "months_since_t0")], by="PATIENT_NUM"
               , relationship="many-to-many"
    ) %>% 
    filter(start_month <= months_since_t0 + .lookforward_window
           & start_month >= months_since_t0 - .lookback_window
    )
  
  .ehr_ft_colnames <- unique(ehr_valid$feature_id)
  
  ehr_count <- ehr_valid %>%
    filter(feature_id %in% .ehr_ft_colnames
           #& substr(feature_id, 1, 4) %in% c("PheC", "RXNO", "LOIN", "CCS:")
    ) %>%
    group_by(PATIENT_NUM, feature_id, months_since_t0) %>% 
    summarize(n=sum(count),.groups = "drop")
  
  ehr_count = tidyr::spread(ehr_count, key = feature_id, value = n, fill = 0) 
  
  # ADD: deal with missingness of predetermined features
  if(any(.incl_fts %nin% .ehr_ft_colnames)){
    .zero_colnames <- .incl_fts[.incl_fts %nin% .ehr_ft_colnames]
    ehr_count <- ehr_count %>% mutate(!!!setNames(rep(0, length(.zero_colnames)), .zero_colnames))
    print(.zero_colnames)
  }
  
  ## NLP ####
  if(.NLP){
    NLP_pts = NLP[as.data.table(.analytic_df), on = .(PATIENT_NUM), nomatch = NULL, allow.cartesian = T] # inner_join
    # NLP_sub = NLP_pts[, .(PATIENT_NUM, start_month, feature_id) ,]
    NLP_sub = NLP_pts[start_month < months_since_t0 + .lookforward_window
                      & start_month >= months_since_t0 - .lookback_window
                      , .(PATIENT_NUM, start_month, feature_id, months_since_t0,count) ,]
    
    # rm(NLP_cui, NLP_pts)
    
    NLP_High_Count <- NLP_sub %>% 
      group_by(PATIENT_NUM, feature_id, months_since_t0) %>% 
      summarize(n=sum(count),.groups = "drop")
    
    .nlp_ft_colnames <- unique(NLP_High_Count$feature_id)
    
    nlp_high_count = tidyr::spread(NLP_High_Count, key = feature_id, value = n, fill = 0) 
    
    # ADD: deal with missingness of predetermined features
    if(any(.incl_nlp_fts %nin% .nlp_ft_colnames)){
      .zero_colnames <- .incl_nlp_fts[.incl_nlp_fts %nin% .nlp_ft_colnames]
      nlp_high_count <- nlp_high_count %>% mutate(!!!setNames(rep(0, length(.zero_colnames)), .zero_colnames))
      print(.zero_colnames)
    }
    
  }
  
  
  df_tot <- .analytic_df
  
  
  ehr_fts <- .incl_fts
  
  if(.NLP){
    
    analytic_df <- merge(df_tot, ehr_count, by.x = c("PATIENT_NUM", "months_since_t0"), by.y = c("PATIENT_NUM", "months_since_t0"), all.x = TRUE) %>%
      merge(.,nlp_high_count, by.x = c("PATIENT_NUM", "months_since_t0"), by.y = c("PATIENT_NUM", "months_since_t0"), all.x = TRUE)
    
  }else{
    analytic_df <-  merge(df_tot, ehr_count, by.x = c("PATIENT_NUM", "months_since_t0"), by.y = c("PATIENT_NUM", "months_since_t0"), all.x = TRUE)
  }
  
  #analytic_df <- analytic_df[!is.na(analytic_df$score),]
  if(.NLP){
    analytic_df[.incl_nlp_fts][is.na(analytic_df[.incl_nlp_fts])] <- 0
  }
  analytic_df[.incl_fts][is.na(analytic_df[.incl_fts])] <- 0
  
  ## Cleaning up X dataframe #### 
  
  colnames(analytic_df)[1] <- "PATIENT_NUM"
  
  if(.NLP){
    X = analytic_df[,c("PATIENT_NUM"
                       , .incl_demo_fts
                       , .incl_fts
                       , .incl_nlp_fts
    )] %>% 
      select(-PATIENT_NUM)
  }else{
    X = analytic_df[,c("PATIENT_NUM"
                       , .incl_demo_fts
                       , .incl_fts
    )] %>% 
      select(-PATIENT_NUM)
  }
  
  
  #colnames(X)[colnames(X) == "N_MS_PheCodes"] <- "PheCode:335"
  #.incl_fts <- c("PheCode:335",.incl_fts)
  if("C0026769" %in% colnames(X)){
    X[is.na(X$C0026769), "C0026769"] <- 0
  }
  
  X$Utilization_EHR = rowSums(X[,.incl_fts])
  if(.NLP){
    X$Utilization_NLP = rowSums(analytic_df[,.incl_nlp_fts])
  }
  
  # Pre-processing #### 
  
  if(pre_process){
    X_preproc <- X %>% mutate(across(-all_of(.incl_demo_fts), 
                                     ~ (.x - mean(.x, na.rm = TRUE)) / sd(.x, na.rm = TRUE)
    )
    )
  }else{
    X_preproc <- X 
    
  }
  
  # Output ####
  message("Output data.frame = analytic_df")
  message("Design matrix = X; Outcome vector Y; Dataframe object of [X,Y] in analytic_df")
  
  return(list(X = X_preproc, Y = analytic_df$score
              ,  T = analytic_df$month_since_first_MS_day
              , months_since_t0 = analytic_df$months_since_t0
              , first_MS_month = analytic_df$first_MS_month
              ,  ID = analytic_df$PATIENT_NUM
              , analytic_df = analytic_df
              , demo_fts = .incl_demo_fts
              , EHR_fts = .incl_fts
              , NLP_fts = .incl_nlp_fts
              , input_df = .analytic_df))
  
  
}


# Running (1) benchmark, (2) latte and (3) ensemble to impute outcome outcome: pre-treatment and post-treatment
## Modified by Amiee
## Updated March.13.2024

# Data_preparation for running LATTE imputed outcome: pre-treatment and post-treatment
## Modified by Amiee
## Updated March.13.2024

.libPaths("/home/feh370/R-4.3.1/library")

# Packages
if("pacman" %in% installed.packages()){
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
data_dir <- "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS"
code_dir <- "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS"
source(here(share_dir,"Code/s0_load_packages.R")) 

cat("Initial wd:", getwd())
cat("Set wd:", getwd())

# parameters
  .month <- .month_PDDS <- 6
  .model = "KG_ONCE"
  num_rep_PDDS = 15
  .prefix = paste0("PDDS_latte_df_lookback",.month_PDDS,"mo_")
  threshold<-4

  .results_subdir <- "BCD_NTZ_0916"

source(here("../04PDDS_Imputation/Code/Ensemble/step4_load_NewData_create_silver.R")) # func: load_dat_create_silver
source(here("../04PDDS_Imputation/Code/Ensemble/step4_load_NewData_impute_benchmark.R")) # func: load_dat_impute_benchmark
source(here("../04PDDS_Imputation/Code/Ensemble/step4_load_NewData_call_latte.R")) # func: load_dat_impute_latte
source(here("../04PDDS_Imputation/Code/Ensemble/step4_load_NewData_impute_latte.R")) # func: load_dat_impute_latte
source(here("../04PDDS_Imputation/Code/Ensemble/step5_load_NewData_impute_ensemble.R")) # func: load_dat_impute_ensemble

### load data
  latte_code_dir <- here(data_dir,"Code/latte_imputation_notraining")
  data_dir_pdds_latte <- here(code_dir,"Data","Forlatte","PDDS",paste0("PDDS_latte_df_lookback_KG_ONCE_test_ready2input.csv"))
  output_dir_latte <- here(code_dir,"Results",.results_subdir,"Latte_result","pdds",paste0("PDDS_6_KG_ONCE"))
  df_pdds_benchmark <-  readRDS(here(code_dir,"Data","Forlatte","PDDS",paste0("PDDS_latte_df_lookback",.month_PDDS,"mo","_KG_ONCE_test.RDS")))
  
  print("Warning: month_since_first_MS_day should be strictly larger than 0")
  df_pdds_benchmark$month_since_first_MS_day<-pmax(df_pdds_benchmark$month_since_first_MS_day,0)
### predict
  # add silver
  load_dat_create_silver(df_pdds_benchmark, here("../04PDDS_Imputation/Results", "Benchmark_result","PDDS"), data_dir_pdds_latte, num_rep_PDDS, threshold)
  
  # benchmark
  pred_pdds_benchmark <- load_dat_impute_benchmark(df_pdds_benchmark, here("../04PDDS_Imputation/Results", "Benchmark_result","PDDS"),threshold)
  pred_pdds_benchmark$month<-pred_pdds_benchmark$T
  pred_pdds_benchmark$T<-rep(1:10,n_distinct(pred_pdds_benchmark$ID))
  
  # latte
  load_dat_call_latte(data_dir_pdds_latte, output_dir_latte,latte_code_dir,identifier = paste0("pdds"),threshold=threshold,oname = "pdds",ename = "pdds")
  message("need to wait sometime until LATTE output files are ready!Approximately 5 minutes!")
  pred_pdds_latte <- load_dat_impute_latte(output_dir_latte, "pdds")
  
  # data merging
  df_pdds_ensemble <- left_join(pred_pdds_benchmark, pred_pdds_latte, by = c("ID", "T")) %>% select(-Y_label)

  # ensemble
  pred_pdds_ensemble <- load_dat_impute_ensemble(df_pdds_ensemble, here("../04PDDS_Imputation/Results", "Ensemble_result","PDDS",paste0("PDDS_result_",.month_PDDS,"mo_",.model)))

  # aggregate dataframe and save
  df_pdds_ensemble$ensemble_pred <- pred_pdds_ensemble
  
  df_pdds_ensemble<-df_pdds_ensemble%>%
    select(ID,T,Y,month,everything())
  
  saveRDS(df_pdds_ensemble, file=here(code_dir,"Results",.results_subdir,"Ensemble_result","pdds",paste0("PDDS_",.month_PDDS,".RDS")))

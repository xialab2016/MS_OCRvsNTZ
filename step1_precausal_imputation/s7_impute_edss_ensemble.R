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
.month <- .month_EDSS <- 6
.model = "KG_ONCE"
num_rep_EDSS = 20
.prefix = paste0("edss_latte_df_lookback",.month_EDSS,"mo_")
threshold<-4

.results_subdir <- "BCD_NTZ_1028"

source(here("../01EDSS_Imputation_new/Code/Ensemble/step4_load_NewData_create_silver.R")) # func: load_dat_create_silver
source(here("../01EDSS_Imputation_new/Code/Ensemble/step4_load_NewData_impute_benchmark.R")) # func: load_dat_impute_benchmark
source(here("../01EDSS_Imputation_new/Code/Ensemble/step4_load_NewData_call_latte.R")) # func: load_dat_impute_latte
source(here("../01EDSS_Imputation_new/Code/Ensemble/step4_load_NewData_impute_latte.R")) # func: load_dat_impute_latte
source(here("../01EDSS_Imputation_new/Code/Ensemble/step5_load_NewData_impute_ensemble.R")) # func: load_dat_impute_ensemble

### load data
latte_code_dir <- here(data_dir,"Code/latte_imputation_notraining")
data_dir_edss_latte <- here(code_dir,"Data","Forlatte","EDSS",paste0("edss_latte_df_lookback_KG_ONCE_test_ready2input.csv"))
output_dir_latte <- here(code_dir,"Results",.results_subdir,"Latte_result","edss",paste0("EDSS_6_KG_ONCE_threshold4"))
df_edss_benchmark <-  readRDS(here(code_dir,"Data","Forlatte","EDSS",paste0("edss_latte_df_lookback",.month_EDSS,"mo","_KG_ONCE_test.RDS"))) #read_csv(here(code_dir,"Data","Forlatte","EDSS",paste0("edss_latte_df_lookback",.month_EDSS,"mo","_KG_ONCE_test.csv")))

print("Warning: month_since_first_MS_day should be strictly larger than 0")
df_edss_benchmark$month_since_first_MS_day<-pmax(df_edss_benchmark$month_since_first_MS_day,0)
### predict
# add silver
load_dat_create_silver(df_edss_benchmark, here("../01EDSS_Imputation_new/Results", "Benchmark_result","EDSS","Models",paste0("threshold_",threshold)), data_dir_edss_latte, num_rep_EDSS, threshold)

# benchmark
pred_edss_benchmark <- load_dat_impute_benchmark(df_edss_benchmark, here("../01EDSS_Imputation_new/Results", "Benchmark_result","EDSS","Models",paste0("threshold_",threshold)), threshold)
pred_edss_benchmark$month<-pred_edss_benchmark$T
pred_edss_benchmark$T<-rep(1:10,n_distinct(pred_edss_benchmark$ID))

# latte
load_dat_call_latte(data_dir_edss_latte, output_dir_latte,latte_code_dir,identifier = paste0("edss_threshold",threshold,"_"),threshold=threshold,oname = "edss",ename = "edss")
message("need to wait sometime until LATTE output files are ready!Approximately 5 minutes!")
pred_edss_latte <- load_dat_impute_latte(output_dir_latte, "edss")

# data merging
df_edss_ensemble <- left_join(pred_edss_benchmark, pred_edss_latte, by = c("ID", "T")) %>% select(-Y_label)

# ensemble
pred_edss_ensemble <- load_dat_impute_ensemble(df_edss_ensemble, here("../01EDSS_Imputation_new/Results", "Ensemble_result","EDSS",paste0("edss_result_",.month,"_",.model, "_threshold_",threshold)))

# aggregate dataframe and save
df_edss_ensemble$ensemble_pred <- pred_edss_ensemble

df_edss_ensemble<-df_edss_ensemble%>%
                  select(ID,T,Y,month,everything())

# write.csv(df_edss_ensemble, file=here(code_dir,"Results",.results_subdir,"Ensemble_result","edss",paste0("EDSS_",.month_EDSS,".csv")))
saveRDS(df_edss_ensemble, file=here(code_dir,"Results",.results_subdir,"Ensemble_result","edss",paste0("EDSS_",.month_EDSS, "_threshold_",threshold,".RDS")))


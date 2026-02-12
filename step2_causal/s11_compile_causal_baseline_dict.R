# Data_preparation: baseline raw
## Modified by Amiee
## Updated Sep.23.2024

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

# file_key<-"complete_demo"
evaluation_yrs<-2

# input
full_data<-readRDS(here("Data", "cohort", paste0("causal_cohort_complete_demo_",evaluation_yrs,"yr.RDS")))%>%
  mutate(A = as.numeric(treatment_desc != "NATALIZUMAB"))

subtype_info<-rbind(read_csv(here("Data","cohort",paste0("cohort_bcd_subtype.csv"))),
                    read_csv(here("Data","cohort",paste0("cohort_ntz_subtype.csv"))))%>%
              select(PATIENT_NUM,subtype)%>%
              mutate(subtype=as.numeric(subtype==1))

feature_set0<-c("PATIENT_NUM","treatment_desc","A","first_treatment_month","PreDMT_ensemble_subtype")
feature_set1<-c("relative_calendar_yrs","subject_sex_ch","Age_at_DMT_Initiation","Disease_Duration","White_NonHispanic","subtype")
feature_set2<-c("PreDMT_ensemble_edss","PreDMT_ensemble_pdds","PreDMT_edss","PreDMT_pdds",
                "PostDMT_ensemble_edss","PostDMT_ensemble_pdds","PostDMT_edss","PostDMT_pdds","Utilization_EHR","Utilization_NLP")
feature_set3<-colnames(full_data)[grepl("PheCode|RXNORM|CCS|LOINC|^C[0-9]{4,}", colnames(full_data))]

input_data<-full_data%>%left_join(subtype_info,by="PATIENT_NUM")%>%
      select(c(all_of(feature_set0),all_of(feature_set1),all_of(feature_set2),all_of(feature_set3)))%>%
      mutate(subject_sex_ch=as.numeric(subject_sex_ch=="F"))


# format dictionary
dict.dir =  "/n/data1/hsph/biostat/celehs/lab/feh370/other/UPMC_MS/Dictionary"
all.fts.file = "all_ms_dictionary.csv"
dict <- read_csv(here(dict.dir,all.fts.file))%>%select(-"...1")

demo.var = c(feature_set1,feature_set2)
print("demo.descr can be inputted by users")
demo.descr = c(feature_set1, c(
  "Pre-DMT ensemble predicted probability for moderate to severe EDSS",
  "Pre-DMT ensemble predicted probability for moderate to severe PDDS",
  "Pre-DMT probability for severe EDSS",
  "PreDMT_pdds" = "Pre-DMT probability for moderate to severe PDDS",
  "PostDMT_ensemble_edss" = "Post-DMT predicted probability for moderate to severe EDSS score.",
  "PostDMT_ensemble_pdds" = "Post-DMT predicted probability for moderate to severe PDDS score.",
  "PostDMT_edss" = "Post-DMT actual EDSS score.",
  "PostDMT_pdds" = "Post-DMT actual PDDS score.",
  "Utilization_EHR" = "Utilization of EHR data.",
  "Utilization_NLP" = "Utilization of NLP data."
))

dict_demo <- data.frame(
  code = demo.var,
  desc = demo.var
)

dict_demo<-data.frame(cbind(dict_demo, rep("demo",nrow(dict_demo))))
colnames(dict_demo)<-c("code","desc","group")
dict_cohort<-rbind(dict_demo,dict[match(feature_set3,dict$code),])

A=input_data$A

save(input_data,dict_cohort,A,feature_set0,feature_set1,feature_set2,feature_set3,file=here("Data","cohort",paste0("causal_cohort_dict_complete_demo_",evaluation_yrs,"yr.Rdata")))

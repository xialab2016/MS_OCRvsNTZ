.libPaths("/home/feh370/R-4.3.1/library")

if("pacman" %in% installed.packages()[,1]){
  library(pacman)
}else{
  install.packages("pacman")
  library(pacman)
}

pacman::p_load(here,dplyr,PRROC, pROC, readr)
library(ggplot2)

setwd("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/")

select <- dplyr::select # Resolve conflict with MASS ridge function
summarize <- dplyr::summarize # Resolve conflict with Hmisc
union = dplyr::union # silent conflict with lubridate
`%nin%` <- Negate(`%in%`)

results_subdir <- "BCD_NTZ_0525"
evaluation_yrs <- 2
outcome <- "PostDMT_edss"

# Load input data (assuming the input filename is needed here)
input_filename <- here("Data", "cohort", paste0("causal_cohort_dict_complete_demo_", evaluation_yrs, "yr_baseline_mean_adjusted.RDS"))
load(input_filename)

# Filter data and group by year_group, DMT group, and outcome to get counts of 0's and 1's
target_cohort_subtype=rbind(read_csv(here("Data","cohort",paste0("cohort_bcd_subtype.csv"))),
                            read_csv(here("Data","cohort",paste0("cohort_ntz_subtype.csv"))))%>%
  select(PATIENT_NUM,subtype,treatment_start_month)%>%
  mutate(rrms=as.numeric(subtype==1))%>%
  left_join(input_data[,c("PATIENT_NUM","treatment_desc","PostDMT_edss")],by="PATIENT_NUM")%>%
  mutate(DMT_Initialization=treatment_start_month) %>% 
  filter(treatment_start_month >= as.Date("2012-01-01"))


df <- target_cohort_subtype
df$DMT_Initialization <- as.Date(df$DMT_Initialization)

# Create a new column for 3-year intervals starting from 2006
df <- df %>%
  mutate(year_group = cut(as.numeric(format(DMT_Initialization, "%Y")),
                          breaks = seq(2012, max(as.numeric(format(DMT_Initialization, "%Y"))+2, na.rm=TRUE), by=3),
                          labels = paste(seq(2012, max(as.numeric(format(DMT_Initialization, "%Y"))+2, na.rm=TRUE)-3, by=3),
                                         seq(2014, max(as.numeric(format(DMT_Initialization, "%Y"))+2, na.rm=TRUE), by=3), sep="-"),
                          right = FALSE))

# Summarize the overall and RRMS populations by drug and 3-year interval
non_rrms_data <- df %>%
  filter(rrms != 1) %>%
  group_by(year_group, treatment_desc) %>%
  summarise(non_rrms_pop = n())

rrms_data <- df %>%
  filter(rrms == 1) %>%
  group_by(year_group, treatment_desc) %>%
  summarise(rrms_pop = n())


# Merge the non_rrms and RRMS populations into one dataframe
combined_data <- merge(non_rrms_data, rrms_data, by = c("year_group", "treatment_desc"), all.x = TRUE)


# Melt the data for easier plotting
combined_long <- combined_data %>%
  tidyr::pivot_longer(cols = c(non_rrms_pop, rrms_pop),
                      names_to = "population_type",
                      values_to = "count")

# Define better labels
combined_long$population_type <- factor(combined_long$population_type,
                                        levels = c("non_rrms_pop", "rrms_pop"),
                                        labels = c("Non-RRMS Population", "RRMS Population"))

# Create a stacked bar chart with facets for non_rrms and RRMS populations
ggplot(combined_long, aes(x = year_group, y = count, fill = treatment_desc)) +
  geom_bar(stat = "identity", position = "stack") +  # Use stacked bars for each treatment
  facet_wrap(~ population_type, scales = "free_y") +  # Facet for non_rrms vs RRMS population
  scale_fill_manual(values = c("skyblue", "orange", "lightgreen")) +  # Use a color palette for distinct colors
  theme_minimal(base_size = 15) +  # Clean theme with larger text for readability
  labs(title = "", #Patient Breakdown by DMT and DMT Initialization Year
       x = "DMT Initialization Year",
       y = "Patient Count",
       fill = "Treatment") +
  theme(legend.position = "top",  # Move legend to the top for better visibility
        strip.text = element_text(size = 14, face = "bold"))  # Style facet labels


cohort <- rbind(
  read_csv(here("Data", "cohort", "cohort_bcd_complete_demo_sub_2006_2020.csv")),
  read_csv(here("Data", "cohort", "cohort_ntz_complete_demo_sub_2006_2020.csv"))
) %>%
  mutate(subtype=impute_subtype)%>%
  select(PATIENT_NUM, treatment_desc, treatment_start_month, subtype) %>%
  filter(subtype==1) %>% 
  filter(treatment_start_month >= as.Date("2012-01-01"))

load(here("Results",results_subdir,"ATE",paste0("causal_cohort_","imputed_rrms_2012_2020_noRTX_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_","imputed_rrms_2012_2020_noRTX_",evaluation_yrs,"yr_summary.RData")))
t1_res <- res_file
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_","rrms_2012_2020_noRTX_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_","rrms_2012_2020_noRTX_",evaluation_yrs,"yr_summary.RData")))
t2_res <- res_file
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_","imputed_rrms_2012_2020_wRTX_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_","imputed_rrms_2012_2020_wRTX_",evaluation_yrs,"yr_summary.RData")))
t3_res <- res_file
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_","rrms_2012_2020_wRTX_",evaluation_yrs,"yr_all.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_","rrms_2012_2020_wRTX_",evaluation_yrs,"yr_summary.RData")))
t4_res <- res_file
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_","imputed_rrms_2012_2020_wRTX_",evaluation_yrs,"yr_all_allRTX.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_","imputed_rrms_2012_2020_wRTX_",evaluation_yrs,"yr_summary_allRTX.RData")))
t5_res <- res_file
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_","rrms_2012_2020_wRTX_",evaluation_yrs,"yr_all_allRTX.RData")))
load(here("Results",results_subdir,"ATE",paste0("causal_cohort_","rrms_2012_2020_wRTX_",evaluation_yrs,"yr_summary_allRTX.RData")))
t6_res <- res_file

# Baseline summary

cohort_ocr <- cohort %>% filter(PATIENT_NUM %in% t1$resSS$ATE_object$patient_id_keep) %>%
  left_join(.,input_data[,c("PATIENT_NUM","subject_sex_ch","PreDMT_ensemble_edss","relative_calendar_yrs","Age_at_DMT_Initiation","Disease_Duration","White_NonHispanic")],by="PATIENT_NUM")
cohort_ocr_total <- cohort %>%
  filter(treatment_desc != "RITUXIMAB") %>%
  summarise(n = n())%>%unlist(.)
paste0("A total of ",cohort_ocr_total,
       " patients with sufficient EHR data met the eligibility criteria. Of these, ",
       cohort_ocr_total-nrow(cohort_ocr)," patients with estimated propensity scores ≥ 0.99 or ≤ 0.01 were excluded from the analysis, resulting in a final analysis cohort of ",
       nrow(cohort_ocr)," patients. Among these, ",
       sum(cohort_ocr$subject_sex_ch==1)," (",
       round(sum(cohort_ocr$subject_sex_ch==1)/nrow(cohort_ocr)*100,2),"%) were female and ",
       sum(cohort_ocr$subject_sex_ch==0)," (",
       round(sum(cohort_ocr$subject_sex_ch==0)/nrow(cohort_ocr)*100,2),"%) were male. The mean age at baseline was ",
       round(mean(cohort_ocr$Age_at_DMT_Initiation),2)," years (standard deviation [SD]: ",
       round(sd(cohort_ocr$Age_at_DMT_Initiation),2),"). A total of ",
       sum(cohort_ocr$White_NonHispanic==1)," patients (",
       round(sum(cohort_ocr$White_NonHispanic==1)/nrow(cohort_ocr)*100,2),"%) were White non-Hispanic, and ",
       sum(cohort_ocr$White_NonHispanic==0)," (",
       round(sum(cohort_ocr$White_NonHispanic==0)/nrow(cohort_ocr)*100,2),"%) were of other racial/ethnic backgrounds. The mean duration of MS was ",
       round(mean(cohort_ocr$Disease_Duration),2)," years (SD: ",
       round(sd(cohort_ocr$Age_at_DMT_Initiation),2),"). The mean baseline imputed probability of moderate to severe disability was ",
       round(mean(cohort_ocr$PreDMT_ensemble_edss),2)," (SD: ",
       round(sd(cohort_ocr$PreDMT_ensemble_edss),2),").")


cohort_bcd <- cohort %>% filter(PATIENT_NUM %in% t3$resSS$ATE_object$patient_id_keep) %>%
  left_join(.,input_data[,c("PATIENT_NUM","subject_sex_ch","PreDMT_ensemble_edss","relative_calendar_yrs","Age_at_DMT_Initiation","Disease_Duration","White_NonHispanic")],by="PATIENT_NUM")
cohort_bcd_total <- cohort %>%
  summarise(n = n())%>%unlist(.)
paste0("A total of ",t5$resSS$ATE_object$n_control+t5$resSS$ATE_object$n_treat,
       " including all patients receiving RTX. Of these, ",
       t5$resSS$ATE_object$n_control+t5$resSS$ATE_object$n_treat-nrow(cohort_bcd)," patients with estimated propensity scores ≥ 0.99 or ≤ 0.01 were excluded from the analysis, resulting in a final analysis cohort of ",
       nrow(cohort_bcd)," patients. Among these, ",
       sum(cohort_bcd$subject_sex_ch==1)," (",
       round(sum(cohort_bcd$subject_sex_ch==1)/nrow(cohort_bcd)*100,2),"%) were female and ",
       sum(cohort_bcd$subject_sex_ch==0)," (",
       round(sum(cohort_bcd$subject_sex_ch==0)/nrow(cohort_bcd)*100,2),"%) were male. The mean age at baseline was ",
       round(mean(cohort_bcd$Age_at_DMT_Initiation),2)," years (standard deviation [SD]: ",
       round(sd(cohort_bcd$Age_at_DMT_Initiation),2),"). A total of ",
       sum(cohort_bcd$White_NonHispanic==1)," patients (",
       round(sum(cohort_bcd$White_NonHispanic==1)/nrow(cohort_bcd)*100,2),"%) were White non-Hispanic, and ",
       sum(cohort_bcd$White_NonHispanic==0)," (",
       round(sum(cohort_bcd$White_NonHispanic==0)/nrow(cohort_bcd)*100,2),"%) were of other racial/ethnic backgrounds. The mean duration of MS was ",
       round(mean(cohort_bcd$Disease_Duration),2)," years (SD: ",
       round(sd(cohort_bcd$Age_at_DMT_Initiation),2),"). The mean baseline imputed probability of moderate to severe disability was ",
       round(mean(cohort_bcd$PreDMT_ensemble_edss),2)," (SD: ",
       round(sd(cohort_bcd$PreDMT_ensemble_edss),2),").")

# Table 1: Balanced table
important_vars <- intersect(t1$resSS$ATE_object$PS.var,t1$resSS$ATE_object$OR.var)
dict_cohort[match(intersect(t1$resSS$ATE_object$PS.var,t1$resSS$ATE_object$OR.var),dict_cohort$code),]

baseline_table_unadjust <- read_csv(here("Results",results_subdir,"Baseline","Unadjusted_Baseline_A_Balance_complete_demo_sub_2012_2020_noRTX_2yrs.csv"))
baseline_table_balance <- read_csv(here("Results",results_subdir,"Baseline","IPW_adjusted_Baseline_A_Balance_complete_demo_sub_2012_2020_noRTX_2yrs.csv"))
baseline_table <- cbind(baseline_table_unadjust,baseline_table_balance[,3:5])
baseline_table_important <- baseline_table[match(important_vars,baseline_table$Var),]
write.csv(baseline_table_important,file=here("Results",results_subdir,"Baseline","Final_balanced_table_complete_demo_sub_2012_2020_noRTX_2yrs.csv"))

important_vars <- intersect(t3$resSS$ATE_object$PS.var,t3$resSS$ATE_object$OR.var)
dict_cohort[match(intersect(t3$resSS$ATE_object$PS.var,t3$resSS$ATE_object$OR.var),dict_cohort$code),]

baseline_table_unadjust <- read_csv(here("Results",results_subdir,"Baseline","Unadjusted_Baseline_A_Balance_complete_demo_sub_2012_2020_wRTX_2yrs.csv"))
baseline_table_balance <- read_csv(here("Results",results_subdir,"Baseline","IPW_adjusted_Baseline_A_Balance_complete_demo_sub_2012_2020_wRTX_2yrs.csv"))
baseline_table <- cbind(baseline_table_unadjust,baseline_table_balance[,3:10])
baseline_table_important <- baseline_table[match(important_vars,baseline_table$Var),]
write.csv(baseline_table_important,file=here("Results",results_subdir,"Baseline","Final_balanced_table_complete_demo_sub_2012_2020_wRTX_2yrs.csv"))

important_vars <- intersect(t5$resSS$ATE_object$PS.var,t5$resSS$ATE_object$OR.var)
dict_cohort[match(intersect(t5$resSS$ATE_object$PS.var,t5$resSS$ATE_object$OR.var),dict_cohort$code),]

baseline_table_unadjust <- read_csv(here("Results",results_subdir,"Baseline","Unadjusted_Baseline_A_Balance_complete_demo_sub_2012_2020_wRTX_2yrs_allRTX.csv"))
baseline_table_balance <- read_csv(here("Results",results_subdir,"Baseline","IPW_adjusted_Baseline_A_Balance_complete_demo_sub_2012_2020_wRTX_2yrs_allRTX.csv"))
baseline_table <- cbind(baseline_table_unadjust,baseline_table_balance[,3:10])
baseline_table_important <- baseline_table[match(important_vars,baseline_table$Var),]
write.csv(baseline_table_important,file=here("Results",results_subdir,"Baseline","Final_balanced_table_complete_demo_sub_2012_2020_wRTX_2yrs_allRTX.csv"))

# Table 2: structured output

paste0(
  "Based on the analysis using 2-year imputed probabilities of moderate to severe disability for the imputed RRMS population, we estimated the 2-year moderate to severe disability rates as ",
  round(t1_res$SS_ATE_treat*100, 2), "% (95% CI, ", 
  round(t1_res$NORMAL_SS_LOWER_treat*100, 2), "%–", 
  round(t1_res$NORMAL_SS_UPPER_treat*100, 2), "%) for OCR and ", 
  round(t1_res$SS_ATE_control*100, 2), "% (95% CI, ", 
  round(t1_res$NORMAL_SS_LOWER_control*100, 2), "%–", 
  round(t1_res$NORMAL_SS_UPPER_control*100, 2), "%) for NTZ, with a rate difference (OCR–NTZ) of ", 
  round(t1_res$SS_ATE*100, 2), "% (95% CI, ", 
  round(t1_res$NORMAL_SS_LOWER*100, 2), "%–", 
  round(t1_res$NORMAL_SS_UPPER*100, 2), "%) (Figure 1). This difference was statistically significant (p = ", 
  signif(2 * (1 - pnorm(abs(t1_res$SS_ATE / t1_res$SS_SD))), 4), "). Using the 2-year imputed probabilities of moderate to severe disability for the true RRMS population, we estimated the 2-year moderate to severe disability rates as ",
  round(t2_res$SS_ATE_treat*100, 2), "% (95% CI, ", 
  round(t2_res$NORMAL_SS_LOWER_treat*100, 2), "%–", 
  round(t2_res$NORMAL_SS_UPPER_treat*100, 2), "%) for OCR and ", 
  round(t2_res$SS_ATE_control*100, 2), "% (95% CI, ", 
  round(t2_res$NORMAL_SS_LOWER_control*100, 2), "%–", 
  round(t2_res$NORMAL_SS_UPPER_control*100, 2), "%) for NTZ, with a rate difference (OCR–NTZ) of ", 
  round(t2_res$SS_ATE*100, 2), "% (95% CI, ", 
  round(t2_res$NORMAL_SS_LOWER*100, 2), "%–", 
  round(t2_res$NORMAL_SS_UPPER*100, 2), "%) (Figure 1). This difference was statistically significant (p = ", 
  signif(2 * (1 - pnorm(abs(t2_res$SS_ATE / t2_res$SS_SD))), 4), "). Using the 2-year true moderate to severe disability outcomes and true RRMS subtype from the CLIMB registry, we observed similar estimated rates for the OCR and NTZ groups, though with substantially wider confidence intervals. Specifically, the 2-year moderate to severe disability rates were ", 
  round(t1_res$ATE_treat*100, 2), "% (95% CI, ", 
  round(t1_res$NORMAL_LOWER_treat*100, 2), "%–", 
  round(t1_res$NORMAL_UPPER_treat*100, 2), "%) for OCR and ", 
  round(t1_res$ATE_control*100, 2), "% (95% CI, ", 
  round(t1_res$NORMAL_LOWER_control*100, 2), "%–", 
  round(t1_res$NORMAL_UPPER_control*100, 2), "%) for NTZ, with a rate difference (OCR–NTZ) of ", 
  round(t1_res$ATE*100, 2), "% (95% CI, ", 
  round(t1_res$NORMAL_LOWER*100, 2), "%–", 
  round(t1_res$NORMAL_UPPER*100, 2), "%) (Figure 1). This difference was not statistically significant (p = ", 
  signif(2 * (1 - pnorm(abs(t1_res$ATE / t1_res$SD))),4), ")."
)

paste0(
  "Based on the analysis using 2-year imputed probabilities of moderate to severe disability for the imputed RRMS population, we estimated the 2-year moderate to severe disability rates as ",
  round(t3_res$SS_ATE_treat*100, 2), "% (95% CI, ", 
  round(t3_res$NORMAL_SS_LOWER_treat*100, 2), "% – ", 
  round(t3_res$NORMAL_SS_UPPER_treat*100, 2), "%) for BCD and ", 
  round(t3_res$SS_ATE_control*100, 2), "% (95% CI, ", 
  round(t3_res$NORMAL_SS_LOWER_control*100, 2), "% – ", 
  round(t3_res$NORMAL_SS_UPPER_control*100, 2), "%) for NTZ, with a rate difference (BCD–NTZ) of ", 
  round(t3_res$SS_ATE*100, 2), "% (95% CI, ", 
  round(t3_res$NORMAL_SS_LOWER*100, 2), "% – ", 
  round(t3_res$NORMAL_SS_UPPER*100, 2), "%) (Figure 1). This difference was statistically significant (p = ", 
  signif(2 * (1 - pnorm(abs(t3_res$SS_ATE / t3_res$SS_SD))), 4), "). Using the 2-year imputed probabilities of moderate to severe disability for the true RRMS population, we estimated the 2-year moderate to severe disability rates as ",
  round(t4_res$SS_ATE_treat*100, 2), "% (95% CI, ", 
  round(t4_res$NORMAL_SS_LOWER_treat*100, 2), "% – ", 
  round(t4_res$NORMAL_SS_UPPER_treat*100, 2), "%) for BCD and ", 
  round(t4_res$SS_ATE_control*100, 2), "% (95% CI, ", 
  round(t4_res$NORMAL_SS_LOWER_control*100, 2), "% – ", 
  round(t4_res$NORMAL_SS_UPPER_control*100, 2), "%) for NTZ, with a rate difference (BCD–NTZ) of ", 
  round(t4_res$SS_ATE*100, 2), "% (95% CI, ", 
  round(t4_res$NORMAL_SS_LOWER*100, 2), "% – ", 
  round(t4_res$NORMAL_SS_UPPER*100, 2), "%) (Figure 1). This difference was not statistically significant (p = ", 
  signif(2 * (1 - pnorm(abs(t4_res$SS_ATE / t4_res$SS_SD))), 4), "). Using the 2-year true moderate to severe disability outcomes and true RRMS subtype from the CLIMB registry, we observed similar estimated rates for the BCD and NTZ groups, though with substantially wider confidence intervals. Specifically, the 2-year moderate to severe disability rates were ", 
  round(t3_res$ATE_treat*100, 2), "% (95% CI, ", 
  round(t3_res$NORMAL_LOWER_treat*100, 2), "% – ", 
  round(t3_res$NORMAL_UPPER_treat*100, 2), "%) for BCD and ", 
  round(t3_res$ATE_control*100, 2), "% (95% CI, ", 
  round(t3_res$NORMAL_LOWER_control*100, 2), "% – ", 
  round(t3_res$NORMAL_UPPER_control*100, 2), "%) for NTZ, with a rate difference (BCD–NTZ) of ", 
  round(t3_res$ATE*100, 2), "% (95% CI, ", 
  round(t3_res$NORMAL_LOWER*100, 2), "% – ", 
  round(t3_res$NORMAL_UPPER*100, 2), "%) (Figure 1). This difference was not statistically significant (p = ", 
  signif(2 * (1 - pnorm(abs(t3_res$ATE / t3_res$SD))), 4), ")."
)

paste0(
  "Based on the analysis using 2-year imputed probabilities of moderate to severe disability for the imputed RRMS population, we estimated the 2-year moderate to severe disability rates as ",
  round(t5_res$SS_ATE_treat*100, 2), "% (95% CI, ", 
  round(t5_res$NORMAL_SS_LOWER_treat*100, 2), "% – ", 
  round(t5_res$NORMAL_SS_UPPER_treat*100, 2), "%) for BCD and ", 
  round(t5_res$SS_ATE_control*100, 2), "% (95% CI, ", 
  round(t5_res$NORMAL_SS_LOWER_control*100, 2), "% – ", 
  round(t5_res$NORMAL_SS_UPPER_control*100, 2), "%) for NTZ, with a rate difference (BCD–NTZ) of ", 
  round(t5_res$SS_ATE*100, 2), "% (95% CI, ", 
  round(t5_res$NORMAL_SS_LOWER*100, 2), "% – ", 
  round(t5_res$NORMAL_SS_UPPER*100, 2), "%) (Figure 1). This difference was statistically significant (p = ", 
  signif(2 * (1 - pnorm(abs(t5_res$SS_ATE / t5_res$SS_SD))), 4), "). Using the 2-year imputed probabilities of moderate to severe disability for the true RRMS population, we estimated the 2-year moderate to severe disability rates as ",
  round(t6_res$SS_ATE_treat*100, 2), "% (95% CI, ", 
  round(t6_res$NORMAL_SS_LOWER_treat*100, 2), "% – ", 
  round(t6_res$NORMAL_SS_UPPER_treat*100, 2), "%) for BCD and ", 
  round(t6_res$SS_ATE_control*100, 2), "% (95% CI, ", 
  round(t6_res$NORMAL_SS_LOWER_control*100, 2), "% – ", 
  round(t6_res$NORMAL_SS_UPPER_control*100, 2), "%) for NTZ, with a rate difference (BCD–NTZ) of ", 
  round(t6_res$SS_ATE*100, 2), "% (95% CI, ", 
  round(t6_res$NORMAL_SS_LOWER*100, 2), "% – ", 
  round(t6_res$NORMAL_SS_UPPER*100, 2), "%) (Figure 1). This difference was not statistically significant (p = ", 
  signif(2 * (1 - pnorm(abs(t6_res$SS_ATE / t6_res$SS_SD))), 4), "). Using the 2-year true moderate to severe disability outcomes and true RRMS subtype from the CLIMB registry, we observed similar estimated rates for the BCD and NTZ groups, though with substantially wider confidence intervals. Specifically, the 2-year moderate to severe disability rates were ", 
  round(t5_res$ATE_treat*100, 2), "% (95% CI, ", 
  round(t5_res$NORMAL_LOWER_treat*100, 2), "% – ", 
  round(t5_res$NORMAL_UPPER_treat*100, 2), "%) for BCD and ", 
  round(t5_res$ATE_control*100, 2), "% (95% CI, ", 
  round(t5_res$NORMAL_LOWER_control*100, 2), "% – ", 
  round(t5_res$NORMAL_UPPER_control*100, 2), "%) for NTZ, with a rate difference (BCD–NTZ) of ", 
  round(t5_res$ATE*100, 2), "% (95% CI, ", 
  round(t5_res$NORMAL_LOWER*100, 2), "% – ", 
  round(t5_res$NORMAL_UPPER*100, 2), "%) (Figure 1). This difference was not statistically significant (p = ", 
  signif(2 * (1 - pnorm(abs(t5_res$ATE / t5_res$SD))), 4), ")."
)

# Plot cohort construction

library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)

graph <- grViz("
digraph cohort_flow {
  graph [layout = dot, rankdir = TB]

  # Node style
  node [shape = box, style = filled, fontname = Helvetica, fontsize = 11]

  # Main cohort steps (white)
  A [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>MS patients</b></td></tr>
      <tr><td>(N = 18,560)</td></tr>
    </table>
  >, fillcolor = '#ffffff']

  B [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>Patients with BCD or</b></td></tr>
      <tr><td><b>NTZ prescription</b></td></tr>
      <tr><td>(N = 3,299)</td></tr>
    </table>
  >, fillcolor = '#ffffff']

  C [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>No prior high-efficacy DMT</b></td></tr>
      <tr><td><b>or chemotherapy</b></td></tr>
      <tr><td>(N = 3,124)</td></tr>
    </table>
  >, fillcolor = '#ffffff']

  D [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>In EHR system ≥6 months before DMT start</b></td></tr>
      <tr><td><b>and ≥6 months after DMT start</b></td></tr>
      <tr><td>(N = 2,571)</td></tr>
    </table>
  >, fillcolor = '#ffffff']

  E [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>Treatment start between</b></td></tr>
      <tr><td><b>2012 and 2020</b></td></tr>
      <tr><td>(N = 1,729)</td></tr>
    </table>
  >, fillcolor = '#ffffff']

  # Treatment arms
  F1 [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>NTZ</b></td></tr>
      <tr><td>(N = 361)</td></tr>
    </table>
  >, fillcolor = '#ffffff']

  F2 [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>OCR</b></td></tr>
      <tr><td>(N = 970)</td></tr>
    </table>
  >, fillcolor = '#ffffff']

  F3 [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>RTX</b></td></tr>
      <tr><td>(N = 398)</td></tr>
    </table>
  >, fillcolor = '#ffffff']

  # Observed analysis
  G1 [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>NTZ (observed RRMS)</b></td></tr>
      <tr><td>(N = 203)</td></tr>
    </table>
  >, fillcolor = '#cce5ff']

  G2 [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>OCR (observed RRMS)</b></td></tr>
      <tr><td>(N = 456)</td></tr>
    </table>
  >, fillcolor = '#cce5ff']

  G3 [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>RTX (observed RRMS)</b></td></tr>
      <tr><td>(N = 172)</td></tr>
    </table>
  >, fillcolor = '#cce5ff']

  # Imputed analysis
  H1 [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>NTZ (imputed RRMS)</b></td></tr>
      <tr><td>(N = 250)</td></tr>
    </table>
  >, fillcolor = '#ccffcc']

  H2 [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>OCR (imputed RRMS)</b></td></tr>
      <tr><td>(N = 611)</td></tr>
    </table>
  >, fillcolor = '#ccffcc']

  H3 [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>RTX (imputed RRMS)</b></td></tr>
      <tr><td>(N = 196)</td></tr>
    </table>
  >, fillcolor = '#ccffcc']

  # Registry-based analysis
  I1 [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>NTZ (observed outcome)</b></td></tr>
      <tr><td>(N = 126)</td></tr>
    </table>
  >, fillcolor = '#cce5ff']

  I2 [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>OCR (observed outcome)</b></td></tr>
      <tr><td>(N = 248)</td></tr>
    </table>
  >, fillcolor = '#cce5ff']

  I3 [label = <
    <table border='0' cellborder='0'>
      <tr><td><b>RTX (observed outcome)</b></td></tr>
      <tr><td>(N = 123)</td></tr>
    </table>
  >, fillcolor = '#cce5ff']

  # Connections
  A -> B
  B -> C
  C -> D
  D -> E
  E -> F1
  E -> F2
  E -> F3

  F1 -> G1
  F1 -> H1
  G1 -> I1

  F2 -> G2
  F2 -> H2
  G2 -> I2

  F3 -> G3
  F3 -> H3
  G3 -> I3
}
")

graph_svg <- export_svg(graph)
charToRaw(graph_svg) %>%
  rsvg_png(file = "/Users/amiee/Dropbox/Projects-Cai-group/FDA/topics/Causal_modeling/flowchart.png")


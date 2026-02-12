.libPaths("/home/feh370/R-4.3.1/library")
library(here,weights)
source(here("Code","step2_causal","util","utility.R"))
source(here("Code","step2_causal","util","table_cell.R"))
source(here("Code","step2_causal","f_eval_func.R"))

file_key<-"complete_demo"
evaluation_yrs<-2
threshold_pdds<-threshold_edss<-4

# function
calibrate_fit <- function(ensemble_pred,outcome,DMT,DMTtime,baseline,new_data,baseline_thre,treatment_thre,prob_score){
  # DMT: treatment
  
  pred_score = rowMeans(data.frame(ensemble_pred))
  calibrate_outdf <- data.frame(pred_prob = pred_score, outcome=outcome, DMT=DMT, DMTtime=DMTtime)
  names(calibrate_outdf) <- c("pred_prob","outcome","DMT","DMTtime")
  
  # Fit calibration function
  glm_input<-calibrate_outdf%>%select(-DMTtime)%>%mutate(DMT=as.factor(DMT!=baseline))
  calibrate_model<-glm(outcome ~ ., data = glm_input[!is.na(glm_input$outcome),], family = "binomial")
  calibrate_pred_prob<-predict(calibrate_model,newdata = glm_input[,c("pred_prob","DMT")],type="response")
  
  calibrate_outdf$calibrate_pred_prob<-calibrate_pred_prob
  
  # Find appropriate threshold for each arm respectively
  calibrate_outdf_baseline <- calibrate_outdf %>% filter(DMT == baseline)
  calibrate_outdf_treatment <- calibrate_outdf %>% filter(DMT != baseline)
  
  eval_res_baseline <- eval_func(calibrate_outdf_baseline[!is.na(calibrate_outdf_baseline$outcome),]$calibrate_pred_prob, 
                                 calibrate_outdf_baseline[!is.na(calibrate_outdf_baseline$outcome),]$outcome, 
                                 "cutoff",c(baseline_thre))
  print(eval_res_baseline)
  
  eval_res_treatment <- eval_func(calibrate_outdf_treatment[!is.na(calibrate_outdf_treatment$outcome),]$calibrate_pred_prob, 
                                  calibrate_outdf_treatment[!is.na(calibrate_outdf_treatment$outcome),]$outcome, 
                                  "cutoff",c(treatment_thre))
  print(eval_res_treatment)
  
  thres_baseline <- eval_res_baseline$table[,"threshold"][1]
  thres_treatment <- eval_res_treatment$table[,"threshold"][1]
  
  calibrate_outdf$pred_outcome <- 0
  calibrate_outdf$pred_outcome[calibrate_outdf$DMT == baseline] <- 
    as.numeric(calibrate_outdf$pred_prob[calibrate_outdf$DMT == baseline] >= thres_baseline)
  calibrate_outdf$pred_outcome[calibrate_outdf$DMT != baseline] <- 
    as.numeric(calibrate_outdf$pred_prob[calibrate_outdf$DMT != baseline] >= thres_treatment)
  
  calibrate_outdf<-calibrate_outdf%>%mutate(pred_outcome=ifelse(!is.na(outcome),outcome,pred_outcome))
  
  # correction for known baseline labels (only at baseline!)
  calibrate_outdf$calibrate_pred_prob[!is.na(calibrate_outdf$outcome)&calibrate_outdf$DMTtime==0]<-
          calibrate_outdf$outcome[!is.na(calibrate_outdf$outcome)&calibrate_outdf$DMTtime==0]
  
  calibrate_summary_spec90 <- calibrate_outdf %>%
    group_by(DMT,DMTtime) %>%
    summarize(
      pred_outcome_mean_labeled = mean(calibrate_pred_prob[!is.na(outcome)], na.rm = TRUE),
      #pred_prob_mean = mean(pred_prob, na.rm = TRUE),
      pred_outcome_mean = mean(calibrate_pred_prob, na.rm = TRUE),
      outcome_mean = mean(outcome, na.rm = TRUE),
      n_labeled = sum(!is.na(outcome)),
      n_total = n()
    ) %>% ungroup()
  print("spec90's result:")
  print(calibrate_summary_spec90)
  
  calibrate_outdf_PreDMT <- calibrate_outdf %>% filter(DMTtime == 0 & !is.na(outcome))
  tab.PreDMT.A0 <- cnt.rate(calibrate_outdf_PreDMT$outcome[calibrate_outdf_PreDMT$DMT == baseline])
  tab.PreDMT.A1 <- cnt.rate(calibrate_outdf_PreDMT$outcome[calibrate_outdf_PreDMT$DMT != baseline])
  tab.PreDMT.test = weights::wtd.chi.sq(
    (calibrate_outdf_PreDMT$DMT != baseline)*1, calibrate_outdf_PreDMT$outcome)["p.value"]
  
  tab.PreDMT <- cbind(c("PreDMT_A0","PreDMT_A1","p.value"),c(tab.PreDMT.A0,tab.PreDMT.A1,tab.PreDMT.test))
  print("PreDMT with true outcome")
  print(tab.PreDMT)
  
  calibrate_outdf_PostDMT <- calibrate_outdf %>% filter(DMTtime == 1 & !is.na(outcome))
  tab.PostDMT.A0 <- cnt.rate(calibrate_outdf_PostDMT$outcome[calibrate_outdf_PostDMT$DMT == baseline])
  tab.PostDMT.A1 <- cnt.rate(calibrate_outdf_PostDMT$outcome[calibrate_outdf_PostDMT$DMT != baseline])
  tab.PostDMT.test = weights::wtd.chi.sq(
    (calibrate_outdf_PostDMT$DMT != baseline)*1, calibrate_outdf_PostDMT$outcome)["p.value"]
  
  tab.PostDMT <- cbind(c("PostDMT_A0","PostDMT_A1","p.value"),c(tab.PostDMT.A0,tab.PostDMT.A1,tab.PostDMT.test))
  print("PostDMT with true outcome")
  print(tab.PostDMT)
  
  tab.PreDMT.A0.pred <- cnt.rate(calibrate_outdf_PreDMT$pred_outcome[calibrate_outdf_PreDMT$DMT == baseline])
  tab.PreDMT.A1.pred <- cnt.rate(calibrate_outdf_PreDMT$pred_outcome[calibrate_outdf_PreDMT$DMT != baseline])
  tab.PreDMT.test.pred = weights::wtd.chi.sq(
    (calibrate_outdf_PreDMT$DMT != baseline)*1, calibrate_outdf_PreDMT$pred_outcome)["p.value"]
  
  tab.PreDMT.pred <- cbind(c("PreDMT_A0","PreDMT_A1","p.value"),c(tab.PreDMT.A0.pred,tab.PreDMT.A1.pred,tab.PreDMT.test.pred))
  print("PreDMT with predicted outcome")
  print(tab.PreDMT.pred)
  
  calibrate_outdf_label <- calibrate_outdf %>% filter(!is.na(outcome))
  tab.DMT.A0 <- cnt.rate(calibrate_outdf_label$outcome[calibrate_outdf_label$DMT == baseline])
  tab.DMT.A1 <- cnt.rate(calibrate_outdf_label$outcome[calibrate_outdf_label$DMT != baseline])
  tab.DMT.test = weights::wtd.chi.sq(
    (calibrate_outdf_label$DMT != baseline)*1, calibrate_outdf_label$outcome)["p.value"]
  
  tab.DMT <- cbind(c("DMT_A0","DMT_A1","p.value"),c(tab.DMT.A0,tab.DMT.A1,tab.DMT.test))
  print("DMT true outcome")
  print(tab.DMT)
  
  tab.DMT.A0.pred <- cnt.rate(calibrate_outdf$pred_outcome[calibrate_outdf$DMT == baseline])
  tab.DMT.A1.pred <- cnt.rate(calibrate_outdf$pred_outcome[calibrate_outdf$DMT != baseline])
  tab.DMT.test.pred = weights::wtd.chi.sq(
    (calibrate_outdf$DMT != baseline)*1, calibrate_outdf$pred_outcome)["p.value"]
  
  tab.DMT.pred <- cbind(c("DMT_A0","DMT_A1","p.value"),c(tab.DMT.A0.pred,tab.DMT.A1.pred,tab.DMT.test.pred))
  print("DMT predicted outcome")
  print(tab.DMT.pred)
  
  return(calibrate_outdf)
}


# Code begins:

load(file=here("Data","cohort",paste0("causal_cohort_dict_",file_key,"_",evaluation_yrs,"yr.RDS")))
input_data_raw<-input_data

# baseline all ##

dim(input_data)

true_pre_outcome_edss <- input_data$PreDMT_edss
true_pre_outcome_edss[true_pre_outcome_edss < threshold_edss] <- 0
true_pre_outcome_edss[true_pre_outcome_edss >= threshold_edss] <- 1

true_outcome_edss <- input_data$PostDMT_edss
true_outcome_edss[true_outcome_edss < threshold_edss] <- 0
true_outcome_edss[true_outcome_edss >= threshold_edss] <- 1

PreDMT_edss_imputed_score <- input_data%>% 
  mutate(outcome = true_pre_outcome_edss, DMTtime = 0) %>% 
  mutate(ensemble_pred=PreDMT_ensemble_edss,DMT=treatment_desc)%>%
  select(PATIENT_NUM, ensemble_pred,outcome, DMT, DMTtime)
PostDMT_edss_imputed_score <- input_data %>% 
  mutate(outcome = true_outcome_edss, DMTtime = 1) %>%
  mutate(ensemble_pred=PreDMT_ensemble_edss,DMT=treatment_desc)%>%
  select(PATIENT_NUM, ensemble_pred,outcome,DMT, DMTtime)
.calibrate_input <- rbind(PreDMT_edss_imputed_score,PostDMT_edss_imputed_score)
.calibrate_new_data <- rbind(PreDMT_edss_imputed_score,PostDMT_edss_imputed_score)

.calibrate_input%>%group_by(DMT,DMTtime)%>%
  summarise(ensemble_pred_mean=mean(ensemble_pred))

.calibrate_output <- calibrate_fit(ensemble_pred = .calibrate_input$ensemble_pred
                                   , outcome = .calibrate_input$outcome
                                   , DMT = .calibrate_input$DMT
                                   , DMTtime = .calibrate_input$DMTtime
                                   , baseline = "NATALIZUMAB"
                                   , new_data = .calibrate_new_data
                                   , baseline_thre=0.85
                                   , treatment_thre=0.9
                                   , prob_score=TRUE # return probabilty
)

calibrate_PreDMT_edss_imputed_score <- .calibrate_output %>% filter(DMTtime == 0) %>% select(calibrate_pred_prob) %>% unlist()
calibrate_PostDMT_edss_imputed_score <- .calibrate_output %>% filter(DMTtime == 1) %>% select(calibrate_pred_prob) %>% unlist()

true_pre_outcome_pdds <- input_data$PreDMT_pdds
true_pre_outcome_pdds[true_pre_outcome_pdds < threshold_pdds] <- 0
true_pre_outcome_pdds[true_pre_outcome_pdds >= threshold_pdds] <- 1

true_outcome_pdds <- input_data$PostDMT_pdds
true_outcome_pdds[true_outcome_pdds < threshold_pdds] <- 0
true_outcome_pdds[true_outcome_pdds >= threshold_pdds] <- 1

PreDMT_pdds_imputed_score <- input_data%>% 
  mutate(outcome = true_pre_outcome_pdds, DMTtime = 0) %>% 
  mutate(ensemble_pred=PreDMT_ensemble_pdds,DMT=treatment_desc)%>%
  select(PATIENT_NUM, ensemble_pred,outcome, DMT, DMTtime)
PostDMT_pdds_imputed_score <- input_data %>% 
  mutate(outcome = true_outcome_pdds, DMTtime = 1) %>%
  mutate(ensemble_pred=PreDMT_ensemble_pdds,DMT=treatment_desc)%>%
  select(PATIENT_NUM, ensemble_pred,outcome,DMT, DMTtime)
.calibrate_input <- rbind(PreDMT_pdds_imputed_score,PostDMT_pdds_imputed_score)
.calibrate_new_data <- rbind(PreDMT_pdds_imputed_score,PostDMT_pdds_imputed_score)

# .calibrate_output <- calibrate_fit(ensemble_pred = .calibrate_input$ensemble_pred
#                                    , outcome = .calibrate_input$outcome
#                                    , DMT = .calibrate_input$DMT
#                                    , DMTtime = .calibrate_input$DMTtime
#                                    , baseline = "NATALIZUMAB"
#                                    , new_data = .calibrate_new_data
#                                    , baseline_thre=0.5
#                                    , treatment_thre=0.9
# )

# .calibrate_input%>%group_by(DMT,DMTtime)%>%
#   summarise(ensemble_pred_mean=mean(ensemble_pred))

calibrate_PreDMT_pdds_imputed_score <- .calibrate_input %>% filter(DMTtime == 0) %>% select(ensemble_pred) %>% unlist()
calibrate_PostDMT_pdds_imputed_score <- .calibrate_input %>% filter(DMTtime == 1) %>% select(ensemble_pred) %>% unlist()

feature_set2<-c("binary_PreDMT_edss_ensemble","binary_PreDMT_pdds_ensemble",feature_set2)
input_data<-input_data%>% # score everything
  mutate(binary_PreDMT_edss_ensemble=calibrate_PreDMT_edss_imputed_score,
         binary_PreDMT_pdds_ensemble=calibrate_PreDMT_pdds_imputed_score)%>%
  select(c(all_of(feature_set0),all_of(feature_set1),all_of(feature_set2),all_of(feature_set3)))

dict_cohort<-rbind(dict_cohort,data.frame("code"=c("binary_PreDMT_edss_ensemble",
                                                   "binary_PreDMT_pdds_ensemble"),
                                          "desc"=c("Pre-DMT ensemble predicted probability for severe EDSS (binary)",
                                                   "Pre-DMT ensemble predicted probability for severe PDDS"),
                                          "group"=rep("demo",2)))

save(input_data,dict_cohort,A,feature_set0,feature_set1,feature_set2,feature_set3,file=here("Data","cohort",paste0("causal_cohort_dict_",file_key,"_",evaluation_yrs,"yr_baseline_mean_adjusted.RDS")))

# # baseline incomplete, outcome complete ##
# 
# input_data<-input_data_raw%>%filter(!is.na(PostDMT_edss))
# 
# dim(input_data)
# 
# true_pre_outcome_edss <- input_data$PreDMT_edss
# true_pre_outcome_edss[true_pre_outcome_edss < 6] <- 0
# true_pre_outcome_edss[true_pre_outcome_edss >= 6] <- 1
# 
# true_outcome_edss <- input_data$PostDMT_edss
# true_outcome_edss[true_outcome_edss < 6] <- 0
# true_outcome_edss[true_outcome_edss >= 6] <- 1
# 
# PreDMT_edss_imputed_score <- input_data%>% 
#   mutate(outcome = true_pre_outcome_edss, DMTtime = 0) %>% 
#   mutate(ensemble_pred=PreDMT_ensemble_edss,DMT=treatment_desc)%>%
#   select(PATIENT_NUM, ensemble_pred,outcome, DMT, DMTtime)
# PostDMT_edss_imputed_score <- input_data %>% 
#   mutate(outcome = true_outcome_edss, DMTtime = 1) %>%
#   mutate(ensemble_pred=PreDMT_ensemble_edss,DMT=treatment_desc)%>%
#   select(PATIENT_NUM, ensemble_pred,outcome,DMT, DMTtime)
# .calibrate_input <- rbind(PreDMT_edss_imputed_score,PostDMT_edss_imputed_score)
# .calibrate_new_data <- rbind(PreDMT_edss_imputed_score,PostDMT_edss_imputed_score)
# 
# .calibrate_input%>%group_by(DMT,DMTtime)%>%
#   summarise(ensemble_pred_mean=mean(ensemble_pred))
# 
# .calibrate_output <- calibrate_fit(ensemble_pred = .calibrate_input$ensemble_pred
#                                         , outcome = .calibrate_input$outcome
#                                         , DMT = .calibrate_input$DMT
#                                         , DMTtime = .calibrate_input$DMTtime
#                                         , baseline = "NATALIZUMAB"
#                                         , new_data = .calibrate_new_data
#                                         , baseline_thre=0.28
#                                         , treatment_thre=0.915
#                                    )
# 
# calibrate_PreDMT_edss_imputed_score <- .calibrate_output %>% filter(DMTtime == 0) %>% select(pred_outcome) %>% unlist()
# calibrate_PostDMT_edss_imputed_score <- .calibrate_output %>% filter(DMTtime == 1) %>% select(pred_outcome) %>% unlist()
# 
# true_pre_outcome_pdds <- input_data$PreDMT_pdds
# true_pre_outcome_pdds[true_pre_outcome_pdds < 4] <- 0
# true_pre_outcome_pdds[true_pre_outcome_pdds >= 4] <- 1
# 
# true_outcome_pdds <- input_data$PostDMT_pdds
# true_outcome_pdds[true_outcome_pdds < 4] <- 0
# true_outcome_pdds[true_outcome_pdds >= 4] <- 1
# 
# PreDMT_pdds_imputed_score <- input_data%>% 
#   mutate(outcome = true_pre_outcome_pdds, DMTtime = 0) %>% 
#   mutate(ensemble_pred=PreDMT_ensemble_pdds,DMT=treatment_desc)%>%
#   select(PATIENT_NUM, ensemble_pred,outcome, DMT, DMTtime)
# PostDMT_pdds_imputed_score <- input_data %>% 
#   mutate(outcome = true_outcome_pdds, DMTtime = 1) %>%
#   mutate(ensemble_pred=PreDMT_ensemble_pdds,DMT=treatment_desc)%>%
#   select(PATIENT_NUM, ensemble_pred,outcome,DMT, DMTtime)
# .calibrate_input <- rbind(PreDMT_pdds_imputed_score,PostDMT_pdds_imputed_score)
# .calibrate_new_data <- rbind(PreDMT_pdds_imputed_score,PostDMT_pdds_imputed_score)
# 
# # .calibrate_input$outcome[1:10]<-c(rep(0,5),rep(1,5))
# # .calibrate_new_data$outcome[1:10]<-c(rep(0,5),rep(1,5))
# # 
# # .calibrate_input$outcome[-1:-10]<-c(rep(0,5),rep(1,5))
# # .calibrate_new_data$outcome[-1:-10]<-c(rep(0,5),rep(1,5))
# # 
# # .calibrate_output <- calibrate_fit(ensemble_pred = .calibrate_input$ensemble_pred
# #                                    , outcome = .calibrate_input$outcome
# #                                    , DMT = .calibrate_input$DMT
# #                                    , DMTtime = .calibrate_input$DMTtime
# #                                    , baseline = "NATALIZUMAB"
# #                                    , new_data = .calibrate_new_data
# #                                    , baseline_thre=0.2
# #                                    , treatment_thre=0.93
# # )
# 
# .calibrate_input%>%group_by(DMT,DMTtime)%>%
#   summarise(ensemble_pred_mean=mean(ensemble_pred))
# 
# calibrate_PreDMT_pdds_imputed_score <- .calibrate_input %>% filter(DMTtime == 0) %>% select(ensemble_pred) %>% unlist()
# calibrate_PostDMT_pdds_imputed_score <- .calibrate_input %>% filter(DMTtime == 1) %>% select(ensemble_pred) %>% unlist()
# 
# 
# input_data<-input_data%>% # score everything
#   mutate(binary_PreDMT_edss_ensemble=calibrate_PreDMT_edss_imputed_score,
#          binary_PostDMT_edss_ensemble=calibrate_PostDMT_edss_imputed_score,
#          binary_PostDMT_edss=true_outcome_edss)%>%
#   select(PATIENT_NUM,treatment_desc,first_treatment_month,binary_PreDMT_edss_ensemble,binary_PostDMT_edss_ensemble,binary_PostDMT_edss,everything())
# 
# save(input_data,dict_cohort,file=here("Data","cohort","causal_cohort_1yr_incomplete_baseline_complete_outcome.RData"))


# # baseline complete, outcome complete
# input_data<-input_data_raw%>%filter(!is.na(PostDMT_edss)&!is.na(PreDMT_edss))
# 
# dim(input_data)
# 
# true_pre_outcome_edss <- input_data$PreDMT_edss
# true_pre_outcome_edss[true_pre_outcome_edss < 6] <- 0
# true_pre_outcome_edss[true_pre_outcome_edss >= 6] <- 1
# 
# true_outcome_edss <- input_data$PostDMT_edss
# true_outcome_edss[true_outcome_edss < 6] <- 0
# true_outcome_edss[true_outcome_edss >= 6] <- 1
# 
# PreDMT_edss_imputed_score <- input_data%>% 
#   mutate(outcome = true_pre_outcome_edss, DMTtime = 0) %>% 
#   mutate(ensemble_pred=PreDMT_ensemble_edss,DMT=treatment_desc)%>%
#   select(PATIENT_NUM, ensemble_pred,outcome, DMT, DMTtime)
# PostDMT_edss_imputed_score <- input_data %>% 
#   mutate(outcome = true_outcome_edss, DMTtime = 1) %>%
#   mutate(ensemble_pred=PreDMT_ensemble_edss,DMT=treatment_desc)%>%
#   select(PATIENT_NUM, ensemble_pred,outcome,DMT, DMTtime)
# .calibrate_input <- rbind(PreDMT_edss_imputed_score,PostDMT_edss_imputed_score)
# .calibrate_new_data <- rbind(PreDMT_edss_imputed_score,PostDMT_edss_imputed_score)
# 
# .calibrate_input%>%group_by(DMT,DMTtime)%>%
#   summarise(ensemble_pred_mean=mean(ensemble_pred))
# 
# .calibrate_output <- calibrate_fit(ensemble_pred = .calibrate_input$ensemble_pred
#                                    , outcome = .calibrate_input$outcome
#                                    , DMT = .calibrate_input$DMT
#                                    , DMTtime = .calibrate_input$DMTtime
#                                    , baseline = "NATALIZUMAB"
#                                    , new_data = .calibrate_new_data
#                                    , baseline_thre=0.28
#                                    , treatment_thre=0.915
# )
# 
# calibrate_PreDMT_edss_imputed_score <- .calibrate_output %>% filter(DMTtime == 0) %>% select(pred_outcome) %>% unlist()
# calibrate_PostDMT_edss_imputed_score <- .calibrate_output %>% filter(DMTtime == 1) %>% select(pred_outcome) %>% unlist()
# 
# true_pre_outcome_pdds <- input_data$PreDMT_pdds
# true_pre_outcome_pdds[true_pre_outcome_pdds < 4] <- 0
# true_pre_outcome_pdds[true_pre_outcome_pdds >= 4] <- 1
# 
# true_outcome_pdds <- input_data$PostDMT_pdds
# true_outcome_pdds[true_outcome_pdds < 4] <- 0
# true_outcome_pdds[true_outcome_pdds >= 4] <- 1
# 
# PreDMT_pdds_imputed_score <- input_data%>% 
#   mutate(outcome = true_pre_outcome_pdds, DMTtime = 0) %>% 
#   mutate(ensemble_pred=PreDMT_ensemble_pdds,DMT=treatment_desc)%>%
#   select(PATIENT_NUM, ensemble_pred,outcome, DMT, DMTtime)
# PostDMT_pdds_imputed_score <- input_data %>% 
#   mutate(outcome = true_outcome_pdds, DMTtime = 1) %>%
#   mutate(ensemble_pred=PreDMT_ensemble_pdds,DMT=treatment_desc)%>%
#   select(PATIENT_NUM, ensemble_pred,outcome,DMT, DMTtime)
# .calibrate_input <- rbind(PreDMT_pdds_imputed_score,PostDMT_pdds_imputed_score)
# .calibrate_new_data <- rbind(PreDMT_pdds_imputed_score,PostDMT_pdds_imputed_score)
# 
# .calibrate_input%>%group_by(DMT,DMTtime)%>%
#   summarise(ensemble_pred_mean=mean(ensemble_pred))
# 
# calibrate_PreDMT_pdds_imputed_score <- .calibrate_input %>% filter(DMTtime == 0) %>% select(ensemble_pred) %>% unlist()
# calibrate_PostDMT_pdds_imputed_score <- .calibrate_input %>% filter(DMTtime == 1) %>% select(ensemble_pred) %>% unlist()
# 
# input_data<-input_data%>% # score everything
#   mutate(binary_PreDMT_edss_ensemble=calibrate_PreDMT_edss_imputed_score,
#          binary_PostDMT_edss_ensemble=calibrate_PostDMT_edss_imputed_score,
#          binary_PostDMT_edss=true_outcome_edss)%>%
#   select(PATIENT_NUM,treatment_desc,first_treatment_month,binary_PreDMT_edss_ensemble,binary_PostDMT_edss_ensemble,binary_PostDMT_edss,everything())
# 
# save(input_data,dict_cohort,file=here("Data","cohort","causal_cohort_1yr_complete_baseline_complete_outcome.RData"))

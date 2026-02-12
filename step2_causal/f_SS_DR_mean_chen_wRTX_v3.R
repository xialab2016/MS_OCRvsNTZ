library(e1071)
library(ggplot2)
source(here("Code", "step2_causal", "f_svm_plots.R"))

gaus4 = function(x) 0.5*(3-x^2)*dnorm(x)

plot_svm_results <- function(X_train, X_new, predictions) {
  # Combine for PCA
  combined <- rbind(X_train, X_new)
  pca <- prcomp(combined, center = TRUE, scale. = TRUE)
  pca_data <- data.frame(pca$x[, 1:2])
  
  # Assign group labels
  n_train <- nrow(X_train)
  group_labels <- c(
    rep("OCR+NTZ", n_train),
    ifelse(predictions, "RTX (inlier)", "RTX (outlier)")
  )
  pca_data$Group <- factor(group_labels, levels = c("OCR+NTZ", "RTX (inlier)", "RTX (outlier)"))
  
  pca_data <- pca_data %>%
    arrange(factor(Group, levels = c("OCR+NTZ", "RTX (outlier)", "RTX (inlier)")))
  
  # Define custom colors and shapes
  color_palette <- c("OCR+NTZ" = "#1f77b4", "RTX (inlier)" = "#2ca02c", "RTX (outlier)" = "#d62728")
  shape_palette <- c("OCR+NTZ" = 16, "RTX (inlier)" = 8, "RTX (outlier)" = 17)
  
  # Create the plot
  p <- ggplot(pca_data, aes(x = PC1, y = PC2, color = Group, shape = Group)) +
    geom_point(size = 2, alpha = 0.8) +
    scale_color_manual(values = color_palette) +
    scale_shape_manual(values = shape_palette) +
    theme_minimal(base_size = 14) +
    labs(
      title = "",
      subtitle = "",
      x = "Principal Component 1",
      y = "Principal Component 2",
      color = "Data Group",
      shape = "Data Group"
    ) +
    theme(
      plot.title = element_text(hjust = 0.1, size = 18, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 14),
      legend.title = element_text(size = 13),
      legend.text = element_text(size = 12),
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12)
    )
  
  
    ggsave(here("Results","BCD_NTZ_0427","Baseline","rtx_svm_outlier_detection_plot.png"), plot = p, width = 8, height = 5, dpi = "print")

}

one_class_svm_detect <- function(X_train, X_new, nu = 0.8, gamma = 1, plot = FALSE) {
  set.seed(0)
  model <- svm(X_train, type = "one-classification", kernel = "radial", nu = nu, scale = TRUE)
  predictions <- predict(model, X_new)
  

  if (plot) {
    plot_svm_results(X_train, X_new, predictions)
    plot_tsne_results(X_train, X_new, predictions)
    plot_umap_results(X_train, X_new, predictions)
  }
  
  return(predictions)
}

############################## # 
# adalasso 
############################## #

# A simple adaptive lasso
adalasso = function(..., lambda.min = NULL, .return_model = FALSE, keep_vars = NULL) {
  
  
  # Step 1: Fit ridge regression for adaptive weights
  ridgefit = glmnet::glmnet(alpha = 0, ...)  # Ridge regression with alpha = 0
  
  # Step 2: Compute adaptive weights
  ridge_coefs = coef(ridgefit, s = lambda.min)
  if (is.null(ridge_coefs)) stop("Invalid lambda.min: Unable to extract coefficients from ridge regression.")
  adawgt = 1 / abs(ridge_coefs[-1])  # Exclude intercept
  
  # Step 3: Adjust weights for variables to be kept (if specified)
  
  if (!is.null(keep_vars)) {
    var_names = rownames(ridge_coefs)
    keep_indices = which(var_names[-1] %in% keep_vars)
    adawgt[keep_indices] = 0
  }

  # Fit the adaptive Lasso using the adaptive weights
  adafit = glmnet::glmnet(penalty.factor = adawgt, ...)
  
  # Return the model if .return_model is TRUE
  if (.return_model) {
    return(adafit)
  } else {
    # Otherwise, return the coefficients at lambda.min
    return(drop(coef(adafit, s = lambda.min)))
  }
}

############################## #
# PS
############################## #

PS_func=function(Xi, Ti, Yi, .family, .outcome, .model, .nfolds=5, weights=NULL, load_model_dir=NULL, lambda.min.no.RTX=NA, lambda.min=NA, add_transform_Xi=NULL, save_model_dir=NULL, keep_set=NULL, analytic_object=NULL, which_keep_patients=NULL,indx_test=NULL){
  
  if(is.data.frame(Xi)) Xi = as.matrix(Xi) else if(!is.matrix(Xi)) stop("Xi not matrix or dataframe cannot continue")
  
  if(is.null(weights)) weights = rep(1, length(Ti))

  if(!is.null(load_model_dir)){
    

    PS.model.no.RTX = readRDS(load_model_dir[1])
    PS.coef.no.RTX = coef(PS.model.no.RTX, s = lambda.min.no.RTX[1])
    PS.model.no.RTX.names = rownames(PS.coef.no.RTX)[-1]
    Xi.no.RTX <- Xi[, which(colnames(Xi)%in%PS.model.no.RTX.names)]
    a.no.RTX = cbind(rep(1,nrow(Xi.no.RTX)), Xi.no.RTX) %*% t(t(PS.coef.no.RTX))
    PS.var = rownames(PS.coef.no.RTX)[which(PS.coef.no.RTX!=0)][-1]  
    
    OR.coef.no.RTX = readRDS(load_model_dir[2])
    OR.no.RTX.names = rownames(coef(OR.coef.no.RTX,s=lambda.min.no.RTX[2]))[-1]
    Xi.no.RTX = Xi[,which(colnames(Xi)%in%OR.no.RTX.names)]
    Xi.no.RTX = Xi.no.RTX[,which(colnames(Xi.no.RTX)!="Trt")]
    
    OR.coef.noTrt.no.RTX = coef(OR.coef.no.RTX, s = lambda.min.no.RTX[2])[-which(rownames(coef(OR.coef.no.RTX, s = lambda.min.no.RTX[2]))=="Trt"),]
    OR.var = names(OR.coef.noTrt.no.RTX)[which(OR.coef.noTrt.no.RTX!=0)][-1] 
    b.no.RTX = cbind(rep(1,nrow(Xi.no.RTX)), Xi.no.RTX) %*% OR.coef.noTrt.no.RTX
    
    S.no.RTX = cbind(a.no.RTX, b.no.RTX)
    
    if(length(load_model_dir) == 4){
      S_summary_stat <- readRDS(load_model_dir[3])
      S_mean <- S_summary_stat[1,]
      S_sd <- S_summary_stat[2,]
      ps_keep <- readRDS(load_model_dir[4])
    }else{
      stop("Mean and variance if the normal distribution not imported!")
    }
    
    S_preproc.no.RTX = cbind((S.no.RTX[,1] - S_mean[1])/S_sd[1], (S.no.RTX[,2] - S_mean[2])/S_sd[2]) #apply(S.no.RTX, 2, function(x) (x-S_mean)/ifelse(sd(x)==0, 1, S_sd) )
    S_cdf.no.RTX = apply(S_preproc.no.RTX, 2, pnorm)
    
    plugin.no.RTX = c(sd(S_cdf.no.RTX[1,])*nrow(Xi.no.RTX)^(-1/5)
              , sd(S_cdf.no.RTX[2,])*sum(!is.na(Yi))^(-1/5)
    )
    
    np_preproc_pred.no.RTX = c()
    for(i in 1:nrow(S_cdf.no.RTX)){
      num1 = gaus4((-S_cdf.no.RTX[,1] + S_cdf.no.RTX[i,1]) / plugin.no.RTX[1])
      num2 = gaus4((-S_cdf.no.RTX[,2] + S_cdf.no.RTX[i,2]) / plugin.no.RTX[2])
      np_preproc_pred.no.RTX = c(np_preproc_pred.no.RTX, (t(num1*num2) %*% (Ti * weights)) / t(num1 * num2) %*% weights)
    }
    
    if(!is.null(indx_test)){
      print(np_preproc_pred.no.RTX[indx_test])
      print(ps_keep)
    }
    
    # np_preproc_pred.no.RTX[which_keep_patients] <- ps_keep$ipw
    
    important_cols <-intersect(PS.var,OR.var)
    which_rtx_patients <- which(Xi[,"rtx_indx"]==1)
    Xtrain <- Xi[which_keep_patients,which(colnames(Xi)%in%important_cols)]/np_preproc_pred.no.RTX[which_keep_patients]
    Xtest <- Xi[which_rtx_patients,which(colnames(Xi)%in%important_cols)]/np_preproc_pred.no.RTX[which_rtx_patients]
    
    rtx_svm <- one_class_svm_detect(Xtrain,Xtest,plot=T)
    which_rtx_svm <- which(rtx_svm==T)
    which.match.PS <- c(which_keep_patients,which_rtx_svm)
  }
  
  # PS.model = adalasso(x = as.matrix(Xi)
  #                     , y = as.factor(Ti)
  #                     , family = .family
  #                     , .return_model = T
  #                     , weights = weights
  #                     , lambda.min=lambda.min[1]
  #                     , keep_vars=keep_set)
  #               
  # saveRDS(PS.model,file=save_model_dir[1])
  # 
  # PS.coef = coef(PS.model, s = lambda.min[1])
  # PS.var = names(PS.coef[Matrix::which(PS.coef!=0),])[-1]
  # a = cbind(rep(1,nrow(Xi)), Xi) %*% t(t(PS.coef))
  # # outcome ALASSO (Cheng eqn 10) 
  # 
  # # if(!is.null(add_transform_Xi)){
  # #   Xi <- cbind(Xi,add_transform_Xi)%>%as.matrix(.)
  # # }else{
  # #   Xi <- Xi%>%as.matrix(.)
  # # }
  # 
  # columns_exclude <- colnames(add_transform_Xi$add_transform_X_ps)[colnames(add_transform_Xi$add_transform_X_ps) %nin% colnames(add_transform_Xi$add_transform_X_oc)]
  # Xi = Xi[,colnames(Xi)%nin%columns_exclude]
  # OR.coef = adalasso(x = cbind(Xi[!is.na(Yi),]
  #                              , Trt=Ti[!is.na(Yi)])
  #             , y = Yi[!is.na(Yi)]
  #             , family = "binomial"
  #             , lambda.min=lambda.min[2]
  #             , .return_model = T
  #             , weights = weights[!is.na(Yi)]
  #             , keep_vars = c("Trt",keep_set)
  #             )
  # if(!is.null(save_model_dir)){
  #   saveRDS(OR.coef,file=save_model_dir[2])
  # }
  # # Kernel estimator based on coefs from 9/10 above 
  # 
  # OR = coef(OR.coef,s=lambda.min[2])
  # OR.var = names(OR[Matrix::which(OR != 0),])[-1] # Removing the intercept (first element)
  # 
  # OR.coef.noTrt = coef(OR.coef, s = lambda.min[2])[-which(rownames(coef(OR.coef, s = lambda.min[2]))=="Trt"),]
  # b = cbind(rep(1,nrow(Xi)), Xi) %*% OR.coef.noTrt
  # S = cbind(a, b)
  # S_preproc = apply(S, 2, function(x) (x-mean(x))/ifelse(sd(x)==0, 1, sd(x)) )
  # S_cdf = apply(S_preproc, 2, pnorm)
  # 
  # plugin = c(sd(S_cdf[1,])*nrow(Xi)^(-1/5)
  #            , sd(S_cdf[2,])*sum(!is.na(Yi))^(-1/5)
  # )
  # 
  # np_preproc_pred = c()
  # for(i in 1:nrow(S_cdf)){
  #   num1 = gaus4((-S_cdf[,1] + S_cdf[i,1]) / plugin[1])
  #   num2 = gaus4((-S_cdf[,2] + S_cdf[i,2]) / plugin[2])
  #   np_preproc_pred = c(np_preproc_pred, (t(num1*num2) %*% (Ti * weights)) / t(num1 * num2) %*% weights)
  # }

  return(list(PS = np_preproc_pred.no.RTX[which.match.PS]
              , PS.var = PS.var
              , OR.var = OR.var
              , PS.model = PS.model.no.RTX
              , which.match.PS = which.match.PS)
  )
  
}

############## # 
# Robust ATE 
############## #

ATE_DiPS = function(Ti, Yi, PS
                    , z_star
                    , weights = NULL){
  
  # if(any(min(PS)<=0, max(PS)>=1) & !.IPW_stabilize ) warning("IPW values beyond (0,1) detected but stabilizing turned off!!!")
  IPW = Ti/PS + (1-Ti)/(1-PS)
  
  mu_1 = sum(weights*Ti*Yi / PS) / sum(Ti*weights / PS)
  mu_0 = sum(weights * (1-Ti)* Yi / (1-PS)) / sum((1-Ti) * weights / (1-PS))
  
  .output = list(.ate = mu_1 - mu_0, m1=mu_1, m0=mu_0)
  return(.output)
  
}


############### #
# Full calculation
############### # 
SS_DR_mean = function(analytic_object # list of object: X,A,W
                      , .outcome # label
                      , pweights = NULL
                      , add_transform_X = NULL
                      , PS.model = "adalasso"
                      , load_model_dir = NULL
                      , trim = FALSE
                      , SS = FALSE # semi-supervised
                      , lambda.min.no.RTX = NA
                      , lambda.min = NA
                      , save_model_dir = NULL
                      , keep_set = NULL
                      , which_keep_patients = NULL
){
  
  if(!is.null(add_transform_X)){
    X <- cbind(analytic_object$X,add_transform_X$add_transform_X_ps)%>%as.matrix(.)
    return_X<-X%>%as.matrix(.)
    # X <- orthogonalize(X,keep_set)%>%as.matrix(.)
  }else{
    X <- analytic_object$X
    return_X<-X%>%as.matrix(.)
    # X <- orthogonalize(X,keep_set)%>%as.matrix(.)
  }

  A = analytic_object$A # already numeric
  op_mat<-NULL
  combinations<-data.frame(Var1=rep("A",dim(X)[2]),Var2=colnames(X))
  interaction_pairs <- split(combinations, seq(nrow(combinations)))    
  add_transform_Xfull <- NULL # transform_var(Xfull,op_mat,interaction_pairs)
  
  indx_test <- which(analytic_object$PATIENT_NUM == 528)

  # PS
  propens = PS_func(Xi = X
                    , Ti = analytic_object$A
                    , Yi = analytic_object[[.outcome]]
                    , .model = PS.model
                    , .outcome = .outcome
                    , .family = "binomial"
                    , .nfolds=5
                    , weights = pweights
                    , load_model_dir = load_model_dir
                    , lambda.min.no.RTX = lambda.min.no.RTX[1:2]
                    , lambda.min = lambda.min[1:2]
                    , add_transform_Xi = add_transform_X
                    , save_model_dir = save_model_dir[1:2]
                    , keep_set = keep_set
                    , analytic_object = analytic_object
                    , which_keep_patients = which_keep_patients
                    , indx_test = indx_test
  )
  .pi = propens$PS 
  PS.var = propens$PS.var
  
  labels = analytic_object[[.outcome]]
  
  # trimmed  
  .labeled.removed = 0
  .unlabeled.removed = 0
  .keep = propens$which.match.PS
  patient_id_keep = analytic_object$PATIENT_NUM[.keep]

  trimmed = T
  X = X[.keep,]
  return_X = return_X[.keep,]
  labels = labels[.keep]
  analytic_object$A = analytic_object$A[.keep]
  analytic_object$W = analytic_object$W[.keep,]
  pweights = pweights[.keep]
  add_transform_Xfull = add_transform_Xfull[.keep,]
    
  .pi_trim = pmax(pmin(.pi, 0.99), 0.01)
  
  A = analytic_object$A # already numeric
  Xfull = as.matrix(cbind(A,X))
  
  columns_exclude <- colnames(add_transform_X$add_transform_X_ps)[colnames(add_transform_X$add_transform_X_ps) %nin% colnames(add_transform_X$add_transform_X_oc)]
  Xfull = Xfull[,colnames(Xfull)%nin%columns_exclude]

  if(!is.null(add_transform_Xfull)){
    Xfull = as.matrix(cbind(A,X,add_transform_Xfull))
  }else{
    Xfull = as.matrix(cbind(A,X))
  }
  
  if(SS == FALSE){ # only supervised learning

    n_control = length(which(A==0 & !is.na(labels)))
    n_treat = length(which(A==1 & !is.na(labels)))
    
    ## OR
    outreg = adalasso(x = Xfull[!is.na(labels),],
                    y = labels[!is.na(labels)],
                    family = "binomial",
                    type.measure = "auc",
                    lambda.min=lambda.min[3],
                    .return_model = TRUE,
                    weights = pweights[!is.na(labels)],
                    keep_vars = c("A",keep_set))
    
    if(!is.null(save_model_dir)){
      saveRDS(outreg,file=save_model_dir[3])
    }
    
    # Get the names of variables where the coefficients are non-zero
    OR.var = names(coef(outreg,s=lambda.min[3])[Matrix::which(coef(outreg,s=lambda.min[3]) != 0),])[-1]
    
    Xfull1 = cbind(rep(1,length(A)),X,add_transform_Xfull)
    mu_1 = predict(outreg, newx = as.matrix(Xfull1), s=lambda.min[3], type = "response") # A=1 # omitted s="lambda.min", 
    Xfull0 = cbind(rep(0,length(A)),X,add_transform_Xfull)
    mu_0 = predict(outreg, newx = as.matrix(Xfull0), s=lambda.min[3], type = "response") # A=0 # s="lambda.min", 
    
    pwA1 = .pi_trim
    EY = pwA1*mu_1+(1-pwA1)*mu_0
    
    ## ATE Estimation ####
    dummy = rep(0,length(A))
    Y_true_binary = coalesce(labels, dummy) # ALERT: only labels positions are useful, the others are just useless dummies
    individual_mean_diff_true=mu_1-mu_0+(A/.pi_trim)*(Y_true_binary-mu_1)-(1-A)/(1-.pi_trim)*(Y_true_binary-mu_0)
    
    m1 = mean(mu_1+(A/.pi_trim)*(Y_true_binary-mu_1))
    m0 = mean(mu_0+(1-A)/(1-.pi_trim)*(Y_true_binary-mu_0))
    
    ATE = m1-m0
    
    return(list(ATE = ATE
                , SS = SS
                , Crump.Labeled.Removed = .labeled.removed
                , Crump.Unlabeled.Removed = .unlabeled.removed
                , Crump.Trimmed = trimmed
                , keep_untrim_index = .keep
                , patient_id_keep = patient_id_keep
                , OR.var = OR.var
                , PS.var = PS.var
                , PS.model = propens$PS.model
                , pwA1 = c(pwA1)[!is.na(labels)]
                , EY = c(EY)[!is.na(labels)]
                , A = analytic_object$A[!is.na(labels)]
                , Y = labels[!is.na(labels)]
                , input_data = data.frame(X)[!is.na(labels),]
                , m1=m1
                , m0=m0
                , n_control=n_control
                , n_treat=n_treat
    )
    )
    
  }else{ # semi-supervised learning with calibration
    
    n_control = length(which(A==0))
    n_treat = length(which(A==1))
    
    ## Calibration
    U_pi = A/.pi_trim + (1-A)/(1-.pi_trim)
    XSS = as.matrix(cbind(Xfull,analytic_object$W,U_pi))
    calireg = adalasso(x = as.matrix(XSS[!is.na(labels),])
                       , y = labels[!is.na(labels)]
                       , family = "binomial"
                       , type.measure = "auc"
                       , lambda.min=lambda.min[4]
                       , .return_model=T
                       , weights = pweights[!is.na(labels)]
                       , keep_vars = c("A","PostDMT_ensemble_edss"))
    
    if(!is.null(save_model_dir)){
      saveRDS(calireg,file=save_model_dir[4])
    }
    
    OR.var = names(coef(calireg,s=lambda.min[4])[Matrix::which(coef(calireg,s=lambda.min[4]) != 0),])[-1]

    Xfull1 = cbind(rep(1,length(A)),X,add_transform_Xfull)
    XSS1 = cbind(Xfull1,analytic_object$W,U_pi)
    eta_1 = predict(calireg, newx = as.matrix(XSS1), s=lambda.min[4], type = "response") # A=1, s="lambda.min", 
    
    Xfull0 = cbind(rep(0,length(A)),X,add_transform_Xfull)
    XSS0 = cbind(Xfull0,analytic_object$W,U_pi)
    eta_0 = predict(calireg, newx = as.matrix(XSS0), s=lambda.min[4], type = "response") # A=0, s="lambda.min", 

    # Evaluate the accuracy and AUC based on the combined predictions
    eta = predict(calireg, newx = as.matrix(XSS), s=lambda.min[4], type = "response") %>% c() %>% as.numeric(.)
    eta_binary = predict(calireg, newx = as.matrix(XSS), s=lambda.min[4], type = "class") %>% c() %>% as.numeric(.)
    test_acc = sum(eta_binary[!is.na(labels)] == labels[!is.na(labels)]) / length(which(!is.na(labels)))
    test_auc = as.numeric(auc(roc(labels[!is.na(labels)], as.numeric(eta)[!is.na(labels)])))
    
    Y_true_binary = coalesce(labels, eta_binary) # currently useless, we do not force known labels to be true yet!
    
    .dips.output = ATE_DiPS(Ti = A
                            , Yi = Y_true_binary
                            , PS = .pi_trim
                            , weights = pweights)
    

    pwA1 = .pi_trim
    EY = pwA1*eta_1+(1-pwA1)*eta_0
    
    ATE = .dips.output$.ate 
    m1 = .dips.output$m1
    m0 = .dips.output$m0
    # individual_mean_diff_impute=eta_1-eta_0+(A/.pi_trim)*(Y_true_binary-eta_1)-(1-A)/(1-.pi_trim)*(Y_true_binary-eta_0)
    # ATE = mean(individual_mean_diff_impute)
    
    return(list(ATE = ATE
                , SS = SS
                , Impute_Acc = test_acc
                , Impute_AUC = test_auc
                , Crump.Labeled.Removed = .labeled.removed
                , Crump.Unlabeled.Removed = .unlabeled.removed
                , Crump.Trimmed = trimmed
                , keep_untrim_index = .keep
                , patient_id_keep = patient_id_keep
                , OR.var = propens$OR.var
                , PS.var = PS.var
                , PS.model = propens$PS.model
                , pwA1 = c(pwA1)
                , EY = c(EY)#[!is.na(labels)]
                , A = analytic_object$A
                , Y = Y_true_binary #labels[!is.na(labels)]
                , input_data = list("A"=data.frame(return_X),
                                    "Y"=data.frame(return_X)#[!is.na(labels),]
                )
                , m1=m1
                , m0=m0
                , n_control=n_control
                , n_treat=n_treat
    )
    )
    
  }
  
}

# Inverting CI's to P-values 
perturb.pvalue = function(.ATE){
  CI = quantile(.ATE, c(0.025, 0.975))
  
  mu = mean(.ATE)
  sgn = sign(mu)
  sigma = sd(.ATE)
  
  .md = (1 + (.ATE - mu)^2 / sigma)^-1
  
  .small = which(sgn*.ATE>0)[ which.min( sgn*.ATE[which(sgn*.ATE>0)] ) ]
  
  .small = which(sgn*.ATE>0)[which.min( sgn*.ATE[which(sgn*.ATE>0)])]
  return(1 - rank(-.md)[.small] / 1000)
}

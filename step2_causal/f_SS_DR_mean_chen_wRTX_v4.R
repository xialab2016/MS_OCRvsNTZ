library(ggplot2)
source(here("Code", "step2_causal", "f_pls_umap.R"))

gaus4 = function(x) 0.5*(3-x^2)*dnorm(x)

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
  
  Xi <- Xi[, !grepl("rtx_indx", colnames(Xi))]
  
  if(is.data.frame(Xi)) Xi = as.matrix(Xi) else if(!is.matrix(Xi)) stop("Xi not matrix or dataframe cannot continue")
  
  if(is.null(weights)) weights = rep(1, length(Ti))

  
  # if(!is.null(load_model_dir)){
  #   PS.model = readRDS(load_model_dir[1])
  # }else{
    PS.model = adalasso(x = Xi
                        , y = as.factor(Ti)
                        , family = .family
                        , .return_model = T
                        , weights = weights
                        , lambda.min=lambda.min[1]
                        , keep_vars=keep_set)
    
  # }
  saveRDS(PS.model,file=save_model_dir[1])
  
  PS.coef = coef(PS.model, s = lambda.min[1])
  PS.var = names(PS.coef[Matrix::which(PS.coef!=0),])[-1]
  a = cbind(rep(1,nrow(Xi)), Xi) %*% Matrix::t(Matrix::t(PS.coef))
  
  # outcome ALASSO (Cheng eqn 10) 
  
  columns_exclude <- colnames(add_transform_Xi$add_transform_X_ps)[colnames(add_transform_Xi$add_transform_X_ps) %nin% colnames(add_transform_Xi$add_transform_X_oc)]
  Xi = Xi[,colnames(Xi)%nin%columns_exclude]
  Xi <- Xi[, !grepl("rtx_indx", colnames(Xi))]
  
  # if(!is.null(load_model_dir)){
  #   OR.coef = readRDS(load_model_dir[2])
  # }else{
    OR.coef = adalasso(x = cbind(Xi[!is.na(Yi),]
                                 , Trt=Ti[!is.na(Yi)])
                       , y = Yi[!is.na(Yi)]
                       , family = "binomial"
                       , lambda.min=lambda.min[2]
                       , .return_model = T
                       , weights = weights[!is.na(Yi)]
                       , keep_vars = c("Trt",keep_set)
    )
  # }
  saveRDS(OR.coef,file=save_model_dir[2])
  
  # Kernel estimator based on coefs from 9/10 above 
  
  OR = coef(OR.coef,s=lambda.min[2])
  OR.var = names(OR[Matrix::which(OR != 0),])[-1] # Removing the intercept (first element)
  
  
  OR.coef.noTrt = coef(OR.coef, s = lambda.min[2])[-which(rownames(coef(OR.coef, s = lambda.min[2]))=="Trt"),]
  b = cbind(rep(1,nrow(Xi)), Xi) %*% OR.coef.noTrt
  
  S = cbind(a, b)
  S_preproc = apply(S, 2, function(x) (x-mean(x))/ifelse(sd(x)==0, 1, sd(x)))
  
  S_summary_stat <- rbind(apply(S, 2, mean), apply(S, 2, sd))
  print(length(save_model_dir))
  
  S_cdf = apply(S_preproc, 2, pnorm)
  
  plugin = c(sd(S_cdf[1,])*nrow(Xi)^(-1/5)
             , sd(S_cdf[2,])*sum(!is.na(Yi))^(-1/5)
  )
  
  np_preproc_pred = c()
  for(i in 1:nrow(S_cdf)){
    num1 = gaus4((-S_cdf[,1] + S_cdf[i,1]) / plugin[1])
    num2 = gaus4((-S_cdf[,2] + S_cdf[i,2]) / plugin[2])
    np_preproc_pred = c(np_preproc_pred, (t(num1*num2) %*% (Ti * weights)) / t(num1 * num2) %*% weights)
  }
  
  return(list(PS = np_preproc_pred
              , PS.var = PS.var
              , OR.var = OR.var
              , PS.model = PS.model)
  )
  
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

  print(save_model_dir)
  if(!is.null(add_transform_X)){
    X <- cbind(analytic_object$X,add_transform_X$add_transform_X_ps)%>%as.matrix(.)
    return_X<-X%>%as.matrix(.)
    #X <- orthogonalize(X,keep_set)%>%as.matrix(.)
  }else{
    X <- analytic_object$X
    return_X<-X%>%as.matrix(.)
    #X <- orthogonalize(X,keep_set)%>%as.matrix(.)
  }
  
  A = analytic_object$A # already numeric
  op_mat<-NULL
  combinations<-data.frame(Var1=rep("A",dim(X)[2]),Var2=colnames(X))
  interaction_pairs<-split(combinations, seq(nrow(combinations)))    
  add_transform_Xfull <- NULL # transform_var(Xfull,op_mat,interaction_pairs)
  
  indx_test <- which(analytic_object$PATIENT_NUM == 528)

  # PS
  propens = PS_func(Xi = X
                    , Ti = as.numeric(analytic_object$treatment_desc == "RITUXIMAB")
                    , Yi = analytic_object[[.outcome]]
                    , .model = PS.model
                    , .outcome = .outcome
                    , .family = "binomial"
                    , .nfolds=5
                    , weights = pweights
                    , load_model_dir = load_model_dir
                    , lambda.min.no.RTX = NULL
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
  
  print(.pi)
  
  if(trim == TRUE){ # applying Crump trimming
    
    is_extreme <- (.pi < 0.01 | .pi > 0.99) #.pi < 0.5 | .pi > 0.975
    # is_extreme <- logical(0)
    # is_extreme <- (.pi < 0.01 | .pi > 0.99) # If we want to keep all RTX patients
    print("print number of extreme patients")
    print(sum(is_extreme))
    is_rituximab <- analytic_object$treatment_desc == "RITUXIMAB"
    
    labeled_removed <- which(is_extreme & !is.na(labels) & is_rituximab)
    unlabeled_removed <- which(is_extreme & is.na(labels) & is_rituximab)
    
    all_removed <- unique(c(labeled_removed, unlabeled_removed))
    
    if(length(all_removed) == 0){
      .keep = seq(1,length(.pi))
    }else{
      .keep = seq(1,length(.pi))[-all_removed] # which(.pi>=0.01 & .pi<=0.99)
    }

    print(length(.keep))
    patient_id_keep = analytic_object$PATIENT_NUM[.keep]
    
    print(paste("labeled removed",labeled_removed))
    print(paste("unlabeled removed",unlabeled_removed))
    print(paste("remaining length",length(.keep)))
    
    X_plot <- X[, !grepl("rtx_indx", colnames(X))]
    print(paste("Dimension of X plot", dim(X_plot)))
    data_plot_list <- list(X=X, Y=rep(1,nrow(X)), treatment_labels=analytic_object$treatment_desc)
    data_plot_list$Y[all_removed] <- 0
    data_plot_list$treatment_labels[data_plot_list$treatment_labels == "NATALIZUMAB"] <- "NTZ"
    data_plot_list$treatment_labels[data_plot_list$treatment_labels == "OCRELIZUMAB"] <- "OCR"
    data_plot_list$treatment_labels[data_plot_list$treatment_labels == "RITUXIMAB"] <- "RTX"
    data_plot_list$treatment_labels[all_removed] <- "RTX-outlier"
    data_plot_list$PATIENT_NUM <- analytic_object$PATIENT_NUM 
      
    if(length(.keep) >= 10){
      trimmed = T
      .pi=.pi[.keep]
      X = X[.keep,]
      return_X = return_X[.keep,]
      labels = labels[.keep]
      analytic_object$A = analytic_object$A[.keep]
      analytic_object$W = analytic_object$W[.keep,]
      analytic_object$treatment_desc = analytic_object$treatment_desc[.keep]
      analytic_object$PATIENT_NUM = analytic_object$PATIENT_NUM[.keep]
      pweights = pweights[.keep]
      add_transform_Xfull = add_transform_Xfull[.keep,]
    }else{
      trimmed = F
      .keep = 1:length(.pi)
      print("Error: nothing to keep!No trimming")
    }
    
  }else{
    labeled_removed = 0
    unlabeled_removed = 0
    trimmed = F
    .keep = 1:length(.pi)
    patient_id_keep = analytic_object$PATIENT_NUM
  }

  .pi_trim = pmax(pmin(.pi, 0.99), 0.01)
  
  if(length(load_model_dir) == 4){
    ps_nortx <- readRDS(load_model_dir[4])
  }

  ps_rtx <- data.frame(PATIENT_NUM=analytic_object$PATIENT_NUM,ipw=.pi_trim)
  print(colnames(ps_nortx))
  print(colnames(ps_rtx))
  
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
    
    which_ntz_labeled <- which(A == 0 & !is.na(labels)) # A0
    which_bcd_labeled <- which(A == 1 & !is.na(labels)) # A1+A2
    which_ntz_ocr_labeled <- which(analytic_object$treatment_desc!="RITUXIMAB" & !is.na(labels)) #A0+A1
    
    df_ps <- data.frame(PATIENT_NUM = analytic_object$PATIENT_NUM,
                        match_id_nortx=match(analytic_object$PATIENT_NUM,ps_nortx$PATIENT_NUM),
                        match_id_rtx=match(analytic_object$PATIENT_NUM,ps_rtx$PATIENT_NUM)) # fill in rtx with prob 1 (meaning that they will always belong to ocr group)
    df_ps$ps_nortx <- ps_nortx$ipw[df_ps$match_id_nortx]
    df_ps$ps_rtx <- ps_rtx$ipw[df_ps$match_id_rtx]
    df_ps$ps_nortx[is.na(df_ps$ps_nortx)] <- 0.99
    
    pwA12 <- (1-df_ps$ps_rtx)/(df_ps$ps_rtx + df_ps$ps_nortx*(1-df_ps$ps_rtx)) # full
    pwA0 <- 1-df_ps$ps_nortx # full
    
    print(pwA12)
    print(pwA0)
  
    ## ATE Estimation (AIPW) ####
    dummy = rep(0,length(A))
    Y_true_binary = coalesce(labels, dummy) # ALERT: only labels positions are useful, the others are just useless dummies
    
    m1 = mean(mu_1[which_ntz_ocr_labeled]) + mean((pwA12 * (Y_true_binary-mu_1))[which_bcd_labeled])
    m0 = mean(mu_0[which_ntz_ocr_labeled]) + mean((pwA0 * (Y_true_binary-mu_0))[which_ntz_labeled])
    
    ATE = m1-m0
    
    EY = pwA12*mu_1+pwA0*mu_0
    
    
    # following codes are for plotting
    data_plot_list$match_id_nortx <- match(data_plot_list$PATIENT_NUM,ps_nortx$PATIENT_NUM)
    data_plot_list$ps_nortx <- ps_nortx$ipw[data_plot_list$match_id_nortx]
    data_plot_list$ps_nortx[is.na(data_plot_list$ps_nortx)] <- 1
    data_plot_list$pwA12 <- pmax((1-propens$PS)/(propens$PS + data_plot_list$ps_nortx*(1-propens$PS)),0.0001)  # pmin(pmax(,0.0001),0.9999)
    data_plot_list$pwA0 <- pmin(pmax(1-data_plot_list$ps_nortx,0.0001),0.9999)
    data_plot_list$X[data_plot_list$treatment_labels == "NTZ",] <- data_plot_list$X[data_plot_list$treatment_labels == "NTZ",]/data_plot_list$pwA0[data_plot_list$treatment_labels == "NTZ"]
    data_plot_list$X[data_plot_list$treatment_labels != "NTZ",] <- data_plot_list$X[data_plot_list$treatment_labels != "NTZ",]/data_plot_list$pwA12[data_plot_list$treatment_labels != "NTZ"]
    pls_umap_visualization(data_plot_list$X, data_plot_list$Y, data_plot_list$treatment_labels)
    # print("Here!")
    
    return(list(ATE = ATE
                , SS = SS
                , Crump.Labeled.Removed = labeled_removed
                , Crump.Unlabeled.Removed = unlabeled_removed
                , Crump.Trimmed = trimmed
                , keep_untrim_index = .keep
                , patient_id_keep = patient_id_keep
                , OR.var = OR.var
                , PS.var = PS.var
                , PS.model = propens$PS.model
                , pwA12 = c(pwA12)[!is.na(labels)]
                , pwA0 = c(pwA0)[!is.na(labels)]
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
    
    which_ntz <- which(A == 0) # A0
    which_bcd <- which(A == 1) # A1+A2
    which_ntz_ocr <- which(analytic_object$treatment_desc!="RITUXIMAB") #A0+A1
    
    df_ps <- data.frame(PATIENT_NUM = analytic_object$PATIENT_NUM,
                        match_id_nortx=match(analytic_object$PATIENT_NUM,ps_nortx$PATIENT_NUM),
                        match_id_rtx=match(analytic_object$PATIENT_NUM,ps_rtx$PATIENT_NUM)) # fill in rtx with prob 1 (meaning that they will always belong to ocr group)
    df_ps$ps_nortx <- ps_nortx$ipw[df_ps$match_id_nortx]
    df_ps$ps_rtx <- ps_rtx$ipw[df_ps$match_id_rtx]
    df_ps$ps_nortx[is.na(df_ps$ps_nortx)] <- 0.99
    
    pwA12 <- (1-df_ps$ps_rtx)/(df_ps$ps_rtx + df_ps$ps_nortx*(1-df_ps$ps_rtx)) # full
    pwA0 <- 1-df_ps$ps_nortx # full
    
    ## ATE Estimation (AIPW) ####
    m1 = mean(eta_1[which_ntz_ocr]) + mean((pwA12 * (Y_true_binary-eta_1))[which_bcd])
    m0 = mean(eta_0[which_ntz_ocr]) + mean((pwA0 * (Y_true_binary-eta_0))[which_ntz])
    
    ATE = m1-m0
    
    EY = pwA12*eta_1+pwA0*eta_0
    
    return(list(ATE = ATE
                , SS = SS
                , Impute_Acc = test_acc
                , Impute_AUC = test_auc
                , Crump.Labeled.Removed = labeled_removed
                , Crump.Unlabeled.Removed = unlabeled_removed
                , Crump.Trimmed = trimmed
                , keep_untrim_index = .keep
                , patient_id_keep = patient_id_keep
                , OR.var = propens$OR.var
                , PS.var = PS.var
                , PS.model = propens$PS.model
                , pwA12 = c(pwA12)
                , pwA0 = c(pwA0)
                , EY = c(EY)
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

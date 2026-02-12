# library(np)

gaus4 = function(x) 0.5*(3-x^2)*dnorm(x)


############################## # 
# ridge_regression
############################## #

# A simple regression with pre-selected features
simple_glm <- function(X, y, family = "binomial", .return_model = FALSE) {
  
  glm_model <- glm(y ~ ., data = data.frame(y = y, X), family = family)  # Fit a GLM model
  
  # Step 4: Return the model or coefficients based on the user's choice
  if (.return_model) {
    return(glm_model)  # Return the full GLM model
  } else {
    return(coef(glm_model))  # Return the coefficients of the GLM model
  }
}

############################## #
# PS
############################## #

PS_func_boot=function(Xi, Ti, Yi, .family, .outcome, .model, .nfolds=5, weights=NULL, load_model_dir=NULL, lambda.min.no.RTX = NA, lambda.min=NA, add_transform_Xi=NULL, save_model_dir=NULL){
  
  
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
    
    if(length(load_model_dir) == 6){
      S_summary_stat <- readRDS(load_model_dir[5])
      S_mean <- S_summary_stat[1,]
      S_sd <- S_summary_stat[2,]
      ps_keep <- readRDS(load_model_dir[6])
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
    
    # if(!is.null(indx_test)){
    #   print(np_preproc_pred.no.RTX[indx_test])
    # }
    

  }
    
  
  return(list(PS = np_preproc_pred.no.RTX
              , PS.var = PS.var
              , OR.var = OR.var
              , PS.model = PS.model.no.RTX)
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
SS_DR_mean_boot = function(analytic_object # list of object: X,A,W
                           , .outcome # label
                           , pweights = NULL
                           , add_transform_X = NULL
                           , PS.model = "ridge_regression"
                           , load_model_dir = NULL
                           , lambda.min.no.RTX = NA
                           , trim = FALSE
                           , SS = FALSE # semi-supervised
                           , lambda.min = NA
                           , save_model_dir = NULL
                           , keep_set=NULL
){

  if(!is.null(add_transform_X)){
    X <- cbind(analytic_object$X,add_transform_X$add_transform_X_ps)%>%as.matrix(.)
    # X <- orthogonalize(X,keep_set)%>%as.matrix(.)
  }else{
    X <- analytic_object$X%>%as.matrix(.)
    # X <- orthogonalize(X,keep_set)%>%as.matrix(.)
  }
  
  A = analytic_object$A # already numeric
  Xfull = as.matrix(cbind(A,X))
  op_mat<-NULL
  combinations<-data.frame(Var1=rep("A",dim(X)[2]),Var2=colnames(X))
  interaction_pairs <- split(combinations, seq(nrow(combinations)))    
  add_transform_Xfull <- NULL # transform_var(Xfull,op_mat,interaction_pairs)
  
  labels = analytic_object[[.outcome]]
  
  # print(SS)
  # if(SS==F){
  #   X = X[!is.na(labels),]
  #   Xfull = Xfull[!is.na(labels),]
  #   analytic_object$A = analytic_object$A[!is.na(labels)]
  #   analytic_object$W = analytic_object$W[!is.na(labels),]
  #   pweights = pweights[!is.na(labels)]
  #   labels = labels[!is.na(labels)]
  #   # add_transform_Xfull = add_transform_Xfull[!is.na(labels),]
  # }
  
  # PS
  propens = PS_func_boot(Xi = X
                         , Ti = analytic_object$A
                         , Yi = labels
                         , .model = PS.model
                         , .outcome = .outcome
                         , .family = "binomial"
                         , .nfolds=5
                         , weights = pweights
                         , load_model_dir = load_model_dir#[1:2]
                         , lambda.min.no.RTX = lambda.min.no.RTX[1:2]
                         , lambda.min = lambda.min[1:2]
                         , add_transform_Xi = add_transform_X
                         , save_model_dir = save_model_dir
  )
  
  print("boot")
  .pi = propens$PS 
  PS.var = propens$PS.var
  
  if(trim == TRUE){ # applying Crump trimming
    
    .labeled.removed = sum((.pi<0.01| .pi>0.99) & !is.na(labels) )
    .unlabeled.removed = sum((.pi<0.01 | .pi>0.99) & is.na(labels) )
    .keep = which(.pi>=0.01 & .pi<=0.99)
    print(.labeled.removed)
    print(.unlabeled.removed)
    
    if(length(.keep) >= 10){
      trimmed = T
      .pi=.pi[.keep]
      X = X[.keep,]
      labels = labels[.keep]
      analytic_object$A = analytic_object$A[.keep]
      analytic_object$W = analytic_object$W[.keep,]
      pweights = pweights[.keep]
      add_transform_Xfull = add_transform_Xfull[.keep,]
    }else{
      trimmed = F
      .keep = 1:length(.pi)
      print("Error: nothing to keep!No trimming")
    }
    
  }else{
    .labeled.removed = 0
    .unlabeled.removed = 0
    trimmed = F
    .keep = 1:length(.pi)
  }
  
  .pi_trim = pmax(pmin(.pi, 0.99), 0.01)
  A = analytic_object$A # already numeric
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
    outreg.est <- coef(readRDS(load_model_dir[3]), s = lambda.min[3])
    OR.var <- rownames(outreg.est)[-1]
    OR.var <- OR.var[outreg.est[-1] != 0]
    
    outreg = glmnet::glmnet(alpha = 0,
                            x = as.matrix(Xfull[!is.na(labels),OR.var, drop = FALSE]),
                            y = labels[!is.na(labels)],
                            family = "binomial",
                            lambda.min = 0.00001,
                            weights = pweights[!is.na(labels)],
                            keep_vars = "A"
    )
    
    print(dim(as.matrix(Xfull[!is.na(labels),OR.var, drop = FALSE])))
    
    Xfull1 = cbind(A=rep(1,length(A)),X,add_transform_Xfull)
    mu_1 = predict(outreg, newx = as.matrix(Xfull1)[, OR.var, drop = FALSE], s = 0.00001, type = "response") # A=1 # omitted s="lambda.min", 
    Xfull0 = cbind(A=rep(0,length(A)),X,add_transform_Xfull)
    mu_0 = predict(outreg, newx = as.matrix(Xfull0)[, OR.var, drop = FALSE], s = 0.00001, type = "response") # A=0 # s="lambda.min", 
    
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
    
    calireg.est <- coef(readRDS(load_model_dir[4]), s = lambda.min[4])
    OR.var <- rownames(calireg.est)[-1]
    OR.var <- OR.var[calireg.est[-1] != 0]
    calireg = glmnet::glmnet(alpha = 0 
                             , x = as.matrix(XSS[!is.na(labels), OR.var, drop = FALSE])
                             , y = labels[!is.na(labels)]
                             , family = "binomial"
                             , lambda.min=0.00001
                             , weights = pweights[!is.na(labels)]
                             , keep_vars = c("A","PostDMT_ensemble_edss"))
    
    print(dim(as.matrix(XSS[!is.na(labels), OR.var, drop = FALSE])))
    
    Xfull1 = cbind(A=rep(1,length(A)),X,add_transform_Xfull)
    XSS1 = cbind(Xfull1,analytic_object$W,U_pi)
    eta_1 = predict(calireg, newx = as.matrix(XSS1[, OR.var, drop = FALSE]), s=0.00001, type = "response") # A=1, s="lambda.min", 
    
    Xfull0 = cbind(A=rep(0,length(A)),X,add_transform_Xfull)
    XSS0 = cbind(Xfull0,analytic_object$W,U_pi)
    eta_0 = predict(calireg, newx = as.matrix(XSS0)[, OR.var, drop = FALSE], s=0.00001, type = "response") # A=0, s="lambda.min", 
    
    # Evaluate the accuracy and AUC based on the combined predictions
    eta = predict(calireg, newx = as.matrix(XSS)[, OR.var, drop = FALSE], s=0.00001, type = "response")
    eta_binary = predict(calireg, newx = as.matrix(XSS)[, OR.var, drop = FALSE], s=0.00001, type = "class") %>% c() %>% as.numeric(.)
    
    test_acc = sum(eta_binary[!is.na(labels)] == labels[!is.na(labels)]) / length(which(!is.na(labels)))
    test_auc = as.numeric(auc(roc(labels[!is.na(labels)], as.numeric(eta)[!is.na(labels)])))
    
    Y_true_binary = coalesce(labels, eta_binary) # ALERT: only labels positions are useful, the others are just useless dummies
    
    .dips.output = ATE_DiPS(Ti = A
                            , Yi = Y_true_binary
                            , PS = .pi_trim
                            , weights = pweights)
    
    
    pwA1 = .pi_trim
    EY = pwA1*eta_1+(1-pwA1)*eta_0
    
    # 
    # individual_mean_diff_impute=eta_1-eta_0+(A/.pi_trim)*(Y_true_binary-eta_1)-(1-A)/(1-.pi_trim)*(Y_true_binary-eta_0)
    # 
    # ATE = mean(individual_mean_diff_impute)
    ATE = .dips.output$.ate 
    m1=.dips.output$m1
    m0=.dips.output$m0
    
    return(list(ATE = ATE
                , SS = SS
                , Impute_Acc = test_acc
                , Impute_AUC = test_auc
                , Crump.Labeled.Removed = .labeled.removed
                , Crump.Unlabeled.Removed = .unlabeled.removed
                , Crump.Trimmed = trimmed
                , keep_untrim_index = .keep
                , OR.var = OR.var
                , PS.var = PS.var
                , PS.model = propens$PS.model
                , pwA1 = c(pwA1)
                , EY = c(EY)#[!is.na(labels)]
                , A = analytic_object$A
                , Y = Y_true_binary #labels[!is.na(labels)]
                , input_data = list("A"=data.frame(X),
                                    "Y"=data.frame(X)#[!is.na(labels),]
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

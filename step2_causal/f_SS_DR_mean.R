
############################## # 
# lasso 
############################## #

# A simple lasso
lasso = function(..., lambda.min = NULL, .return_model = FALSE) {
  lassofit = glmnet::glmnet(alpha = 1, ...)  # Lasso regression with alpha = 0
  
  # # If lambda.min is not provided, choose the minimum lambda
  # if (is.null(lambda.min)) {
  #   lambda.min = adafit$lambda.min  # Choose the lambda.min from the adaptive Lasso fit
  # }
  
  # Return the model if .return_model is TRUE
  if (.return_model) {
    return(lassofit)
  } else {
    # Otherwise, return the coefficients at lambda.min
    return(drop(coef(lassofit, s = lambda.min)))
  }
}

# A simple adaptive lasso
adalasso = function(..., lambda.min = NULL, .return_model = FALSE) {
  # First fit ridge regression to compute adaptive weights
  ridgefit = glmnet::glmnet(alpha = 0, ...)  # Ridge regression with alpha = 0
  
  # Compute adaptive weights (exclude intercept with [-1])
  adawgt = 1 / abs(coef(ridgefit, s = lambda.min)[-1])
  
  # Fit the adaptive Lasso using the adaptive weights
  adafit = glmnet::glmnet(penalty.factor = adawgt, ...)
  
  # # If lambda.min is not provided, choose the minimum lambda
  # if (is.null(lambda.min)) {
  #   lambda.min = adafit$lambda.min  # Choose the lambda.min from the adaptive Lasso fit
  # }
  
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

PS_func=function(Xi, Ti, Yi, .family, .outcome, .model, .nfolds=5, weights=NULL, load_model_dir=NULL, lambda.min=NA){
  
  if(is.data.frame(Xi)) Xi = as.matrix(Xi) else if(!is.matrix(Xi)) stop("Xi not matrix or dataframe cannot continue")
  
  if(is.null(weights)) weights = rep(1, length(Ti))
  # treatment ALASSO (Cheng eqn 9)
  model.res = other_func(X = Xi, y = Ti, model = .model, family = .family, 
                             weights = weights, k = .nfolds, load_model_dir=NULL, lambda.min=lambda.min)
  
  PS.model = model.res$model.fit
  PS = model.res$a
  PS.var = model.res$model.topk
  
  return(list(PS = PS
              , PS.var = PS.var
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
                                , lambda.min = NA
){
  
  if(!is.null(add_transform_X)){
    X <- cbind(analytic_object$X,add_transform_X)%>%as.matrix(.)
  }else{
    X <- analytic_object$X%>%as.matrix(.)
  }

  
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
                      , lambda.min = lambda.min[1]
  )
  
  .pi = propens$PS 
  PS.var = propens$PS.var
  
  labels = analytic_object[[.outcome]]
  
  if(trim == TRUE){ # applying Crump trimming
    
    .labeled.removed = sum((.pi<0.05| .pi>0.95) & !is.na(labels) )
    .unlabeled.removed = sum((.pi<0.05 | .pi>0.95) & is.na(labels) )
    .keep = which(.pi>=0.05 & .pi<=0.95)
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
  
  .pi_trim = pmax(pmin(.pi, 0.95), 0.05)
  
  if(SS == FALSE){ # only supervised learning
    
    ## OR
    A = analytic_object$A # already numeric
    Xfull = as.matrix(cbind(A,X))
    
    outreg1 = adalasso(x = Xfull[!is.na(labels)&A==1,],
                       y = labels[!is.na(labels)&A==1],
                       family = "binomial",
                       # type.measure = "auc",
                       # nfolds = 3,
                       lambda.min=lambda.min[2],
                       .return_model = TRUE,
                       weights = pweights[!is.na(labels)&A==1])
    
    outreg0 = adalasso(x = Xfull[!is.na(labels)&A==0,],
                       y = labels[!is.na(labels)&A==0],
                       family = "binomial",
                       # type.measure = "auc",
                       # nfolds = 3,
                       lambda.min=lambda.min[2],
                       .return_model = TRUE,
                       weights = pweights[!is.na(labels)&A==0])
    
    # Get the names of variables where the coefficients are non-zero
    OR1 = coef(outreg1,s=lambda.min[2])
    OR0 = coef(outreg0,s=lambda.min[2])
    OR.var = union(names(OR1[Matrix::which(OR1 != 0),])[-1],names(OR0[Matrix::which(OR0 != 0),])[-1])  # Removing the intercept (first element)
    
    Xfull1 = cbind(rep(1,length(A)),X)
    mu_1 = predict(outreg1, newx = as.matrix(Xfull1), s=lambda.min[2], type = "response") # A=1 # omitted s="lambda.min", 
    Xfull0 = cbind(rep(0,length(A)),X)
    mu_0 = predict(outreg0, newx = as.matrix(Xfull0), s=lambda.min[2], type = "response") # A=0 # s="lambda.min", 
    
    pwA1 = .pi_trim
    EY = pwA1*mu_1+(1-pwA1)*mu_0
  
    ## ATE Estimation ####
    dummy = rep(0,length(A))
    Y_true_binary = coalesce(labels, dummy) # ALERT: only labels positions are useful, the others are just useless dummies
    individual_mean_diff_true=mu_1-mu_0+(A/.pi_trim)*(Y_true_binary-mu_1)-(1-A)/(1-.pi_trim)*(Y_true_binary-mu_0)

    ATE = mean(individual_mean_diff_true[!is.na(labels)])
    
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
    )
    )
    
  }else{ # semi-supervised learning with calibration
    
    A = analytic_object$A # already numeric
    Xfull = as.matrix(cbind(A,X))
    
    # CR: Calibration regression
    XSS = as.matrix(cbind(Xfull,analytic_object$W))
    
    calireg1 = adalasso(x = XSS[!is.na(labels)&A==1,],
                        y = labels[!is.na(labels)&A==1],
                        family = "binomial",
                        # type.measure = "auc",
                        # nfolds = 3,
                        lambda.min=lambda.min[3],
                        .return_model = TRUE,
                        weights = pweights[!is.na(labels)&A==1])
    
    calireg0 = adalasso(x = XSS[!is.na(labels)&A==0,],
                        y = labels[!is.na(labels)&A==0],
                        family = "binomial",
                        lambda.min=lambda.min[3],
                        .return_model = TRUE,
                        weights = pweights[!is.na(labels)&A==0])
    
    Xfull1 = cbind(rep(1,length(A)),X)
    XSS1 = cbind(Xfull1,analytic_object$W)
    eta_1 = predict(calireg1, newx = as.matrix(XSS1), s=lambda.min[3], type = "response") # A=1, s="lambda.min", 
    
    Xfull0 = cbind(rep(0,length(A)),X)
    XSS0 = cbind(Xfull0,analytic_object$W)
    eta_0 = predict(calireg0, newx = as.matrix(XSS0), s=lambda.min[3], type = "response") # A=0, s="lambda.min", 
    
    # Evaluate the accuracy and AUC based on the combined predictions
    eta_binary = rep(NA,length(A))
    eta_binary1 = predict(calireg1, newx = as.matrix(XSS1), s=lambda.min[3], type = "class") %>% c() %>% as.numeric(.)#as.numeric(eta_1>eta_0) #, s="lambda.min"
    eta_binary[A==1] = eta_binary1[A==1]
    eta_binary0 = predict(calireg0, newx = as.matrix(XSS0), s=lambda.min[3], type = "class") %>% c() %>% as.numeric(.)
    eta_binary[A==0] = eta_binary0[A==0]
    test_acc = sum(eta_binary[!is.na(labels)] == labels[!is.na(labels)]) / length(which(!is.na(labels)))
    test_auc = as.numeric(auc(roc(labels[!is.na(labels)], as.numeric(eta_binary)[!is.na(labels)])))
    
    ## OR
    outreg1 = adalasso(x = Xfull[A==1,],
                       y = eta_binary[A==1],
                       family = "binomial",
                       lambda.min=lambda.min[2],
                       .return_model = TRUE,
                       weights = pweights[A==1])
    
    
    print(length(A))
    print(dim(Xfull))
    print(length(eta_binary))
    print(length(pweights))

    outreg0 = adalasso(x = Xfull[A==0,],
                       y = eta_binary[A==0],
                       family = "binomial",
                       lambda.min=lambda.min[2],
                       .return_model = TRUE,
                       weights = pweights[A==0])
    
    # Get the names of variables where the coefficients are non-zero
    OR1 = coef(outreg1,s=lambda.min[2])
    OR0 = coef(outreg0,s=lambda.min[2])
    OR.var = union(names(OR1[Matrix::which(OR1 != 0),])[-1],names(OR0[Matrix::which(OR0 != 0),])[-1])  # Removing the intercept (first element)
    
    Xfull1 = cbind(rep(1,length(A)),X)
    mu_1 = predict(outreg1, newx = as.matrix(Xfull1), s=lambda.min[2], type = "response") # A=1 # omitted s="lambda.min", 
    Xfull0 = cbind(rep(0,length(A)),X)
    mu_0 = predict(outreg0, newx = as.matrix(Xfull0), s=lambda.min[2], type = "response") # A=0 # s="lambda.min", 
    
    pwA1 = .pi_trim
    EY = pwA1*mu_1+(1-pwA1)*mu_0
    
    ## ATE Estimation ####
    Y_true_binary = coalesce(labels, eta_binary) # ALERT: only labels positions are useful, the others are just useless dummies
    ATE_prior_adj = mean((mu_1-mu_0)) #[!is.na(labels)]
    print(paste0("ATE_prior_adj is ",ATE_prior_adj))
    
    adj_term1=length(labels)/length(which(!is.na(labels)))*(A/.pi_trim)*(Y_true_binary-eta_1)-(1-A)/(1-.pi_trim)*(Y_true_binary-eta_0)
    mean_adj_term1=mean(adj_term1[!is.na(labels)])
    
    adj_term2=(A/.pi_trim)*(eta_1-mu_1)-(1-A)/(1-.pi_trim)*(eta_0-mu_0)  
    mean_adj_term2=mean(adj_term2)
    
    print(paste0("mean adj term 1 is ", mean_adj_term1, ", mean adj term 2 is ",mean_adj_term2))
    ATE = ATE_prior_adj+mean_adj_term1+mean_adj_term2
    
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
                , ATE_prior_adj=ATE_prior_adj
                , adj_term1=adj_term1
                , adj_term2=adj_term2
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

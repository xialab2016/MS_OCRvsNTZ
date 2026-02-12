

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

PS_func=function(Xi, Ti, Yi, .family, .outcome, .model, .nfolds=5, weights=NULL, load_model_dir=NULL, lambda.min=NA, add_transform_Xi=NULL){
  
  if(is.data.frame(Xi)) Xi = as.matrix(Xi) else if(!is.matrix(Xi)) stop("Xi not matrix or dataframe cannot continue")
  
  if(is.null(weights)) weights = rep(1, length(Ti))
  # treatment ALASSO (Cheng eqn 9)
  model.res = other_func(X = Xi, y = Ti, model = .model, family = .family, 
                         weights = weights, k = .nfolds, load_model_dir=NULL, lambda.min=lambda.min[1])
  
  PS.model = model.res$model.fit
  a = model.res$a
  PS.var = model.res$model.topk
  
  # outcome ALASSO (Cheng eqn 10) 
  
  if(!is.null(add_transform_Xi)){
    Xi <- cbind(Xi,add_transform_Xi)%>%as.matrix(.)
  }else{
    Xi <- Xi%>%as.matrix(.)
  }
  
  OR.coef = adalasso(x = cbind(Xi[!is.na(Yi),]
                               , Trt=Ti[!is.na(Yi)])
              , y = Yi[!is.na(Yi)]
              , family = "binomial"
              , lambda.min=lambda.min[2]
              , .return_model = T
              , weights = weights[!is.na(Yi)]
              , keep_vars = "Trt"
              )
  
  # Kernel estimator based on coefs from 9/10 above 
  
  OR = coef(OR.coef,s=lambda.min[2])
  OR.var = names(OR[Matrix::which(OR != 0),])[-1] # Removing the intercept (first element)
  
  
  OR.coef.noTrt = coef(OR.coef, s = lambda.min[2])[-which(rownames(coef(OR.coef, s = lambda.min[2]))=="Trt"),]
  b = cbind(rep(1,nrow(Xi)), Xi) %*% OR.coef.noTrt
  S = cbind(a, b)
  S_preproc = apply(S, 2, function(x) (x-mean(x))/ifelse(sd(x)==0, 1, sd(x)) )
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
  
  .output = list(.ate = mu_1 - mu_0)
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
                      , lambda.min = NA
){
  
  if(!is.null(add_transform_X)){
    X <- cbind(analytic_object$X,add_transform_X)%>%as.matrix(.)
  }else{
    X <- analytic_object$X%>%as.matrix(.)
  }
  
  A = analytic_object$A # already numeric
  Xfull = as.matrix(cbind(A,X))
  op_mat<-NULL
  combinations<-data.frame(Var1=rep("A",dim(X)[2]),Var2=colnames(X))
  interaction_pairs <- split(combinations, seq(nrow(combinations)))    
  add_transform_Xfull <- transform_var(Xfull,op_mat,interaction_pairs)
  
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
                    , lambda.min = lambda.min[1:2]
                    , add_transform_Xi = add_transform_Xfull
  )
  
  .pi = propens$PS 
  PS.var = propens$PS.var
  
  labels = analytic_object[[.outcome]]
  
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
  Xfull = as.matrix(cbind(A,X,add_transform_Xfull))
  
  if(SS == FALSE){ # only supervised learning
    
    ## OR
    outreg = adalasso(x = Xfull[!is.na(labels),],
                    y = labels[!is.na(labels)],
                    family = "binomial",
                    type.measure = "auc",
                    lambda.min=lambda.min[3],
                    .return_model = TRUE,
                    weights = pweights[!is.na(labels)],
                    keep_vars = "A")
    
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
    
    ## Calibration
    U_pi = A/.pi_trim + (1-A)/(1-.pi_trim)
    XSS = as.matrix(cbind(Xfull,analytic_object$W,U_pi))
    
    
    calireg = adalasso(x = as.matrix(XSS[!is.na(labels),])
                       , y = labels[!is.na(labels)]
                       , family = "binomial"
                       , type.measure = "auc"
                       , lambda.min=lambda.min[3]
                       , .return_model=T
                       , weights = pweights[!is.na(labels)]
                       , keep_vars = "A")
    
    OR.var = names(coef(calireg,s=lambda.min[3])[Matrix::which(coef(calireg,s=lambda.min[3]) != 0),])[-1]
    print("A"%in%OR.var)
    Xfull1 = cbind(rep(1,length(A)),X,add_transform_Xfull)
    XSS1 = cbind(Xfull1,analytic_object$W,U_pi)
    eta_1 = predict(calireg, newx = as.matrix(XSS1), s=lambda.min[3], type = "response") # A=1, s="lambda.min", 
    
    Xfull0 = cbind(rep(0,length(A)),X,add_transform_Xfull)
    XSS0 = cbind(Xfull0,analytic_object$W,U_pi)
    eta_0 = predict(calireg, newx = as.matrix(XSS0), s=lambda.min[3], type = "response") # A=0, s="lambda.min", 
    
    # Evaluate the accuracy and AUC based on the combined predictions
    eta_binary = predict(calireg, newx = as.matrix(XSS), s=lambda.min[3], type = "class") %>% c() %>% as.numeric(.)
    test_acc = sum(eta_binary[!is.na(labels)] == labels[!is.na(labels)]) / length(which(!is.na(labels)))
    test_auc = as.numeric(auc(roc(labels[!is.na(labels)], as.numeric(eta_binary)[!is.na(labels)])))
    
    Y_true_binary = coalesce(labels, eta_binary) # ALERT: only labels positions are useful, the others are just useless dummies
    
    .dips.output = ATE_DiPS(Ti = A
                            , Yi = Y_true_binary
                            , PS = .pi_trim
                            , weights = pweights)
    
    
    pwA1 = .pi_trim
    EY = pwA1*eta_1+(1-pwA1)*eta_0
    
    ATE = .dips.output$.ate 
    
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

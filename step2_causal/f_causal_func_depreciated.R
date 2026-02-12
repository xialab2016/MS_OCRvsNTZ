
############################## # 
# adalasso 
############################## #

# A simple adaptive lasso
adalasso = function(..., lambda.min, .return_model=F)
{
  ridgefit = glmnet::cv.glmnet(alpha = 0, ...)
  adawgt = 1/abs(coef(ridgefit, s = "lambda.min")[-1])
  if(missing(lambda.min))
  {
    adafit = glmnet::cv.glmnet(penalty.factor = adawgt, ...)
    lambda.min = adafit$lambda.min
  }else
  {
    adafit = glmnet(penalty.factor = adawgt, ...)
  }
  # print(length(adafit$lambda))
  if(.return_model){
    return(adafit)
  }else{
    return(drop(coef(adafit, s = lambda.min)))
  }
}


############################## #
# PS
############################## #

PS_func=function(Xi, Ti, Yi, .family, .outcome, .model, .nfolds=5, weights=NULL, load_model_dir=NULL){
  
  if(is.data.frame(Xi)) Xi = as.matrix(Xi) else if(!is.matrix(Xi)) stop("Xi not matrix or dataframe cannot continue")
  
  if(is.null(weights)) weights = rep(1, length(Ti))
  # treatment ALASSO (Cheng eqn 9)
  model.res = other_func(X = Xi, y = Ti, model = .model, family = .family, 
                             weights = weights, k = .nfolds, load_model_dir=NULL)
  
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
AIPW_robust_analytic = function(analytic_object # list of object: X,A,W
                                , .outcome # label
                                , pweights = NULL
                                , add_transform_X = NULL
                                , PS.model = "adalasso"
                                , load_model_dir = NULL
                                , trim = FALSE
                                , SS = FALSE # semi-supervised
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
  )
  
  .pi = propens$PS 
  PS.var = propens$PS.var
  
  labels = analytic_object[[.outcome]]
  
  if(trim == TRUE){ # applying Crump trimming
    
    .labeled.removed = sum((.pi<0.01 | .pi>0.99) & !is.na(labels) )
    .unlabeled.removed = sum((.pi<0.01 | .pi>0.99) & is.na(labels) )
    .keep = which(.pi>=0.01 & .pi<=0.99)
    print(.keep)
    
    if(length(.keep) >= 10){
      trimmed = T
      .pi=.pi[.keep]
      X = X[.keep,]
      labels = labels[.keep]
      analytic_object$A = analytic_object$A[.keep]
      analytic_object$W = analytic_object$W[.keep]
      analytic_object[[.outcome]] = analytic_object[[.outcome]][.keep]
      pweights = pweights[.keep]
      postDMT_imputed_score = postDMT_imputed_score[.keep,]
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
  
  ## OR
  A = analytic_object$A # already numeric
  if(SS == TRUE){
    X = cbind(X,analytic_object$W)
    Xfull = cbind(A,X)
  }else{
    Xfull = cbind(A,X)
  }
  
  # Define indices for A1 and A0
  whichA1 = which(analytic_object$A == 1)
  whichA0 = which(analytic_object$A == 0)
  
  # Subset the data for A1 and A0
  Xfull_A1 = as.matrix(Xfull[whichA1, ])
  Xfull_A0 = as.matrix(Xfull[whichA0, ])
  labels_A1 = labels[whichA1]
  labels_A0 = labels[whichA0]
  weights_A1 = pweights[whichA1]
  weights_A0 = pweights[whichA0]
  
  # Run the regression separately for A1 and A0
  # Regression for A1
  outreg_A1 = adalasso(x = Xfull_A1[!is.na(labels_A1),],
                       y = labels_A1[!is.na(labels_A1)],
                       family = "binomial",
                       type.measure = "auc",
                       nfolds = 5,
                       .return_model = TRUE,
                       weights = weights_A1[!is.na(labels_A1)])
  
  # Regression for A0
  outreg_A0 = adalasso(x = Xfull_A0[!is.na(labels_A0),],
                       y = labels_A0[!is.na(labels_A0)],
                       family = "binomial",
                       type.measure = "auc",
                       nfolds = 5,
                       .return_model = TRUE,
                       weights = weights_A0[!is.na(labels_A0)])
  
  # Predict for A1 and A0 separately and store the results directly
  S_binary = rep(NA, length(labels))
  S_binary[whichA1] = predict(outreg_A1, newx = Xfull_A1, s = "lambda.min", type = "class") %>% as.numeric(.)
  S_binary[whichA0] = predict(outreg_A0, newx = Xfull_A0, s = "lambda.min", type = "class") %>% as.numeric(.)
  
  # Evaluate the accuracy and AUC based on the combined predictions
  test_acc = sum(S_binary[!is.na(labels)] == labels[!is.na(labels)]) / length(which(!is.na(labels)))
  test_auc = as.numeric(auc(roc(labels[!is.na(labels)], S_binary[!is.na(labels)])))
  
  # Coalesce the final binary prediction
  Y_dag_binary = coalesce(labels, as.integer(S_binary))
  
  Xfull1 = cbind(rep(1,length(A)),X)
  mu_1 = predict(outreg_A1, newx = as.matrix(Xfull1), s="lambda.min", type = "response") # A=1
  Xfull0 = cbind(rep(0,length(A)),X)
  mu_0 = predict(outreg_A0, newx = as.matrix(Xfull0), s="lambda.min", type = "response") # A=0
    
  # Extract non-zero coefficients for A1 and A0
  OR_A1 = coef(outreg_A1)
  OR_A0 = coef(outreg_A0)
  
  # Get the names of variables where the coefficients are non-zero
  OR_A1.var = names(OR_A1[Matrix::which(OR_A1 != 0),])[-1]  # Removing the intercept (first element)
  OR_A0.var = names(OR_A0[Matrix::which(OR_A0 != 0),])[-1]  # Removing the intercept (first element)
  
  ## ATE Estimation ####
  
  individual_mean_diff_impute=mu_1-mu_0+(A/.pi_trim)*(S_binary-mu_1)-(1-A)/(1-.pi_trim)*(S_binary-mu_0)  
  individual_mean_diff_dag=mu_1-mu_0+(A/.pi_trim)*(Y_dag_binary-mu_1)-(1-A)/(1-.pi_trim)*(Y_dag_binary-mu_0)
  
  if(SS == TRUE){
      bias = mean((individual_mean_diff_dag-individual_mean_diff_impute)[!is.na(labels)])
      ATE = mean(individual_mean_diff_impute) + bias
      
      print(bias)
      print(ATE)
  
  }else{
      ATE = mean(individual_mean_diff_dag[!is.na(labels)])
      
      print(ATE)
  }
  
  
  pwA1 = .pi_trim
  EY = pwA1*mu_1+(1-pwA1)*mu_0

  return(list(ATE = ATE
                , Impute_Acc = test_acc
                , Impute_AUC = test_auc
                , Crump.Labeled.Removed = .labeled.removed
                , Crump.Unlabeled.Removed = .unlabeled.removed
                , Crump.Trimmed = trimmed
                , keep_untrim_index = .keep
                , OR_A1.var = OR_A1.var
                , OR_A0.var = OR_A0.var
                , PS.var = PS.var
                , PS.model = propens$PS.model
                , pwA1 = pwA1
                , EY = EY
                , A = analytic_object$A
                , Y = Y_dag_binary
       )
    )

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

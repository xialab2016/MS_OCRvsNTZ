############################## #
# double-index kernel smoothed pi 
############################## #

gaus4 = function(x) 0.5*(3-x^2)*dnorm(x)

DiPS_func=function(Xi, Ti, Yi, .family, .outcome, .model, .nfolds=5, weights=NULL, load_model_dir=NULL){
  
  if(is.data.frame(Xi)) Xi = as.matrix(Xi) else if(!is.matrix(Xi)) stop("Xi not matrix or dataframe cannot continue")
  
  if(is.null(weights)) weights = rep(1, length(Ti))
  # treatment ALASSO (Cheng eqn 9)
  model.res = other_Trt_func(X = Xi, y = Ti, model = .model, family = .family, 
                             weights = weights, k = .nfolds, load_model_dir=NULL)
  
  Trt.coef = model.res$model.fit
  a = model.res$a
  Trt.var = model.res$model.topk
  
  # outcome ALASSO (Cheng eqn 10) 
  OC.coef = adalasso(x = cbind(Xi[!is.na(Yi),]
                               , Trt=Ti[!is.na(Yi)]
  )
  , y = Yi[!is.na(Yi)]
  , family = .family
  , nfolds = .nfolds
  , .return_model = T
  , weights = weights[!is.na(Yi)])
  
  # Kernel estimator based on coefs from 9/10 above 
  OC.coef.noTrt = coef(OC.coef)[-which(rownames(coef(OC.coef))=="Trt"),]
  b = cbind(rep(1,nrow(Xi)), Xi) %*% OC.coef.noTrt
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
  
  return(list(PS.Kernel = np_preproc_pred
              , Trt_IntOnly = as.logical(sd(S[1,])==0)
              , Outcome_IntOnly = as.logical(sd(S[2,])==0)
              , Trt.var = Trt.var
  )
  )
  
}
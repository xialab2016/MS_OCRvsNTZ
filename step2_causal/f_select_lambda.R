

select_lambda_PS<-function(analytic_object,nfolds=5){
  model = adalasso(x = as.matrix(analytic_object$X)
           , y = as.factor(analytic_object$A)
           , family = "binomial"
           , type.measure = "auc"
           , nfolds=nfolds
           , .return_model = T)
  return(model$lambda.min)
}

select_lambda_OR<-function(analytic_object,nfolds=5){
  
  labels = as.factor(analytic_object$outcome)
  Xfull = as.matrix(cbind(analytic_object$A,analytic_object$X))
  
  model = adalasso(x = Xfull[!is.na(labels),],
                    y = labels[!is.na(labels)],
                    family = "binomial",
                    type.measure = "auc",
                    nfolds = nfolds,
                    .return_model = TRUE)
  return(model$lambda.min)
}

select_lambda_CR<-function(analytic_object,nfolds=5){
  
  labels = as.factor(analytic_object$outcome)
  Xfull = as.matrix(cbind(analytic_object$A,analytic_object$X))
  XSS = as.matrix(cbind(Xfull,analytic_object$W))
  
  model = adalasso(x = Xfull[!is.na(labels),],
                   y = labels[!is.na(labels)],
                   family = "binomial",
                   type.measure = "auc",
                   nfolds = nfolds,
                   .return_model = TRUE)
  return(model$lambda.min)
}

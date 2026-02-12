.libPaths("/home/feh370/R-4.3.1/library")
library(randomForest,xgboost)

other_func <- function(X, y, model, family, weights, k = NULL, load_model_dir = NULL, lambda.min=NA, save_model_dir=NULL){
  # dealing with either PS or OR model
  # type = "gaussian" or "binomial"
  # Note that k only works if model is not adalasso
  
  if(model == "adalasso" & family == "binomial"){
    if(!is.null(load_model_dir)){
      model.fit = readRDS(load_model_dir)
    }else if(!is.na(lambda.min)){
      model.fit = adalasso(x = X
                           , y = as.factor(y)
                           , family = family 
                           , type.measure = "auc"
                           #, nfolds=1
                           , .return_model = T
                           , weight = weights
                           , lambda.min = lambda.min)
    }else{
      model.fit = adalasso(x = X
                           , y = as.factor(y)
                           , family = family 
                           , type.measure = "auc"
                           , nfolds=k
                           , .return_model = T
                           , weight = weights)
    }
    if(!is.null(save_model_dir)){
      saveRDS(model.fit,file=save_model_dir)
    }
    a = predict(model.fit, newx = as.matrix(X), s = lambda.min, type = "response") %>% pmax(pmin(., 0.99), 0.01)
    if(!is.na(lambda.min)){
      model.coef = coef(model.fit, s = lambda.min)
    }else{
      model.coef = coef(model.fit, s = "lambda.min")
    }
    model.topk = names(model.coef[Matrix::which(model.coef!=0),])[-1] # delete intercept
    
  }else if(model == "lasso" & family == "binomial"){
    if(!is.null(load_model_dir)){
      model.fit = readRDS(load_model_dir)
    }else if(!is.na(lambda.min)){
      model.fit = lasso(x = X
                           , y = as.factor(y)
                           , family = family 
                           , type.measure = "auc"
                           #, nfolds=1
                           , .return_model = T
                           , weight = weights
                           , lambda.min = lambda.min)
    }else{
      model.fit = lasso(x = X
                           , y = as.factor(y)
                           , family = family 
                           , type.measure = "auc"
                           , nfolds=k
                           , .return_model = T
                           , weight = weights)
    }
    
    a = predict(model.fit, newx = as.matrix(X), s = lambda.min, type = "response") %>% pmax(pmin(., 0.99), 0.01)
    if(!is.na(lambda.min)){
      model.coef = coef(model.fit, s = lambda.min)
    }else{
      model.coef = coef(model.fit, s = "lambda.min")
    }
    model.topk = names(model.coef[Matrix::which(model.coef!=0),])[-1] # delete intercept
    
  }else if(model == "adalasso" & family == "gaussian"){
    
    if(length(load_model_dir) > 0){
      model.fit = readRDS(load_model_dir)
    }else{
      model.fit = adalasso(x = X
                           , y = y
                           , family = family 
                           , type.measure = "mse"
                           , nfolds=k
                           , .return_model = T
                           , weight = weights)
    }
    
    a = cbind(rep(1,nrow(X)), X) %*% coef(model.fit, s = "lambda.min")
    
    model.coef = coef(model.fit, s = "lambda.min")
    model.topk = names(model.coef[Matrix::which(model.coef!=0),])[-1]
    
  }else if(model == "rf" & family == "binomial"){
    
    if(length(load_model_dir) > 0){
      model.fit = readRDS(load_model_dir)
    }else{
      model.fit <- randomForest(x = X, y = as.factor(y), ntree = k, weights = weights)
    }
    
    a <- predict(model.fit, newdata = X, "prob")[,2]
    model.importance <- importance(model.fit)
    model.importance <- model.importance[order(-model.importance), ]  # Sort by importance
    model.topk <- head(names(model.importance), k)
    
  }else if(model == "xgb" & family == "binomial"){
    dtrain <- xgb.DMatrix(data = X, label = y, weight = weights)
    
    if(length(load_model_dir) > 0){
      model.fit = readRDS(load_model_dir)
    }else{
      model.fit <- xgboost(data = dtrain, nrounds = 100,objective = "binary:logistic")
    }
    
    a <- predict(model.fit, newdata = X, type = "prob")
    model.importance <- xgb.importance(model = model.fit)
    model.topk <- head(model.importance$Feature, k)
    
  }else if(model == "rf" & family == "gaussian"){
    
    if(length(load_model_dir) > 0){
      model.fit = readRDS(load_model_dir)
    }else{
      model.fit <- randomForest(x = X, y = y, ntree = k, weights = weights)
    }
    
    a <- predict(model.fit, newdata = X, "prob")[,2]
    model.importance <- importance(model.fit)
    model.importance <- model.importance[order(-model.importance), ]  # Sort by importance
    model.topk <- head(names(model.importance), k)
    
  }else if(model == "xgb" & family == "gaussian"){
    dtrain <- xgb.DMatrix(data = X, label = y, weight = weights)
    
    if(length(load_model_dir) > 0){
      model.fit = readRDS(load_model_dir)
    }else{
      model.fit <- xgboost(data = dtrain, nrounds = 100)
    }
    
    a <- predict(model.fit, newdata = X, type = "prob")
    model.importance <- xgb.importance(model = model.fit)
    model.topk <- head(model.importance$Feature, k)
    
  }
  
  return(list(model.fit = model.fit, a = a, model.topk = model.topk))
  
}
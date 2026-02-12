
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
    adafit = glmnet::glmnet(penalty.factor = adawgt, ...)
  }
  # print(length(adafit$lambda))
  if(.return_model){
    return(adafit)
  }else{
    return(drop(coef(adafit, s = lambda.min)))
  }
}
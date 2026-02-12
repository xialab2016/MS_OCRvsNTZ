############################## #
# ordinal model coefficients
############################## #

ordinalCoefs= function(...
                       , .link_fn="logit", .alpha=1, .nlambda=20, .nFolds=5
){
  
  # ordinalNet fitting 
  .oNet <- ordinalNet(#... # x,y sufficient
    # ,
    x
    , factor(y)
    , alpha = .alpha
    , nLambda = .nlambda
    , family = "cumulative"
    , link = .link_fn
    # , nFolds = .nFolds # needed for ordinalNetTune
  )
  
  # coefficient extraction 
  .oNet_beta = coef(.oNet
                    # , whichLambda = which.min(apply(.oNet$misclass, 1, mean))
  )
  
  return(.oNet_beta)
}
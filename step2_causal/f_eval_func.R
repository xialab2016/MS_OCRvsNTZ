.libPaths("/home/feh370/R-4.3.1/library")
if("pacman" %in% installed.packages()[,1]){
  library(pacman)
}else{
  install.packages("pacman")
  library(pacman)
}
pacman::p_load(here, PRROC, pROC)

eval_func <- function(pred_prob,true_y,criteria,value = c(0.5)){
  roc_object <- roc(true_y, pred_prob)
  result_ls <- list()
  result_ls$roc <- roc_object
  result_ls$table <- matrix(0,length(value),7)
  if(criteria == "cutoff"){
    for(i in seq_along(value)){
      thre <- value[i]
      result_ls$table[i,] <- c(unlist(
        coords(roc_object,thre, "threshold"
               , ret=c("specificity", "accuracy","sensitivity","ppv","npv"))),sum(as.numeric(pred_prob>=thre))/length(pred_prob),thre)
    }
    colnames(result_ls$table) <- c("specificity", "accuracy","sensitivity","ppv","npv","prevalence","threshold")
    return(result_ls)
  }else if(criteria == "specificity"){
    for(i in seq_along(value)){
      result_ls$table[i,1] <- value[i]
      sub_specificity <- roc_object$thresholds[roc_object$specificities > value[i]]
      min_diff <- which.min(sub_specificity - value[i])
      thre <- roc_object$thresholds[length(roc_object$thresholds) 
                                    - length(sub_specificity) + min_diff]
      result_ls$table[i,] <- c(unlist(
        coords(roc_object,thre, "threshold"
               , ret=c("specificity", "accuracy","sensitivity","ppv","npv"))),sum(as.numeric(pred_prob>=thre))/length(pred_prob),thre)
    }
    colnames(result_ls$table) <- c("specificity", "accuracy","sensitivity","ppv","npv","prevalence","threshold")
    return(result_ls)
  }
}
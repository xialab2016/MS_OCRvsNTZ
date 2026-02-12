
transform_var <- function(df,op_mat,interaction_pairs){
  # x : df
  # op_mat: 2D matrix [var_name, ops]
  # options for op_mat:
  #     rcs, poly, interaction
  #     IF op_mat == "rcs", other = "number of knots"
  #     IF op_mat == "poly", other = "order of polynomial"
  #     IF op_mat == "interaction", other = "interaction variable name"
  # be non-empty
  df_add <- df[,1]
  if(length(op_mat)!=0){
    for(j in which(op_mat$ops == "rcs")){
      var = op_mat$var[j]
      num_knots = as.numeric(op_mat$num_knot[j])
      df_new <- rcspline.eval(df[,var],nk=num_knots)
      df_new <- as.data.frame(unclass(as.matrix(df_new)))
      col_name <- c()
      for(i in 1:dim(df_new)[2]){
        col_name <- c(col_name,paste0(var,"_rcs_",i))
      }
      colnames(df_new) <- col_name
      df_add <- cbind(df_add,df_new)
    }
    df <- cbind(df,df_add)
    for(j in which(op_mat$ops == "poly")){
      var = op_mat$var[j]
      num_knots = as.numeric(op_mat$num_knot[j])
      df_new <- poly(df[,var],num_knots)
      df_new <- as.data.frame(unclass(as.matrix(df_new)))
      col_name <- c()
      for(i in 1:dim(df_new)[2]){
        col_name <- c(col_name,paste0(var,"_poly_",i))
      }
      colnames(df_new) <- col_name
      df_add <- data.frame(df_add,df_new)
    }
  }
  
  if(length(interaction_pairs)>0){
    for(pair in interaction_pairs){
      df_new <- df[,as.character(pair$Var1)] * df[,as.character(pair$Var2)]
      df_add <- cbind(df_add,df_new)
      colnames(df_add)[dim(df_add)[2]] <- paste(pair$Var1,pair$Var2,sep="_times_")
    }
  }
  
  return(df_add[,-1])
}
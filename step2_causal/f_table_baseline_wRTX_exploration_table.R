
.libPaths("/home/feh370/R-4.3.1/library")
# Library Loading ####
# including installation if not installed 
if("pacman" %in% installed.packages()[,1]){
  library(pacman)
}else{
  install.packages("pacman")
  library(pacman)
}

pacman::p_load(sparsegl, ggplot2, weights, Ecume
               , lubridate
               , stringr
               , here)


source(here("Code", "step2_causal", "util", "utility.R"))
source(here("Code", "step2_causal", "util", "table_cell.R"))

table_baseline <- function(input_data, dict_cohort, A = NULL, Y = NULL, pwA12 = NULL, pwA0 = NULL, EY = NULL, version = "v1", tab_dir = "Results", table_choice = "unbal_A") {
  
  # transform back those baselines taken log(.)
  if("relative_calendar_yrs"%in%colnames(input_data)){
    input_data$relative_calendar_yrs = exp(input_data$relative_calendar_yrs)-1
  }
  input_data$Age_at_DMT_Initiation = exp(input_data$Age_at_DMT_Initiation)
  input_data$Disease_Duration = exp(input_data$Disease_Duration)-1
  
  rtx_indx <- input_data$rtx_indx
  
  if (table_choice == "unbal_A" && !is.null(A)) {
    
    tab_A_Balance <- data.frame(
      Var = dict_cohort$code,
      Description = dict_cohort$desc,
      Crude_A1 = 0, 
      Crude_A0 = 0, 
      Crude_population = 0,
      Crude_B0 = 0,
      Crude_B1 = 0,
      Crude_A0B0=0,
      Crude_Balance_A0A1 = 0,
      Crude_Balance_A0B0 = 0,
      Crude_Balance_A0B1 = 0,
      Crude_Balance_B0B1 = 0,
      Crude_Balance_A0B0_B1 = 0
    )
    A <- as.numeric(A)
    A0 <- A == 0
    A1 <- A == 1
    print(paste0("number of patients receiving NTZ: ",sum(A0))) ; print(paste0("number of patients receiving OTHER: ",sum(A1)))
    B0 <- rtx_indx == 0 & A1 == 1
    B1 <- rtx_indx == 1 & A1 == 1
    print(paste0("number of patients receiving RTX: ",sum(B0))) ; print(paste0("number of patients receiving OCR: ",sum(B1)))
    A0B0 <- A[which(B1 == 0)]
    print(head(A0B0))
    A0B1 <- A[which(B0 == 0)]
    print(head(A0B1))
    B0B1 <- B1[which(A0 == 0)]
    print(B0B1)
    A0B0_B1 <- rep(0,length(A))
    A0B0_B1[which(B1 == 1)] <- 1 
    print(sum(A0B0_B1))

    for (i in 1:nrow(dict_cohort)) {
      ivar <- dict_cohort$code[i]
      var_vec <- c(unlist(input_data[, ivar]))
      
      if (all(var_vec %in% 0:1)) {
        tab_A_Balance$Crude_A1[i] <- cnt.rate(var_vec[A1])
        tab_A_Balance$Crude_A0[i] <- cnt.rate(var_vec[A0])
        tab_A_Balance$Crude_population[i] <- cnt.rate(var_vec)
        tab_A_Balance$Crude_B0[i] <- cnt.rate(var_vec[B0])
        tab_A_Balance$Crude_B1[i] <- cnt.rate(var_vec[B1])
        tab_A_Balance$Crude_A0B0[i] <- cnt.rate(var_vec[which(A0B0_B1 != 1)])
        tab_A_Balance$Crude_Balance_A0A1[i] <- wtd.chi.sq(A, var_vec)["p.value"]
        tab_A_Balance$Crude_Balance_A0B0[i] <- wtd.chi.sq(A0B0, var_vec[which(B1 == 0)])["p.value"]
        tab_A_Balance$Crude_Balance_A0B1[i] <- wtd.chi.sq(A0B1, var_vec[which(B0 == 0)])["p.value"]
        tab_A_Balance$Crude_Balance_B0B1[i] <- wtd.chi.sq(B0B1, var_vec[which(A0 == 0)])["p.value"]
        tab_A_Balance$Crude_Balance_A0B0_B1[i] <- wtd.chi.sq(A0B0_B1, var_vec)["p.value"]
      } else {
        tab_A_Balance$Crude_A1[i] <- mean.sd(var_vec[A1], digits = 2)
        tab_A_Balance$Crude_A0[i] <- mean.sd(var_vec[A0], digits = 2)
        tab_A_Balance$Crude_population[i] <- mean.sd(var_vec, digits = 2)
        tab_A_Balance$Crude_B0[i] <- mean.sd(var_vec[B0], digits = 2)
        tab_A_Balance$Crude_B1[i] <- mean.sd(var_vec[B1], digits = 2)
        tab_A_Balance$Crude_A0B0[i] <- mean.sd(var_vec[which(A0B0_B1 != 1)], digits = 2)
        tab_A_Balance$Crude_Balance_A0A1[i] <- ks_test(var_vec[A1], var_vec[A0])[["p.value"]]
        tab_A_Balance$Crude_Balance_A0B0[i] <- ks_test(var_vec[A0], var_vec[B0])[["p.value"]]
        tab_A_Balance$Crude_Balance_A0B1[i] <- ks_test(var_vec[A0], var_vec[B1])[["p.value"]]
        tab_A_Balance$Crude_Balance_B0B1[i] <- ks_test(var_vec[B0], var_vec[B1])[["p.value"]]
        tab_A_Balance$Crude_Balance_A0B0_B1[i] <- ks_test(var_vec[which(A0B0_B1 != 1)], var_vec[A0B0_B1])[["p.value"]]
      }
    }
    
    #tab_A_Balance$Crude_Balance_A0A1 <- pval(tab_A_Balance$Crude_Balance_A0A1)
    
    write.csv(tab_A_Balance, file = here(tab_dir, paste0("Unadjusted_Baseline_A_Balance_", version, ".csv")), row.names = FALSE)
    cat("Table for Crude_A0, Crude_A1, and Crude_Balance generated.\n")
    
  } else if (table_choice == "unbal_Y" && !is.null(Y)) {
    # Create table for Crude_Y0, Crude_Y1, and Crude_Effect
    tab_Y_Effect <- data.frame(
      Var = dict_cohort$code,
      Description = dict_cohort$desc,
      Crude_Y1 = 0, 
      Crude_Y0 = 0, 
      Crude_Effect = 0
    )
    Y0 <- Y == 0
    Y1 <- Y == 1

    for (i in 1:nrow(dict_cohort)) {
      ivar <- dict_cohort$code[i]
      var_vec <- c(unlist(input_data[, ivar]))
      
      if (all(var_vec %in% 0:1)) {
        tab_Y_Effect$Crude_Y1[i] <- cnt.rate(var_vec[Y1])
        tab_Y_Effect$Crude_Y0[i] <- cnt.rate(var_vec[Y0])
        tab_Y_Effect$Crude_Effect[i] <- wtd.chi.sq(Y, var_vec)["p.value"]
      } else {
        tab_Y_Effect$Crude_Y1[i] <- mean.sd(var_vec[Y1], digits = 2)
        tab_Y_Effect$Crude_Y0[i] <- mean.sd(var_vec[Y0], digits = 2)
        tab_Y_Effect$Crude_Effect[i] <- ks_test(var_vec[Y1], var_vec[Y0])[["p.value"]]
      }
    }
    
    tab_Y_Effect$Crude_Effect <- pval(tab_Y_Effect$Crude_Effect)
    
    write.csv(tab_Y_Effect, file = here(tab_dir, paste0("Unadjusted_Baseline_Y_Effect_", version, ".csv")), row.names = FALSE)
    cat("Table for Crude_Y0, Crude_Y1, and Crude_Effect generated.\n")
    
  } else if (table_choice == "bal_A" && !is.null(A) && !is.null(pwA12)) {
    tab_A_Balance <- data.frame(
      Var = dict_cohort$code,
      Description = dict_cohort$desc,
      IPW_A1 = 0, 
      IPW_A0 = 0, 
      IPW_B0 = 0,
      IPW_B1 = 0,
      IPW_Balance_A0A1 = 0,
      IPW_Balance_A0B0 = 0,
      IPW_Balance_A0B1 = 0,
      IPW_Balance_B0B1 = 0
    )
    A <- as.numeric(A)
    A0 <- A == 0
    A1 <- A == 1
    B0 <- rtx_indx == 0 & A1 == 1
    B1 <- rtx_indx == 1 & A1 == 1
    A0B0 <- A[which(B1 == 0)]
    A0B1 <- A[which(B0 == 0)]
    B0B1 <- B1[which(A0 == 0)]
    
    print("table details")
    print(pwA12)
    print(pwA0)
    ipwA <- A1 / pwA12 + A0 / pwA0
    ipwA <- ipwA / mean(ipwA)
    ipwA1 <- 1 / pwA12[A1]
    ipwA1 <- ipwA1 / mean(ipwA1)
    ipwA0 <- 1 / pwA0[A0]
    ipwA0 <- ipwA0 / mean(ipwA0)
    
    ipwA0B0 <- (A1 / pwA12 + A0 / pwA0)[which(B1 == 0)] ; ipwA0B0 <- ipwA0B0 / mean(ipwA0B0)
    ipwA0B1 <- (A1 / pwA12 + A0 / pwA0)[which(B0 == 0)] ; ipwA0B1 <- ipwA0B1 / mean(ipwA0B1)
    ipwB0B1 <- (A1 / pwA12 + A0 / pwA0)[which(A0 == 0)] ; ipwB0B1 <- ipwB0B1 / mean(ipwB0B1)
    
    ipwB0 <- 1 / pwA12[B0]
    ipwB0 <- ipwB0 / mean(ipwB0)
    
    ipwB1 <- 1 / pwA12[B1]
    ipwB1 <- ipwB1 / mean(ipwB1)

    for (i in 1:nrow(dict_cohort)) {
      ivar <- dict_cohort$code[i]
      var_vec <- c(unlist(input_data[, ivar]))
      
      if (all(var_vec %in% 0:1)) {

        tab_A_Balance$IPW_A1[i] <- wgt.cnt.rate(var_vec[A1], ipwA1)
        tab_A_Balance$IPW_A0[i] <- wgt.cnt.rate(var_vec[A0], ipwA0)
        
        tab_A_Balance$IPW_B0[i] <- wgt.cnt.rate(var_vec[B0], ipwB0)
        tab_A_Balance$IPW_B1[i] <- wgt.cnt.rate(var_vec[B1], ipwB1)
        
        tab_A_Balance$IPW_Balance_A0A1[i] <- wtd.chi.sq(A, var_vec, weight = ipwA)["p.value"]
        tab_A_Balance$IPW_Balance_A0B0[i] <- wtd.chi.sq(A0B0, var_vec[which(B1 == 0)], weight = ipwA0B0)["p.value"]
        tab_A_Balance$IPW_Balance_A0B1[i] <- wtd.chi.sq(A0B1, var_vec[which(B0 == 0)], weight = ipwA0B1)["p.value"]
        tab_A_Balance$IPW_Balance_B0B1[i] <- wtd.chi.sq(B0B1, var_vec[which(A0 == 0)], weight = ipwB0B1)["p.value"]
        
      } else {
        tab_A_Balance$IPW_A1[i] <- wgt.mean.sd(var_vec[A1], ipwA1, digits = 2)
        tab_A_Balance$IPW_A0[i] <- wgt.mean.sd(var_vec[A0], ipwA0, digits = 2)
        
        tab_A_Balance$IPW_B0[i] <- wgt.mean.sd(var_vec[B0], ipwB0, digits = 2)
        tab_A_Balance$IPW_B1[i] <- wgt.mean.sd(var_vec[B1], ipwB1, digits = 2)
        
        tab_A_Balance$IPW_Balance_A0A1[i] <- ks_test(var_vec[A1], var_vec[A0], w_x = ipwA1, w_y = ipwA0)[["p.value"]]
        tab_A_Balance$IPW_Balance_A0B0[i] <- ks_test(var_vec[A0], var_vec[B0], w_x = ipwA0, w_y = ipwB0)[["p.value"]]
        tab_A_Balance$IPW_Balance_A0B1[i] <- ks_test(var_vec[A0], var_vec[B1], w_x = ipwA0, w_y = ipwB1)[["p.value"]]
        tab_A_Balance$IPW_Balance_B0B1[i] <- ks_test(var_vec[B0], var_vec[B1], w_x = ipwB0, w_y = ipwB1)[["p.value"]]
      }
    }
    
    #tab_A_Balance$IPW_Balance <- pval(tab_A_Balance$IPW_Balance)
    
    write.csv(tab_A_Balance, file = here(tab_dir, paste0("IPW_adjusted_Baseline_A_Balance_", version, ".csv")), row.names = FALSE)
    cat("Table for IPW_A0, IPW_A1, and IPW_Balance generated.\n")
    
  } else if (table_choice == "bal_Y" && !is.null(Y) && !is.null(EY)) {
    
    tab_Y_Effect <- data.frame(
      Var = dict_cohort$code,
      Description = dict_cohort$desc,
      IPW_Y1 = 0, 
      IPW_Y0 = 0, 
      IPW_Effect = 0
    )
    Y0 <- Y == 0
    Y1 <- Y == 1
    
    ipwY <- Y1 / EY + Y0 / (1 - EY)
    ipwY <- ipwY / mean(ipwY)
    ipwY1 <- 1 / EY[Y1]
    ipwY1 <- ipwY1 / mean(ipwY1)
    ipwY0 <- 1 / (1 - EY[Y0])
    ipwY0 <- ipwY0 / mean(ipwY0)
    
    for (i in 1:nrow(dict_cohort)) {
      ivar <- dict_cohort$code[i]
      var_vec <- c(unlist(input_data[, ivar]))
      
      if (all(var_vec %in% 0:1)) {
        tab_Y_Effect$IPW_Y1[i] <- wgt.cnt.rate(var_vec[Y1], ipwY1)
        tab_Y_Effect$IPW_Y0[i] <- wgt.cnt.rate(var_vec[Y0], ipwY0)
        tab_Y_Effect$IPW_Effect[i] <- wtd.chi.sq(Y, var_vec, weight = ipwY)["p.value"]
      } else {
        tab_Y_Effect$IPW_Y1[i] <- wgt.mean.sd(var_vec[Y1], ipwY1, digits = 2)
        tab_Y_Effect$IPW_Y0[i] <- wgt.mean.sd(var_vec[Y0], ipwY0, digits = 2)
        tab_Y_Effect$IPW_Effect[i] <- ks_test(var_vec[Y1], var_vec[Y0], w_x = ipwY1, w_y = ipwY0)[["p.value"]]
      }
    }
    
    tab_Y_Effect$IPW_Effect <- pval(tab_Y_Effect$IPW_Effect)
    
    write.csv(tab_Y_Effect, file = here(tab_dir, paste0("IPW_adjusted_Baseline_Y_Effect_", version, ".csv")), row.names = FALSE)
    cat("Table for IPW_Y0, IPW_Y1, and IPW_Effect generated.\n")
    
  }else if (table_choice == "ehr_registry" && !is.null(A)) {
    
    tab_A_Balance <- data.frame(
      Var = dict_cohort$code,
      Description = dict_cohort$desc,
      Crude_A1 = 0, 
      Crude_A0 = 0, 
      Crude_Balance = 0
    )
    A <- as.numeric(A)
    A0 <- A == 0
    A1 <- A == 1
    
    for (i in 1:nrow(dict_cohort)) {
      ivar <- dict_cohort$code[i]
      var_vec <- c(unlist(input_data[, ivar]))
      
      if (all(var_vec %in% 0:1)) {
        tab_A_Balance$Crude_A1[i] <- cnt.rate.onlypercentage(var_vec[A1])
        tab_A_Balance$Crude_A0[i] <- cnt.rate.onlypercentage(var_vec)
        tab_A_Balance$Crude_Balance[i] <- NA
      } else {
        tab_A_Balance$Crude_A1[i] <- mean.sd(var_vec[A1], digits = 2)
        tab_A_Balance$Crude_A0[i] <- mean.sd(var_vec, digits = 2)
        tab_A_Balance$Crude_Balance[i] <- NA
      }
    }
    
    tab_A_Balance$Crude_Balance <- pval(tab_A_Balance$Crude_Balance)
    
    additional_row <- data.frame(Var="N", Description = 'N',Crude_A1 = length(var_vec[A1]),Crude_A0 = length(var_vec),
                                 Crude_Balance = 1)
    
    tab_A_Balance <- rbind(additional_row,tab_A_Balance)
    
    write.csv(tab_A_Balance, file = here(tab_dir, paste0("EHR_Baseline_A_Balance_", version, ".csv")), row.names = FALSE)
    cat("Table for Crude_A0, Crude_A1, and Crude_Balance generated.\n")
    
  } else {
    cat("Invalid input: select unbal_A, unbal_Y, bal_A, bal_Y")
  }
  
}


.libPaths("/home/feh370/R-4.3.1/library")
# Load necessary libraries for plotting
library(ggplot2)
library(tools)

# Define the function
create_ate_dataframe_and_plot <- function(folder_path, rename_settings = NULL) {
  
  # Get all RData files in the folder
  files <- list.files(path = folder_path, pattern = "\\.RData$", full.names = TRUE)
  
  # Initialize lists to store results
  settings <- c()
  mean_ate <- c()
  bootstrap_sd <- c()
  
  # Iterate through each file
  for (file in files) {
    # Load the RData file
    load(file)
    
    # Extract the setting name from the file name (without path and extension)
    setting_name <- file_path_sans_ext(basename(file))
    
    # If rename_settings is provided, use the new names, otherwise keep the original setting name
    if (!is.null(rename_settings) && setting_name %in% names(rename_settings)) {
      setting_name <- rename_settings[[setting_name]]
    }
    
    # Extract the mean ATE and bootstrap SD
    mean_ate_val <- ATE_object$ATE
    bootstrap_sd_val <- sd(ATE_boot)
    
    # Append to the lists
    settings <- c(settings, setting_name)
    mean_ate <- c(mean_ate, mean_ate_val)
    bootstrap_sd <- c(bootstrap_sd, bootstrap_sd_val)
  }
  
  # Create the dataframe
  df_ate <- data.frame(
    setting = settings,
    mean_ate = mean_ate,
    bootstrap_sd = bootstrap_sd
  )
  
  # Calculate 95% confidence intervals using bootstrap standard deviation
  df_ate$ci_upper <- df_ate$mean_ate + 1.96 * df_ate$bootstrap_sd
  df_ate$ci_lower <- df_ate$mean_ate - 1.96 * df_ate$bootstrap_sd
  
  # Create a new pair group variable to pair imputed with non-imputed settings
  df_ate$pair_group <- ifelse(grepl("imputation", df_ate$setting), 
                              gsub(" with imputation", "", df_ate$setting), 
                              df_ate$setting)
  
  # Add another grouping to differentiate imputed vs non-imputed
  df_ate$group <- ifelse(grepl("imputation", df_ate$setting), "Imputation", "No Imputation")
  
  # Print the dataframe
  print(df_ate)
  
  # Create the plot
  plot <- ggplot(df_ate, aes(x = as.factor(pair_group), y = mean_ate, fill = group)) +
    geom_bar(stat = "identity", color = "black", position = position_dodge(width = 0.8)) +  # Grouped bar plot
    geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0.2, color = "red", position = position_dodge(0.8)) +  # Error bars with 95% CI
    xlab("Setting") +  # Label for x-axis
    ylab("Average Treatment Effect (ATE)") +  # Label for y-axis
    ggtitle("Bar Plot of ATE with 95% Confidence Intervals (Bootstrap SD)") +  # Plot title
    theme_bw() +  # Black and white theme for a clean look
    scale_fill_manual(values = c("skyblue", "lightgreen")) +  # Custom fill colors for groups
    
    # Annotate with BCD at the bottom of the graph
    annotate("text", x = length(unique(df_ate$pair_group)) / 3, y = min(df_ate$ci_lower) * 0.9, 
             label = "BCD Better", size = 6, fontface = "bold", color = "darkgreen") +
    
    # Annotate with NTZ at the top of the graph
    annotate("text", x = length(unique(df_ate$pair_group)) / 3, y = max(df_ate$ci_upper) * 1.1, 
             label = "NTZ Better", size = 6, fontface = "bold", color = "darkblue")
  
  # Print the plot
  print(plot)
  
  # Return the dataframe and plot (optional)
  return(list(df_ate = df_ate, plot = plot))
}

# Example of renaming settings
rename_settings <- list(
  "causal_cohort_subtype_2011_2020_2yr_ATE_SS0" = "Subtype (2 Year)",
  "causal_cohort_subtype_2011_2020_2yr_ATE_SS1" = "Subtype with imputation (2 Year)",
  "causal_cohort_subtype_2011_2020_noRTX_2yr_ATE_SS0" = "Subtype No RTX (2 Year)",
  "causal_cohort_subtype_2011_2020_noRTX_2yr_ATE_SS1" = "Subtype with imputation No RTX (2 Year)"
)

# Call the function with the folder path and renaming
# Example: create_ate_dataframe_and_plot("/path_to_your_folder", rename_settings)

create_ate_dataframe_and_plot("/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Results/BCD_NTZ_0916/ATE", rename_settings)
# Define a helper function to calculate the mode, ensuring a consistent character output
calculate_mode <- function(x) {
  x <- x[!is.na(x)]  # Remove NA values
  if (length(x) == 0) return(NA_character_)  # Return NA as character if no values remain
  
  freq_table <- table(x)  # Create a frequency table
  max_freq <- max(freq_table)  # Find the maximum frequency
  mode_candidates <- names(freq_table[freq_table == max_freq])  # Get values with max frequency
  
  # If there's more than one mode, return the last (most recent) occurrence in the original vector
  if (length(mode_candidates) > 1) {
    mode_candidates <- tail(x[x %in% mode_candidates], 1)
  }
  
  return(as.character(mode_candidates))  # Ensure consistent character output
}
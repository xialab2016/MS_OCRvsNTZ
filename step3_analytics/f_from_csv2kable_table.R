.libPaths("/home/feh370/R-4.3.1/library")
library(kableExtra)
library(webshot)
library(readr)  # For reading the CSV

# Function to format the table and save it as PNG
create_kable_table <- function(csv_file_path, output_png_path, group1, group2) {
  # Read the generated CSV file
  df <- read_csv(csv_file_path)%>%select(-Var)
  
  # Create the kable table
  table_html <- df %>%
    kable("html", col.names = c("Description", group1, group2, "P-val"),
          escape = FALSE, align = "lccc", booktabs = TRUE) %>%
    kable_styling(full_width = FALSE, position = "center", bootstrap_options = c("striped", "hover", "condensed")) %>%
    # add_header_above(c(" " = 2, "Statistics" = 3)) %>%  # Group the last three columns
    row_spec(0, bold = TRUE, background = "#D3D3D3") %>%  # Make the header row bold with background color
    column_spec(1, bold = TRUE) %>%  # Make the first column bold
    collapse_rows(columns = 1, valign = "top")  # Collapse similar rows
  
  # Save the table as HTML first
  save_kable(table_html, paste0(output_png_path,".html"))
  
  # Convert the HTML table to PNG using webshot and PhantomJS
  webshot(paste0(output_png_path,".html"), paste0(output_png_path,".png"), zoom = 2)  # Adjust zoom for higher DPI
}

# # Call the function with the CSV file and desired output path for PNG
# create_kable_table(csv_file_path = "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Code/step3_analytics/Unadjusted_Baseline_A_Balance_demo_sub_2006_2020.csv", output_png_path = "/n/data1/hsph/biostat/celehs/lab/feh370/other/MGB/MS/05Causal_EDSS/Code/step3_analytics/Unadjusted_Baseline_A_Balance_demo_sub_2006_2020.png")

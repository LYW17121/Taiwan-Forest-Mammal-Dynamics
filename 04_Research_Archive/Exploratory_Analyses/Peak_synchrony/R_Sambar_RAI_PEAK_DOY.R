# 這段code是我要把資料從(年-月)格式轉換成DOY，以方便跑IRG Package

library(tidyverse)
library(lubridate)

# Read the CSV file
Sambar_RAI_Peak <- read_csv("R_IRG/Sambar_CTs_test/RAI/Sambar_RAI_Peak.csv")

# Function to convert "YYYY-M" to DOY
convert_to_doy <- function(date_str) {
  if (is.na(date_str) || date_str == "#N/A") {
    return(NA)
  }
  date <- ymd(paste0(date_str, "-15"))  # Assume the middle of the month (15th)
  return(yday(date))
}

# Apply the function to all year columns
year_cols <- names(Sambar_RAI_Peak)[7:ncol(Sambar_RAI_Peak)]
Sambar_RAI_Peak_DOY <- Sambar_RAI_Peak

for (col in year_cols) {
  Sambar_RAI_Peak_DOY[[col]] <- sapply(Sambar_RAI_Peak[[col]], convert_to_doy)
}

# Save the modified dataset
write_csv(Sambar_RAI_Peak_DOY, "R_IRG/Sambar_CTs_test/RAI/Sambar_RAI_Peak_DOY.csv")

# Print a preview
print(head(Sambar_RAI_Peak_DOY))

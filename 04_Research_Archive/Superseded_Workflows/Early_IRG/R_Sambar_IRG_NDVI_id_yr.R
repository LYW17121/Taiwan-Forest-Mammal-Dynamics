# Install 
install.packages(c("irg", "data.table", "ggplot2", "tidyverse"))
library(tidyverse)
library(data.table)
library(ggplot2)
library(irg)

# Load package data
ndvi <- fread("R_IRG/Sambar_CTs_test/Sambar_IRG_MOD13Q1.csv")
#ndvi <- fread(system.file("extdata", "sampled-ndvi-MODIS-MOD13Q1.csv", package = "irg"))

# Filter and scale NDVI
filter_ndvi(ndvi)
scale_ndvi(ndvi)
scale_doy(ndvi)

# Guess starting parameters
model_start(ndvi, id = 'id', year = 'yr')

# Double logistic model parameters given starting parameters for nls
mods <- model_params(
  ndvi,
  returns = 'models',
  id = 'id', year = 'yr',
  xmidS = 'xmidS_start', xmidA = 'xmidA_start',
  scalS = 0.05,
  scalA = 0.01
)

# Fit double log to NDVI
fit <- model_ndvi(mods, observed = FALSE)

# Calculate IRG for each day of the year
calc_irg(fit)

# Plot IRG and NDVI for 1 year at 1 point
cols <- c('IRG' = '#14c62f', 'NDVI' = '#47694d')

random_yr <- sample(fit$yr, 1)
random_id <- sample(fit$id, 1)

ggplot(fit[yr == random_yr & id == random_id], aes(x = t)) +
  geom_line(aes(y = irg, color = 'IRG')) +
  geom_line(aes(y = fitted, color = 'NDVI')) +
  geom_point(aes(y = scaled), data = ndvi[yr == random_yr & id == random_id]) + 
  scale_color_manual(values = cols) +
  labs(y = '', color = '')

# 設定要分析的樣區 ID 和年份
selected_id <- "CY-LTMM-015"  # 依據欄位 'id'
selected_year <- 2019  # 你想要觀察的年份 (可更改)

# 篩選指定 ID 和年份的數據
filtered_fit <- fit[id == selected_id & yr == selected_year]
filtered_ndvi <- ndvi[id == selected_id & yr == selected_year]

# 確保 DOY 數據對應
filtered_fit <- merge(filtered_fit, filtered_ndvi[, .(id, yr, DayOfYear, t, scaled)], 
                      by = c("id", "yr", "t"), all.x = TRUE)

# 定義顏色
cols <- c('IRG' = '#14c62f', 'NDVI' = '#47694d')

# 🔹 繪製 IRG（綠色曲線）、NDVI（深綠曲線）、NDVI 點（散點）
ggplot(filtered_fit, aes(x = DayOfYear)) +
  geom_line(aes(y = irg, color = 'IRG'), size = 1) +  # IRG 曲線
  geom_line(aes(y = fitted, color = 'NDVI'), size = 1) +  # NDVI 曲線
  geom_point(aes(y = scaled), data = filtered_ndvi, color = "#47694d", alpha = 0.6) +  # NDVI 散點
  scale_color_manual(values = cols) +
  labs(title = paste("IRG & NDVI（Area", selected_id, "Year", selected_year, "）"), 
       x = "Day of Year", y = "Value", color = "Legend") +
  theme_minimal()



















# 設定要分析的樣區 ID
#selected_id <- "CY-LTMM-015"  # 依據欄位'id'
#line_width <- 1 
#filtered_fit <- fit[id == selected_id]
#filtered_fit <- merge(filtered_fit, ndvi[, .(id, yr, DayOfYear, t)], by = c("id", "yr", "t"), all.x = TRUE)

# 🔹 NDVI（red）
#ggplot(filtered_fit, aes(x = DayOfYear, y = fitted, group = yr, color = yr)) +
#  geom_line(size = line_width) +
#  scale_color_gradientn(colors = c("#67000d", "#d7301f", "#fc9272", "#fee0d2")) +
#  labs(title = paste("NDVI（Area", selected_id, "）"), 
#       x = "Day of Year", y = "NDVI", color = "Year") +
#  theme_minimal()


# 🔹 IRG（green）
#ggplot(filtered_fit, aes(x = DayOfYear, y = irg, group = yr, color = yr)) +
#  geom_line(size = line_width) +
#  scale_color_gradientn(colors = c("#08306b", "#4292c6", "#fdae61", "#d73027")) +
#  #scale_color_gradientn(colors = c("#00441b", "#238b45", "#66c2a4", "#c7e9c0")) +
#  labs(title = paste("IRG（Area", selected_id, "）"), 
#       x = "Day of Year", y = "IRG", color = "Year") +
#  theme_minimal()



#peak analysis
#install.packages('pracma')
#library(pracma)  # peak detection
#selected_id <- "4"
#filtered_fit <- fit[id == selected_id]
#filtered_fit <- merge(filtered_fit, ndvi[, .(id, yr, DayOfYear, t)], by = c("id", "yr", "t"), all.x = TRUE)
#ggplot(filtered_fit, aes(x = DayOfYear, y = irg, group = yr, color = factor(yr))) +
#  geom_line() +
#  labs(title = paste("IRG 趨勢（樣區", selected_id, "）"), x = "Day of Year", y = "IRG") +
#  theme_minimal()
#peak_data <- list()

#for (year in unique(filtered_fit$yr)) {
#  year_data <- filtered_fit[yr == year]
#  peaks <- findpeaks(year_data$irg, nups = 1, ndowns = 1, 
#                     minpeakdistance = 3,  
#                     minpeakheight = quantile(year_data$irg, 0.75)) 
  
#  if (!is.null(peaks) && nrow(peaks) > 1) {
#    peak_days <- year_data$DayOfYear[peaks[, 2]] 
#    if (length(peak_days) > 1) {
#      wavelengths <- diff(peak_days)  
#      peak_data[[as.character(year)]] <- data.table(yr = year, wavelength = mean(wavelengths))
#    }
#  }
#}

#if (length(peak_data) > 0) {
#  peak_df <- rbindlist(peak_data)
#} else {
#  stop("仍然沒有找到足夠的 IRG 波峰，請手動檢查 IRG 數據！")
#}

# 🔹 繪製 IRG 波長趨勢
#ggplot(peak_df, aes(x = yr, y = wavelength)) +
#  geom_point(size = 3, color = "blue") +
#  geom_smooth(method = "lm", se = FALSE, color = "red", linetype = "dashed") +
#  labs(title = paste("IRG 波長趨勢變化（樣區", selected_id, "）"),
#       x = "Year", y = "IRG Wavelength (days)") +
#  theme_minimal()

# 🔹 進行線性回歸分析
#model <- lm(wavelength ~ yr, data = peak_df)
#summary(model)


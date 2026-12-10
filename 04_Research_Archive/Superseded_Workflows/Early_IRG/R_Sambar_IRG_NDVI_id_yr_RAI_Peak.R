library(tidyverse)
library(data.table)
library(ggplot2)
library(irg)

# 讀取 NDVI & IRG 數據
ndvi <- fread("R_IRG/Sambar_CTs_test/Sambar_IRG_MOD13Q1.csv")

# 預處理 NDVI 數據
filter_ndvi(ndvi)
scale_ndvi(ndvi)
scale_doy(ndvi)

# 預測初始參數
model_start(ndvi, id = 'id', year = 'yr')

# 拟合雙邏輯斯模型
mods <- model_params(
  ndvi,
  returns = 'models',
  id = 'id', year = 'yr',
  xmidS = 'xmidS_start', xmidA = 'xmidA_start',
  scalS = 0.05,
  scalA = 0.01
)

# 計算 IRG
fit <- model_ndvi(mods, observed = FALSE)
calc_irg(fit)

# 讀取 RAI Peak 數據
rai_peak <- fread("R_IRG/Sambar_CTs_test/RAI/Sambar_RAI_Peak_DOY.csv")

# 確保年份欄位是數字類型
year_cols <- names(rai_peak)[7:ncol(rai_peak)]  # 找出 2015-2024 這些年份欄位
rai_peak[, (year_cols) := lapply(.SD, as.integer), .SDcols = year_cols]  # 轉換為整數

# 轉換 RAI Peak 數據為 long format
rai_peak_long <- melt(rai_peak, id.vars = c("country", "site", "id", "latitude", "longitude", "altitude"), 
                      measure.vars = year_cols, variable.name = "year", value.name = "RAI_Peak_DOY")

# **確保 year 欄位仍然是 2015-2024**
rai_peak_long[, year := as.integer(as.character(year))]

# **統一變數名稱**
rai_peak_long[, yr := year]  # 讓年份欄位與 ndvi, fit 保持一致

# 設定要分析的樣區 ID 和年份
selected_id <- "CY-LTMM-015"  # 依據欄位 'id'
selected_year <- 2019  # 你想要觀察的年份 (可更改)

# 篩選指定 ID 和年份的數據
filtered_fit <- fit[id == selected_id & yr == selected_year]
filtered_ndvi <- ndvi[id == selected_id & yr == selected_year]

# 確保 DOY 數據對應
filtered_fit <- merge(filtered_fit, filtered_ndvi[, .(id, yr, DayOfYear, t, scaled)], 
                      by = c("id", "yr", "t"), all.x = TRUE)

# **修正 RAI Peak DOY 變數匹配**
rai_peak_doy <- rai_peak_long[id == selected_id & yr == selected_year, RAI_Peak_DOY]

# **修正錯誤處理：確保 RAI Peak DOY 不為 NULL 或長度為零**
if (length(rai_peak_doy) == 0 || is.na(rai_peak_doy)) {
  rai_peak_doy <- NA
}

# 定義顏色
cols <- c('IRG' = '#14c62f', 'NDVI' = '#47694d', 'RAI PEAK' = 'red')

# 🔹 繪製 IRG（綠色曲線）、NDVI（深綠曲線）、NDVI 點（散點）、RAI Peak（紅色直線）
p <- ggplot(filtered_fit, aes(x = DayOfYear)) +
  geom_line(aes(y = irg, color = 'IRG'), size = 1) +  # IRG 曲線
  geom_line(aes(y = fitted, color = 'NDVI'), size = 1) +  # NDVI 曲線
  geom_point(aes(y = scaled), data = filtered_ndvi, color = "#47694d", alpha = 0.6) +  # NDVI 散點
  scale_color_manual(values = cols) +
  labs(title = paste("IRG & NDVI（Area", selected_id, "Year", selected_year, "）"), 
       x = "Day of Year", y = "Value", color = "Legend") +
  theme_minimal()

# 只有當 RAI Peak 有數據時才加上紅線
if (!is.na(rai_peak_doy)) {
  p <- p + geom_vline(xintercept = rai_peak_doy, color = "red", size = 1.2)
}

# 顯示圖表
print(p)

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

# 確保 `year` 欄位是數字
rai_peak_long[, year := as.integer(as.character(year))]
rai_peak_long[, yr := year]  # 讓 `rai_peak_long` 的年份變數名稱與 `ndvi, fit` 一致

# **篩選出有 RAI_Peak_DOY 值的數據**
rai_peak_long <- rai_peak_long[!is.na(RAI_Peak_DOY) & RAI_Peak_DOY != ""]

# 設定輸出資料夾
output_base <- "R_IRG/Sambar_CTs_test/Sambar_IRG_Peak"

# **取得所有獨特的 ID & 年份**
unique_combinations <- unique(rai_peak_long[, .(id, yr)])

# **開始 Loop 繪圖**
for (row in 1:nrow(unique_combinations)) {
  
  selected_id <- unique_combinations[row, id]
  selected_year <- unique_combinations[row, yr]
  
  # **取得海拔值**
  altitude <- rai_peak_long[id == selected_id & yr == selected_year, unique(altitude)]
  altitude_label <- ifelse(is.na(altitude), "Unknown", as.character(round(altitude, 2)))  # 四捨五入保留兩位小數
  
  # 建立年份的子資料夾
  output_dir <- file.path(output_base, as.character(selected_year))
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # **檢查 fit 和 ndvi 是否有該 ID & 年份的數據**
  if (!(selected_id %in% fit$id & selected_year %in% fit$yr)) {
    print(paste("跳過: ID", selected_id, "Year", selected_year, "- 無對應 IRG 數據"))
    next
  }
  
  if (!(selected_id %in% ndvi$id & selected_year %in% ndvi$yr)) {
    print(paste("跳過: ID", selected_id, "Year", selected_year, "- 無對應 NDVI 數據"))
    next
  }
  
  # 篩選特定 ID & 年份的數據
  filtered_fit <- fit[id == selected_id & yr == selected_year]
  filtered_ndvi <- ndvi[id == selected_id & yr == selected_year]
  
  # 確保 DOY 數據對應
  filtered_fit <- merge(filtered_fit, filtered_ndvi[, .(id, yr, DayOfYear, t, scaled)], 
                        by = c("id", "yr", "t"), all.x = TRUE)
  
  # **找到該 ID & 年份的 RAI Peak DOY**
  rai_peak_doy <- rai_peak_long[id == selected_id & yr == selected_year, RAI_Peak_DOY]
  
  # **檢查 filtered_fit 是否為空**
  if (nrow(filtered_fit) == 0) {
    print(paste("跳過: ID", selected_id, "Year", selected_year, "- 無 IRG 數據"))
    next
  }
  
  # 確保 RAI Peak DOY 不是 NULL
  if (length(rai_peak_doy) == 0 || is.na(rai_peak_doy)) {
    rai_peak_doy <- NA
  }
  
  # 定義顏色
  cols <- c('IRG' = '#14c62f', 'NDVI' = '#47694d', 'RAI PEAK' = 'red')
  
  # **繪圖**
  p <- ggplot(filtered_fit, aes(x = DayOfYear)) +
    geom_line(aes(y = irg, color = 'IRG'), size = 1) +
    geom_line(aes(y = fitted, color = 'NDVI'), size = 1) +
    geom_point(aes(y = scaled), data = filtered_ndvi, color = "#47694d", alpha = 0.6) +
    scale_color_manual(values = cols) +
    labs(
      title = paste("IRG & NDVI（Area", selected_id, "Year", selected_year, "）", altitude_label, "m"),
      x = "Day of Year", y = "Value", color = "Legend"
    ) +
    theme_minimal()
  
  # **只有當 RAI Peak 有數據時才加上紅線**
  if (!is.na(rai_peak_doy)) {
    p <- p + geom_vline(xintercept = rai_peak_doy, color = "red", size = 1.2)
  }
  
  # **輸出圖檔**
  output_file <- file.path(output_dir, paste0(selected_id, "_", altitude_label, "_", selected_year, ".jpg"))
  ggsave(output_file, plot = p, width = 8, height = 5, dpi = 300)
  
  print(paste("Saved:", output_file))
}


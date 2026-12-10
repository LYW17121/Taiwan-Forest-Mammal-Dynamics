# 🔹 載入套件
library(tidyverse)
library(data.table)
library(ggplot2)
library(irg)

# 🔹 讀取 NDVI & IRG 原始資料
ndvi <- fread("R_IRG/Sambar_CTs_test/Sambar_IRG_MOD13Q1.csv")

# 🔹 NDVI 前處理
filter_ndvi(ndvi)
scale_ndvi(ndvi)
scale_doy(ndvi)

# 🔹 預測初始參數 + 建立模型參數
model_start(ndvi, id = 'id', year = 'yr')
mods <- model_params(
  ndvi,
  returns = 'models',
  id = 'id', year = 'yr',
  xmidS = 'xmidS_start', xmidA = 'xmidA_start',
  scalS = 0.05,
  scalA = 0.01
)

# 🔹 擬合模型 + 計算 IRG（完整年度）
fit <- model_ndvi(mods, observed = FALSE)
calc_irg(fit)

# 🔹 讀取 RAI Peak DOY 資料，轉換格式
rai_peak <- fread("R_IRG/Sambar_CTs_test/RAI/Sambar_RAI_Peak_DOY.csv")
year_cols <- names(rai_peak)[7:ncol(rai_peak)]
rai_peak[, (year_cols) := lapply(.SD, as.integer), .SDcols = year_cols]
rai_peak_long <- melt(rai_peak, id.vars = c("country", "site", "id", "latitude", "longitude", "altitude"), 
                      measure.vars = year_cols, variable.name = "year", value.name = "RAI_Peak_DOY")
rai_peak_long[, year := as.integer(as.character(year))]
rai_peak_long[, yr := year]
rai_peak_long <- rai_peak_long[!is.na(RAI_Peak_DOY) & RAI_Peak_DOY != ""]

# 🔹 建立儲存用 list
results_list <- list()
unique_combinations <- unique(rai_peak_long[, .(id, yr)])

# 🔁 迴圈處理每個 id-year 組合
for (row in 1:nrow(unique_combinations)) {
  
  selected_id <- unique_combinations[row, id]
  selected_year <- unique_combinations[row, yr]
  
  # 擷取該樣區 + 年份的資料
  filtered_fit <- fit[id == selected_id & yr == selected_year]
  filtered_ndvi <- ndvi[id == selected_id & yr == selected_year]
  
  # 合併 DayOfYear & scaled
  filtered_fit <- merge(
    filtered_fit,
    filtered_ndvi[, .(id, yr, DayOfYear, t, scaled)],
    by = c("id", "yr", "t"),
    all.x = TRUE
  )
  
  # 加入 RAI Peak DOY（處理 NA 與 NULL 問題）
  rai_peak_doy <- rai_peak_long[id == selected_id & yr == selected_year, RAI_Peak_DOY][1]
  rai_peak_doy <- as.numeric(rai_peak_doy)
  filtered_fit[, RAI_Peak_DOY := rai_peak_doy]
  
  # 加入到 list 中
  results_list[[length(results_list) + 1]] <- filtered_fit
}

# 🔹 合併所有結果，過濾掉 NA 資料
full_IRG_table <- rbindlist(results_list, use.names = TRUE, fill = TRUE)
full_IRG_table <- full_IRG_table[!is.na(irg) & !is.na(fitted) & !is.na(DayOfYear) & !is.na(scaled)]

full_IRG_table[, nls_error := NULL]


# 🔹 匯出成 CSV
output_base <- "R_IRG/Sambar_CTs_test/Sambar_IRG_Peak"
if (!dir.exists(output_base)) dir.create(output_base, recursive = TRUE)

fwrite(full_IRG_table, file = file.path(output_base, "Sambar_IRG_full_table.csv"))

cat("✅ 匯出成功：Sambar_IRG_full_table.csv\n")

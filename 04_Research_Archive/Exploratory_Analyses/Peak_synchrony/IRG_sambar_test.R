required_packages <- c("data.table", "ggplot2", "lubridate", "broom", "lmerTest", 
                       "ggpmisc", "stringr", "ggnewscale")
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages)
library(data.table)  
library(ggplot2)    
library(lubridate)  
library(broom)      
library(lmerTest)   
library(ggpmisc)    
library(stringr)    
library(ggnewscale) 
path <- "R_IRG/Sambar_CTs_test/"
evi_n <- lapply(c("Aqua", "Terra"), function(x) {
  fread(paste0(path, "Sambar_CTs_", x, "_EVI_16D_2002_2024.csv"))
})
evi_deal <- function(evi_new) {
  time_cols <- grep("^\\d{4}_\\d{2}_\\d{2}_(EVI|NDVI|SummaryQA)$", names(evi_new), value = TRUE)
  evi_new <- evi_new[, c("plot_id", time_cols), with = FALSE]
  evi_new <- melt(data = evi_new, id.vars = "plot_id") 
  evi_new[, date := str_sub(variable, 1, 10)]
  evi_new[, date := as.Date(date, format = "%Y_%m_%d")]
  evi_new[, var := gsub("\\d{4}_\\d{2}_\\d{2}_", "", variable)]
  evi <- dcast(evi_new, plot_id + date ~ var, value.var = "value")
  if (!"EVI" %in% names(evi)) evi[, EVI := NA]
  if (!"NDVI" %in% names(evi)) evi[, NDVI := NA]
  if (!"SummaryQA" %in% names(evi)) evi[, SummaryQA := NA]
  return(evi)
}

#  Step 3: 整理並合併 Aqua 和 Terra 資料
evi_nr <- lapply(evi_n, evi_deal)
evi_nr <- rbindlist(evi_nr) 

# Step 4: EVI & NDVI 時間序列標準化
evi_nr <- evi_nr[order(plot_id, date)][, EVI := EVI / 10000][!is.na(EVI)]
evi_nr[, NDVI := NDVI / 10000]  # 標準化 NDVI
evi_nr <- evi_nr[SummaryQA < 3]  # 保留品質良好的值

fwrite(evi_nr, file = paste0(path, "Sambar_CTs_EVI_NDVI_filtered.csv"))


#  Step 5: LOESS 平滑 EVI 時間序列
#for (x in unique(evi_nr$plot_id)) {    
#  evi_nr[plot_id == x, EVI.sm := loess(EVI ~ as.numeric(date), 
#                                       data = evi_nr[plot_id == x], 
#                                       span = 0.05)$fit]
#}

##  Step 6: 計算年月
#evi_nr[, month := month(date)][, year := year(date)]

##  Step 7: 計算月均 EVI
#evi_m <- evi_nr[, .(EVI = mean(EVI), EVI.sm = mean(EVI.sm)), by = .(month, year, plot_id)]

##  Step 8: 時間序列趨勢分解（趨勢 + 季節性 + 隨機變異）
#evi_m <- lapply(unique(evi_m$plot_id), function(x) {
#  rd <- evi_m[plot_id == x]
#  rd_ts <- ts(rd[, EVI.sm], frequency = 12, start = c(2002, 3))  # 轉換為時間序列
#  ts_r = decompose(rd_ts, "additive")  # 時間序列分解
#  
#  # 添加趨勢、季節變異與隨機變異
#  rd[, trend := ts_r$trend][
#    , season := ts_r$season][
#      , random := ts_r$random]
#  return(rd)
#})

##  Step 9: 合併所有 `plot_id` 的結果，並重建日期欄位
#evi_mr <- rbindlist(evi_m)
#evi_mr[, date := as.Date(paste(year, month, "1", sep = "-"))]

##  Step 10: 檢查最終結果
#print(head(evi_mr))

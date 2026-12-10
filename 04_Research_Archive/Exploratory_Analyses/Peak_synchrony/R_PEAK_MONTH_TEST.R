library(tidyverse)
library(readr)
library(lubridate)  

RAI_ALI_SAMBER2024 <- read_csv("R_2023-thesis/test/RAI_ALI_SAMBER2024.csv", na = "#N/A")

# 轉換數據為長格式
data_long <- RAI_ALI_SAMBER2024 %>%
  pivot_longer(cols = -c(id, altitude), names_to = "Year", values_to = "RAI_Peak") %>%
  mutate(
    Year = as.numeric(Year), 
    altitude = as.numeric(altitude),  
    Month = as.numeric(str_extract(RAI_Peak, "(?<=-)\\d+$"))  # 取得月份
  ) %>%
  drop_na(Month)  

# alt_group
data_long <- data_long %>%
  mutate(Elevation_Group = case_when(
    altitude > 2500 ~ "High (>2500m)",
    altitude > 1000 & altitude <= 2500 ~ "Mid (1000-2500m)",
    altitude <= 1000 ~ "Low (<1000m)"
  ))

# summary
summary_stats <- data_long %>%
  group_by(Elevation_Group, Year) %>%
  summarise(
    Mean_Month = mean(Month, na.rm = TRUE),
    SD_Month = sd(Month, na.rm = TRUE),
    .groups = "drop"
  )

# 繪製具有誤差條的折線圖
ggplot(summary_stats, aes(x = Year, y = Mean_Month, color = Elevation_Group)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = Mean_Month - SD_Month, ymax = Mean_Month + SD_Month), width = 0.3) +
  scale_y_continuous(breaks = 1:12, labels = month.name) +  # 轉換為月份顯示
  labs(title = "RAI peak month",
       x = "year",
       y = "RAI peak") +
  theme_minimal() +
  scale_color_manual(values = c("High (>2500m)" = "#FF6666", 
                                "Mid (1000-2500m)" = "#66B2FF", 
                                "Low (<1000m)" = "#66FF66")) +
  theme(legend.title = element_blank())

# =============================================================================
# 依海拔分組比較「RAI 峰值月份」在不同年份的變化（折線圖 + SD 誤差條）
#
# 這支腳本在做的事（最白話版）：
# 你有一張表 RAI_ALI_SAMBER2024.csv，
# 內容大概是「每個相機點（id, altitude）在每一年各自的 RAI 峰值時間」，
# 但峰值時間被存成一個文字（例如 "2020-05" 或類似格式）。
#
# 這支腳本做三件核心工作：
# 1) 把 wide 表（很多年份欄位）轉成 long 表（每列 = 一個點位 × 一年）
# 2) 從文字裡把「月份」抽出來，並依海拔把點位分成高/中/低三組
# 3) 每年、每個海拔組計算「平均峰值月份」與「月份的標準差」，再畫成折線圖（含誤差條）
#
# 最後得到的圖能回答：
# 「不同海拔帶的水鹿（Sambar）RAI 峰值月份，是否隨年份變動？高海拔和低海拔是否不同步？」
#
# -----------------------------------------------------------------------------
# 一、輸入資料與基本假設
# -----------------------------------------------------------------------------
# 讀入檔案：
#   R_2023-thesis/test/RAI_ALI_SAMBER2024.csv
#
# 假設資料欄位長這樣：
# - id：點位或相機代號
# - altitude：海拔（數值或文字都可，腳本會轉 numeric）
# - 其他很多欄：每一欄是一個年份（欄名像 2015, 2016, 2017...）
#   每個格子是那一年該點位的「RAI 峰值時間」(用文字表示，例如 "YYYY-MM" 之類)
#
# 另外，CSV 裡如果有 "#N/A" 代表缺值，讀入時會視為 NA。
#
# -----------------------------------------------------------------------------
# 二、把資料轉成 long format（每列 = id × 年份）
# -----------------------------------------------------------------------------
# pivot_longer(cols = -c(id, altitude), ...)
# 意思是：除了 id、altitude 以外，其他欄位全部都是「年份欄」。
#
# 轉完後會得到三個主要欄位：
# - id
# - altitude
# - Year（原本欄名，例如 2018）
# - RAI_Peak（原本格子的內容，例如 "2018-05"）
#
# mutate(Year = as.numeric(Year))
# 目的：把 Year 轉成數字，後面畫圖 x 軸才會按年份順序。
#
# -----------------------------------------------------------------------------
# 三、從 RAI_Peak 文字中抓出「月份 Month」
# -----------------------------------------------------------------------------
# Month = as.numeric(str_extract(RAI_Peak, "(?<=-)\\d+$"))
#
# 這句的白話意思：
# - 在 RAI_Peak 這串文字裡，找「最後一個連字號 '-' 後面的數字」
# - 例如：
#   "2020-05" → 抓到 "05" → Month = 5
#   "2019-11" → 抓到 "11" → Month = 11
#
# drop_na(Month)
# 意思是：如果抓不到月份（例如 RAI_Peak 是 NA 或格式怪掉），那列就丟掉不分析。
#
# 重要提醒（很直白）：
# 這段抓月份的方式「高度依賴格式」。
# 如果你的 RAI_Peak 不是 "YYYY-MM"（例如是 "2020/05" 或 "May-2020"），
# Month 就會抓不到，結果會大量 drop 掉。
#
# -----------------------------------------------------------------------------
# 四、依海拔把點位分組（Elevation_Group）
# -----------------------------------------------------------------------------
# 規則是：
# - altitude > 2500        → High (>2500m)
# - 1000 < altitude ≤ 2500 → Mid (1000-2500m)
# - altitude ≤ 1000        → Low (<1000m)
#
# 這一步的目的很單純：
# 你想用「三個海拔帶」來比較 RAI 峰值月份的變化。
#
# -----------------------------------------------------------------------------
# 五、每年、每個海拔帶，算平均峰值月份與標準差
# -----------------------------------------------------------------------------
# summary_stats = data_long %>%
#   group_by(Elevation_Group, Year) %>%
#   summarise(Mean_Month = mean(Month), SD_Month = sd(Month))
#
# 這代表：
# - Mean_Month：同一年、同一海拔帶裡，所有點位的「峰值月份平均」
# - SD_Month：同一年、同一海拔帶裡，峰值月份的分散程度
#
# 直覺解讀：
# - Mean_Month 越大 → 平均峰值越晚（越靠近年底）
# - SD_Month 越大   → 同一海拔帶內差異越大（有的點位很早、有的很晚）
#
# -----------------------------------------------------------------------------
# 六、畫圖（折線圖 + 點 + SD 誤差條）
# -----------------------------------------------------------------------------
# ggplot(summary_stats, aes(x=Year, y=Mean_Month, color=Elevation_Group)) +
#   geom_line() + geom_point() +
#   geom_errorbar(ymin=Mean_Month-SD_Month, ymax=Mean_Month+SD_Month)
#
# 圖上的元素代表什麼：
# - 線：每個海拔帶的「平均峰值月份」隨年份的變化趨勢
# - 點：每一年那個平均值的位置
# - 誤差條：± 1 個標準差（顯示那一年在該海拔帶內有多分散）
#
# scale_y_continuous(breaks=1:12, labels=month.name)
# 意思是把 y 軸的 1~12 顯示成 January~December（英文月份）。
# （如果你想顯示中文月份，也可以改 labels。）
#
# -----------------------------------------------------------------------------
# 七、你這份腳本裡最需要注意的兩個點（避免未來自己誤讀）
# -----------------------------------------------------------------------------
# 1) 你的 y 軸是「月份（1~12）」，它不是 DOY，也不是日期，只是月份編號。
#    所以它只能用來看「大致季節位置」。
#
# 2) 你用的是 Mean ± SD。
#    SD 大不代表「不顯著」，只代表「點位差異很大」。
#    如果你後續要做統計檢定（例如比較高海拔是否顯著晚於低海拔），
#    需要另外跑模型或檢定，圖本身只是描述性呈現。
# =============================================================================

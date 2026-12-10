# ---- Packages ----
library(readr)
library(dplyr)
library(lubridate)
library(tidyr)
library(ggplot2)
getwd()
setwd("G:/My Drive/R/R_IRG/Sambar_CTs_test")
# ---- Load ----

df <- read_csv("Sambar_IRG_full_table_altitude.csv")

# ---- Choose the IRG column you要用（可改成 "scaled"）----
value_col <- "irg"

df1 <- df %>%
  rename(value = !!value_col) %>%
  # DayOfYear -> 日期 -> 月份（自動處理閏年）
  mutate(date  = ymd(paste0(yr, "-01-01")) + days(DayOfYear - 1L),
         month = month(date))

# ---- (1) 以「月」彙整 IRG（這裡用 sum；你也可用 mean，但整個專案要一致）----
irg_month <- df1 %>%
  group_by(id, yr, month) %>%
  summarise(irg_m = sum(pmax(value, 0), na.rm = TRUE), .groups = "drop")

# ---- (2) 只保留月份齊全（12 個月）的 site×year；避免把缺測當 0 ----
irg_complete <- irg_month %>%
  group_by(id, yr) %>%
  tidyr::complete(month = 1:12, fill = list(irg_m = NA_real_)) %>%
  filter(!any(is.na(irg_m))) %>%
  ungroup()

# ---- (3) 算 Shannon 熵、標準化熵、集中度 D、有效月份數 Meff、以及月內幅度 R ----
irg_D <- irg_complete %>%
  group_by(id, yr) %>%
  mutate(p = irg_m / sum(irg_m)) %>%
  summarise(
    H_bits = -sum(ifelse(p > 0, p * log2(p), 0)), # Shannon 熵（bits）
    Hmax   = log2(12),                             # 固定 12 個月份槽
    Hnorm  = H_bits / Hmax,                        # 標準化熵 ∈ [0,1]
    D_IRG  = 1 - Hnorm,                            # 集中度（熵的補數）
    Meff   = 2^H_bits,                             # 有效月份數（直覺化）
    R_month= max(irg_m) - min(irg_m)               # 年內振幅（供之後 S 指標用）
  ) %>%
  ungroup()

# ---- (4) 可選：接回海拔做個初步檢視 ----
alt_tbl <- df %>% group_by(id) %>% summarise(altitude = first(altitude), .groups="drop")
irg_D <- irg_D %>% left_join(alt_tbl, by = "id")

# Quick looks
ggplot(irg_D, aes(D_IRG)) +
  geom_histogram(binwidth = 0.05, boundary = 0) +
  labs(title = "IRG 集中度 D 分佈", x = "D_IRG = 1 - Hnorm", y = "Count")

ggplot(irg_D, aes(altitude, D_IRG)) +
  geom_point(alpha = .5) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(title = "Altitude vs IRG Concentration", x = "Altitude (m)", y = "D_IRG")

# 相關與迴歸
summary(lm(D_IRG ~ altitude, data = irg_D))
cor.test(irg_D$D_IRG, irg_D$altitude, method = "spearman")

# 以海拔分箱後的均值/CI（看清趨勢是否穩）
library(dplyr); library(ggplot2)
irg_D %>%
  mutate(bin = cut(altitude, breaks = seq(0, 3000, by = 300), include.lowest = TRUE)) %>%
  group_by(bin) %>%
  summarise(n=n(), meanD=mean(D_IRG), se=sd(D_IRG)/sqrt(n)) %>%
  ggplot(aes(x=bin, y=meanD)) + geom_point() + geom_errorbar(aes(ymin=meanD-se, ymax=meanD+se)) +
  coord_flip() + labs(y="Mean D_IRG", x="Altitude bin")


# 這段 R 腳本的目的是 從相機陷阱點位的 IRG（Instantaneous Rate of Green-up）時間序列中，萃取季節性指標，並檢驗其與海拔的關係。
# 首先，程式讀取包含 IRG 與海拔的完整表格資料，將日序（DOY）轉換為日期與月份，並以月份為單位進行彙整，
# 將每個樣點在一年中的 IRG 分布整理為 12 個月份的總值。接著，僅保留資料完整的 site×year 組合，以避免缺測月份被誤當作零值。
# 在資料完整的基礎上，程式計算 Shannon 熵 (H_bits) 與其標準化版本 (Hnorm)，
# 進一步導出 集中度指標 D_IRG = 1 − Hnorm，以及直覺化的 有效月份數 Meff = 2^H_bits，,.lllllllllllllllllllllllllll並計算年內 IRG 振幅 (R_month)。
# 這些指標反映 IRG 的季節集中程度與對比度。
# 完成後，程式將這些季節性指標與樣點的海拔值結合，進行統計分析：
# 分布檢視：D_IRG 的直方圖，檢查整體集中度的分布情況。
# 海拔關聯性：繪製散點圖與線性迴歸趨勢線，觀察海拔與 D_IRG 的關係。
# 相關與迴歸檢定：計算 Pearson 線性迴歸結果與 Spearman 等級相關。
# 分箱檢視：將海拔以 300 公尺為間距分箱，計算各箱的平均值與信賴區間，以視覺化趨勢的穩定性。
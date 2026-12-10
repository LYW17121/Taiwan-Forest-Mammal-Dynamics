library(readr)
library(dplyr)
library(ggplot2)
library(lubridate)

# 1) Read
dat <- read_csv("R_2023-thesis/herbOI2015-2024/Sambar_IRG_full_table_altitude.csv",
                show_col_types = FALSE)

stopifnot(all(c("id","altitude","yr","DayOfYear","irg") %in% names(dat)))

# 2) Make date + altitude zone
dat2 <- dat %>%
  mutate(
    id = as.character(id),
    yr = as.integer(yr),
    altitude = as.numeric(altitude),
    DayOfYear = as.integer(DayOfYear),
    irg = as.numeric(irg),
    date = as.Date(paste0(yr, "-01-01")) + (DayOfYear - 1),
    month_date = floor_date(date, "month"),
    ALT_zone = case_when(
      altitude < 300  ~ "E1",
      altitude < 800  ~ "E2",
      altitude < 1200 ~ "E3",
      altitude < 2000 ~ "E4",
      TRUE            ~ "E5"
    ),
    ALT_zone = factor(ALT_zone, levels = c("E1","E2","E3","E4","E5"))
  ) %>%
  filter(!is.na(month_date), !is.na(ALT_zone), !is.na(irg))

# =========================
# 圖A：連續月序列（2015–2024）
# =========================
irg_monthly_ts <- dat2 %>%
  group_by(ALT_zone, month_date) %>%
  summarise(
    irg_mean = mean(irg, na.rm = TRUE),
    irg_med  = median(irg, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  )

pA <- ggplot(irg_monthly_ts, aes(x = month_date, y = irg_mean)) +
  geom_line() +
  facet_wrap(~ALT_zone, ncol = 1, scales = "free_y") +
  theme_minimal() +
  labs(
    title = "Monthly IRG dynamics by elevation zone (E1–E5)",
    x = "Time (month)",
    y = "Mean IRG"
  )
print(pA)

# （如果你想用中位數更抗離群值，把 irg_mean 換成 irg_med 即可）
# pA_med <- ggplot(irg_monthly_ts, aes(x = month_date, y = irg_med)) + ...

# =========================
# 圖B：季節型（月平均；跨年彙整）
# =========================
irg_monthly_clim <- dat2 %>%
  mutate(mon = month(date)) %>%
  group_by(ALT_zone, mon) %>%
  summarise(
    irg_mean = mean(irg, na.rm = TRUE),
    irg_med  = median(irg, na.rm = TRUE),
    .groups = "drop"
  )

pB <- ggplot(irg_monthly_clim, aes(x = mon, y = irg_mean)) +
  geom_line() +
  geom_point() +
  facet_wrap(~ALT_zone, ncol = 1, scales = "free_y") +
  scale_x_continuous(breaks = 1:12) +
  theme_minimal() +
  labs(
    title = "Seasonal pattern of IRG by elevation zone (monthly climatology)",
    x = "Month of year",
    y = "Mean IRG"
  )
print(pB)

library(readr)
library(dplyr)
library(ggplot2)
library(lubridate)

# ---------------------------
# 0) Read + basic cleaning
# ---------------------------
dat <- read_csv("R_2023-thesis/herbOI2015-2024/Sambar_IRG_full_table_altitude.csv",
                show_col_types = FALSE)

stopifnot(all(c("id","altitude","yr","DayOfYear","irg") %in% names(dat)))

dat <- dat %>%
  mutate(
    id       = as.character(id),
    yr       = as.integer(yr),
    altitude = as.numeric(altitude),
    DayOfYear= as.integer(DayOfYear),
    irg      = as.numeric(irg)
  ) %>%
  filter(!is.na(id), !is.na(yr), !is.na(altitude), !is.na(DayOfYear), !is.na(irg))

# Altitude zone
dat <- dat %>%
  mutate(
    ALT_zone = case_when(
      altitude < 300  ~ "E1",
      altitude < 800  ~ "E2",
      altitude < 1200 ~ "E3",
      altitude < 2000 ~ "E4",
      TRUE            ~ "E5"
    ),
    ALT_zone = factor(ALT_zone, levels = c("E1","E2","E3","E4","E5"))
  )

# Convert DOY -> month (so we can do monthly curves)
dat <- dat %>%
  mutate(date = as.Date(paste0(yr, "-01-01")) + days(DayOfYear - 1L),
         mo   = month(date))

# =========================================================
# (1) IRG peak DOY 分海拔帶箱型圖（id-year 層級）
# =========================================================
peak_irg <- dat %>%
  group_by(id, yr) %>%
  slice_max(order_by = irg, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(
    id, yr,
    altitude = altitude,
    ALT_zone = ALT_zone,
    IRG_Peak_DOY = DayOfYear,
    irg_peak = irg
  )

p1_box <- ggplot(peak_irg, aes(x = ALT_zone, y = IRG_Peak_DOY)) +
  geom_boxplot(outlier.alpha = 0.25) +
  theme_minimal() +
  labs(
    title = "IRG peak DOY by elevation zone (id-year peaks)",
    x = "Elevation zone",
    y = "IRG Peak DOY"
  )

print(p1_box)

# =========================================================
# (2) IRG 月際曲線做標準化（z-score）— monthly climatology
#     做法：先算每個 zone × month 的 mean IRG，再在「各 zone 內」對12個月做 z-score
# =========================================================
clim_z <- dat %>%
  group_by(ALT_zone, mo) %>%
  summarise(mean_irg = mean(irg, na.rm = TRUE), .groups = "drop") %>%
  group_by(ALT_zone) %>%
  mutate(
    mean_irg_z = as.numeric(scale(mean_irg))  # z-score within each zone across months
  ) %>%
  ungroup()

p2_climz <- ggplot(clim_z, aes(x = mo, y = mean_irg_z, group = 1)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_line() +
  geom_point() +
  facet_wrap(~ ALT_zone, ncol = 1) +
  theme_minimal() +
  scale_x_continuous(breaks = 1:12) +
  labs(
    title = "Seasonal pattern of IRG by elevation zone (monthly climatology; z-score)",
    x = "Month of year",
    y = "Mean IRG (z-score within zone)"
  )

print(p2_climz)

# =========================================================
# (3) 每年 × 每帶的 amplitude / peak month
#     做法：先算 zone-year-month 的 mean IRG，再在 zone-year 內取 max/min 與 peak month
# =========================================================
zy_month <- dat %>%
  group_by(yr, ALT_zone, mo) %>%
  summarise(mean_irg = mean(irg, na.rm = TRUE), .groups = "drop")

zy_metrics <- zy_month %>%
  group_by(yr, ALT_zone) %>%
  summarise(
    amplitude = max(mean_irg, na.rm = TRUE) - min(mean_irg, na.rm = TRUE),
    peak_month = mo[which.max(mean_irg)],
    peak_mean_irg = max(mean_irg, na.rm = TRUE),
    .groups = "drop"
  )

p3_amp <- ggplot(zy_metrics, aes(x = yr, y = amplitude)) +
  geom_line() +
  geom_point() +
  facet_wrap(~ ALT_zone, ncol = 1, scales = "free_y") +
  theme_minimal() +
  labs(
    title = "Annual IRG amplitude by elevation zone",
    x = "Year",
    y = "Amplitude (max monthly mean IRG - min monthly mean IRG)"
  )

print(p3_amp)

p3_peakm <- ggplot(zy_metrics, aes(x = yr, y = peak_month)) +
  geom_line() +
  geom_point() +
  facet_wrap(~ ALT_zone, ncol = 1) +
  theme_minimal() +
  scale_y_continuous(breaks = 1:12, limits = c(1,12)) +
  labs(
    title = "Peak month of IRG by elevation zone (annual)",
    x = "Year",
    y = "Peak month (month of max monthly mean IRG)"
  )

print(p3_peakm)

# Optional: 看看每帶每年樣本量（如果需要寫方法或補一句資料涵蓋）
# zy_n <- dat %>% group_by(yr, ALT_zone) %>% summarise(n = n(), n_id = n_distinct(id), .groups="drop")
# print(zy_n)
# =============================================================================
# Script name:
#   IRG1_Sambar_IRG_byAltitudeZones_Timeseries_Peaks_Climatology_v1.R
#
# 中文說明（白話、可讓智力低落時也看懂）：
# 這份腳本在做一件事：把「IRG（植被綠化速率）」整理成你容易解讀的時間序列與摘要指標，
# 並用海拔帶（E1–E5）把結果分層，回答幾個最基本但很重要的問題：
#
# (Q1) 2015–2024 之間，各海拔帶的 IRG 月序列長什麼樣子？（是否有多年波動、是否有明顯季節性）
# (Q2) 把多年資料疊在一起後，各海拔帶的「平均季節型」長什麼樣子？（一年12個月的典型曲線）
# (Q3) 在「相機點位 id × 年 yr」層級，每一年每個點的 IRG peak（最大 irg）大概落在一年哪一天？（Peak DOY）
# (Q4) 在「海拔帶 × 年」層級，每一年的季節振幅 amplitude 有多大？（那一年季節起伏強不強）
# (Q5) 在「海拔帶 × 年」層級，每一年的 peak month 在幾月？（高海拔是否比較晚、或年際是否漂移）
#
# 你用到的資料檔：
#   "R_2023-thesis/herbOI2015-2024/Sambar_IRG_full_table_altitude.csv"
# 必要欄位：
#   id         = 相機或點位代號（字串）
#   altitude   = 海拔（m）
#   yr         = 年份（整數）
#   DayOfYear  = 一年中的第幾天（DOY；1~365/366）
#   irg        = IRG 數值（這裡當作連續變數）
#
# 這份腳本的「分析層級」很重要（避免誤讀）：
# 1) 原始資料是「id × yr × DayOfYear」的時間點資料（每天/每個DOY的 irg）
# 2) 月曲線是把 DOY 轉成 month 後做彙整
# 3) peak_irg 是在「id-year」層級找 irg 最大的那一天（只取一筆 peak）
# 4) zy_metrics 是在「zone-year」層級先算月平均，再用月平均做 amplitude/peak month
#
# 進度/版本備註（給未來的你）：
# - 這份腳本屬於「描述性整理 + exploratory plots」：把 IRG 的時序樣貌先摸清楚。
# - 你後續若要跟 RAI peak / ΔDOY / synchrony 串接，這份輸出的 peak_irg 與年尺度指標
#   可以當作 IRG 端的基礎摘要。
# - 如果你未來要做更正式的統計（例如把年際變化、空間非獨立、點位權重納入），
#   這份結果仍然是很好的 QA / sanity check，但不是終點。
#
# 你跑完後最該看的幾張圖：
# - 圖A（pA）：2015–2024 連續月序列（每帶一條）
# - 圖B（pB）：跨年彙整的月平均季節型（每帶一條）
# - p1_box：id-year 的 IRG peak DOY 分海拔帶箱型圖
# - p2_climz：把每帶的季節型做 z-score（看形狀，不看絕對大小）
# - p3_amp：每帶每年的 amplitude（季節起伏強不強）
# - p3_peakm：每帶每年的 peak month（高海拔是否更晚/是否漂移）
# =============================================================================


# =============================================================================
# Part 0) Packages
# =============================================================================
library(readr)
library(dplyr)
library(ggplot2)
library(lubridate)


# =============================================================================
# Part 1) Read + basic cleaning + build date/month + altitude zones
# =============================================================================
dat <- read_csv("R_2023-thesis/herbOI2015-2024/Sambar_IRG_full_table_altitude.csv",
                show_col_types = FALSE)

# 必要欄位檢查：缺任何一個就停止（避免後面畫圖畫到一半才爆）
stopifnot(all(c("id","altitude","yr","DayOfYear","irg") %in% names(dat)))

dat <- dat %>%
  mutate(
    id        = as.character(id),
    yr        = as.integer(yr),
    altitude  = as.numeric(altitude),
    DayOfYear = as.integer(DayOfYear),
    irg       = as.numeric(irg)
  ) %>%
  filter(
    !is.na(id), !is.na(yr), !is.na(altitude),
    !is.na(DayOfYear), !is.na(irg)
  )

# 建立海拔帶（E1–E5）：用你目前最常用的分帶規則
dat <- dat %>%
  mutate(
    ALT_zone = case_when(
      altitude < 300  ~ "E1",
      altitude < 800  ~ "E2",
      altitude < 1200 ~ "E3",
      altitude < 2000 ~ "E4",
      TRUE            ~ "E5"
    ),
    ALT_zone = factor(ALT_zone, levels = c("E1","E2","E3","E4","E5"))
  )

# DOY -> date -> month（因為後面要做「月」尺度的彙整）
dat <- dat %>%
  mutate(
    date = as.Date(paste0(yr, "-01-01")) + days(DayOfYear - 1L),
    month_date = floor_date(date, "month"),
    mo = month(date)
  )


# =============================================================================
# Part 2) 圖A：連續月序列（2015–2024）— 每帶各自一條時間序列
# =============================================================================
# 目的：看多年變動 + 季節性，直覺判讀哪一帶起伏大、哪一帶比較平
irg_monthly_ts <- dat %>%
  group_by(ALT_zone, month_date) %>%
  summarise(
    irg_mean = mean(irg, na.rm = TRUE),
    irg_med  = median(irg, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  )

pA <- ggplot(irg_monthly_ts, aes(x = month_date, y = irg_mean)) +
  geom_line() +
  facet_wrap(~ALT_zone, ncol = 1, scales = "free_y") +
  theme_minimal() +
  labs(
    title = "Monthly IRG dynamics by elevation zone (E1–E5)",
    x = "Time (month)",
    y = "Mean IRG"
  )
print(pA)

# 如果你懷疑 irg 有離群值影響平均，用中位數：
# ggplot(irg_monthly_ts, aes(x = month_date, y = irg_med)) + ...


# =============================================================================
# Part 3) 圖B：季節型（月平均；跨年彙整）
# =============================================================================
# 目的：把 2015–2024 全部疊在一起，抽出「典型的一年」季節曲線
irg_monthly_clim <- dat %>%
  group_by(ALT_zone, mo) %>%
  summarise(
    irg_mean = mean(irg, na.rm = TRUE),
    irg_med  = median(irg, na.rm = TRUE),
    .groups = "drop"
  )

pB <- ggplot(irg_monthly_clim, aes(x = mo, y = irg_mean)) +
  geom_line() +
  geom_point() +
  facet_wrap(~ALT_zone, ncol = 1, scales = "free_y") +
  scale_x_continuous(breaks = 1:12) +
  theme_minimal() +
  labs(
    title = "Seasonal pattern of IRG by elevation zone (monthly climatology)",
    x = "Month of year",
    y = "Mean IRG"
  )
print(pB)


# =============================================================================
# Part 4) (1) IRG peak DOY 分海拔帶箱型圖（id-year 層級）
# =============================================================================
# 目的：每個點位每一年，只取 irg 最大的那一天，看「高海拔是否 peak 較晚」
# 注意：with_ties = FALSE 代表若同一天剛好打平，只留一筆（避免重複）
peak_irg <- dat %>%
  group_by(id, yr) %>%
  slice_max(order_by = irg, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(
    id, yr,
    altitude = altitude,
    ALT_zone = ALT_zone,
    IRG_Peak_DOY = DayOfYear,
    irg_peak = irg
  )

p1_box <- ggplot(peak_irg, aes(x = ALT_zone, y = IRG_Peak_DOY)) +
  geom_boxplot(outlier.alpha = 0.25) +
  theme_minimal() +
  labs(
    title = "IRG peak DOY by elevation zone (id-year peaks)",
    x = "Elevation zone",
    y = "IRG Peak DOY"
  )
print(p1_box)


# =============================================================================
# Part 5) (2) 月際曲線標準化（z-score）— monthly climatology (看形狀，不看大小)
# =============================================================================
# 目的：不同海拔帶的 IRG 絕對值可能差很多，z-score 可讓你比較「曲線形狀」
# 做法：每帶先算 12 個月平均，再在該帶內對這 12 點做 scale()
clim_z <- dat %>%
  group_by(ALT_zone, mo) %>%
  summarise(mean_irg = mean(irg, na.rm = TRUE), .groups = "drop") %>%
  group_by(ALT_zone) %>%
  mutate(mean_irg_z = as.numeric(scale(mean_irg))) %>%
  ungroup()

p2_climz <- ggplot(clim_z, aes(x = mo, y = mean_irg_z, group = 1)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_line() +
  geom_point() +
  facet_wrap(~ ALT_zone, ncol = 1) +
  theme_minimal() +
  scale_x_continuous(breaks = 1:12) +
  labs(
    title = "Seasonal pattern of IRG by elevation zone (monthly climatology; z-score)",
    x = "Month of year",
    y = "Mean IRG (z-score within zone)"
  )
print(p2_climz)


# =============================================================================
# Part 6) (3) 每年 × 每帶的 amplitude / peak month（zone-year 層級）
# =============================================================================
# 目的：
# - amplitude：那一年季節起伏強不強（max - min）
# - peak_month：那一年 IRG 的高峰落在幾月（用「月平均」找 max）
#
# 重要：這裡用的是「zone-year-month 的 mean IRG」，不是 id-year 的 peak。
#       兩者回答的問題不一樣：一個偏「點位峰值」，一個偏「帶內平均季節曲線」。
zy_month <- dat %>%
  group_by(yr, ALT_zone, mo) %>%
  summarise(mean_irg = mean(irg, na.rm = TRUE), .groups = "drop")

zy_metrics <- zy_month %>%
  group_by(yr, ALT_zone) %>%
  summarise(
    amplitude = max(mean_irg, na.rm = TRUE) - min(mean_irg, na.rm = TRUE),
    peak_month = mo[which.max(mean_irg)],
    peak_mean_irg = max(mean_irg, na.rm = TRUE),
    .groups = "drop"
  )

p3_amp <- ggplot(zy_metrics, aes(x = yr, y = amplitude)) +
  geom_line() +
  geom_point() +
  facet_wrap(~ ALT_zone, ncol = 1, scales = "free_y") +
  theme_minimal() +
  labs(
    title = "Annual IRG amplitude by elevation zone",
    x = "Year",
    y = "Amplitude (max monthly mean IRG - min monthly mean IRG)"
  )
print(p3_amp)

p3_peakm <- ggplot(zy_metrics, aes(x = yr, y = peak_month)) +
  geom_line() +
  geom_point() +
  facet_wrap(~ ALT_zone, ncol = 1) +
  theme_minimal() +
  scale_y_continuous(breaks = 1:12, limits = c(1, 12)) +
  labs(
    title = "Peak month of IRG by elevation zone (annual)",
    x = "Year",
    y = "Peak month (month of max monthly mean IRG)"
  )
print(p3_peakm)


# =============================================================================
# (Optional) 如果你要寫方法或補一句資料涵蓋，可以檢查每帶每年的樣本量
# =============================================================================
# zy_n <- dat %>%
#   group_by(yr, ALT_zone) %>%
#   summarise(n = n(), n_id = n_distinct(id), .groups = "drop")
# print(zy_n)

cat("\nDONE.\n")
# =============================================================================


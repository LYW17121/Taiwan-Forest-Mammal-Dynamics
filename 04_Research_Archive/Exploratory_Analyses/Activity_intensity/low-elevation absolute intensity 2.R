## =========================
## 0. 載入套件
## =========================
library(dplyr)
library(readr)
library(ggplot2)

## =========================
## 1. 讀入物種 × 年 × 海拔帶 表
## =========================
# 路徑依你的專案
base_path <- "R_2023-thesis/herbOI2015-2024"

in_file  <- file.path(
  base_path,
  "SpeciesYearZone_AltZones_AllSpecies_500m_bw5km.csv"
)

syz_raw <- read_csv(in_file, show_col_types = FALSE)

## =========================
## 2. 整理欄位與 ALT_zone 重新編碼為 E1–E5
## =========================
syz <- syz_raw %>%
  mutate(
    species = as.character(species),
    year    = as.integer(year),
    I_zone_all  = as.numeric(I_zone_all),
    I_total_all = as.numeric(I_total_all)
  ) %>%
  # ALT_zone 可能是舊字串或已經是 E1–E5，這裡一併處理
  mutate(
    ALT_zone = case_when(
      # 已經是 E1–E5 的情況 → 保留
      ALT_zone %in% c("E1", "E2", "E3", "E4", "E5") ~ ALT_zone,
      # 舊命名對應到新的 E1–E5
      ALT_zone == "urban_low" ~ "E1",   # < 300 m
      ALT_zone == "foothill"  ~ "E2",   # 300–800 m
      ALT_zone == "shallow"   ~ "E3",   # 800–1200 m
      ALT_zone == "mid_high"  ~ "E4",   # 1200–2000 m
      ALT_zone == "high_core" ~ "E5",   # ≥ 2000 m
      TRUE ~ NA_character_
    ),
    ALT_zone = factor(ALT_zone,
                      levels = c("E1", "E2", "E3", "E4", "E5"))
  )

# 確認一下（可選）
print(table(syz$ALT_zone, useNA = "ifany"))

## =========================
## 3. 對每個物種 × 海拔帶做
##    log(I_zone_all + 1) ~ year 的迴歸
## =========================

trend_absI <- syz %>%
  group_by(species, ALT_zone) %>%
  group_modify(~{
    df <- .x %>%
      filter(!is.na(ALT_zone),
             !is.na(I_zone_all),
             I_zone_all >= 0)
    
    # 樣本太少就不做模型
    if (nrow(df) < 3) {
      return(
        tibble(
          n         = nrow(df),
          intercept = NA_real_,
          slope     = NA_real_,
          p_value   = NA_real_,
          r2        = NA_real_
        )
      )
    }
    
    # 以 log(I_zone_all + 1) 平滑右偏
    m <- lm(log(I_zone_all + 1) ~ year, data = df)
    s <- summary(m)
    
    tibble(
      n         = nrow(df),
      intercept = unname(coef(m)[1]),
      slope     = unname(coef(m)[2]),                # 每年變化量（log 尺度）
      p_value   = s$coefficients["year", "Pr(>|t|)"],
      r2        = s$r.squared
    )
  }) %>%
  ungroup()

# 看一下結果
print(trend_absI)

## =========================
## 4. 輸出「絕對活動強度」的趨勢表
## =========================

out_trend_absI <- file.path(
  base_path,
  "SpeciesYearZone_Trend_AbsI_AllSpecies_500m_bw5km_E1E5.csv"
)

write_csv(trend_absI, out_trend_absI)

## =========================
## 5. 畫圖：六個物種 × 海拔帶的 I_zone_all 時序線
## =========================

# 為了讓尺度比較好看，用 log10 Y 軸
p_all <- syz %>%
  filter(!is.na(ALT_zone),
         !is.na(I_zone_all),
         I_zone_all > 0) %>%
  ggplot(aes(x = year, y = I_zone_all,
             colour = ALT_zone, group = ALT_zone)) +
  geom_line() +
  geom_point() +
  scale_y_log10() +
  facet_wrap(~ species, scales = "free_y") +
  theme_minimal() +
  labs(
    title  = "Absolute activity intensity (I_zone_all) by elevation zone (E1–E5)",
    y      = "I_zone_all (log10 scale)",
    x      = "Year",
    colour = "Elevation zone"
  )

print(p_all)

## =========================
## 6. 只看山羌 + 水鹿的低海拔（E1–E3）
## =========================

p_ms <- syz %>%
  filter(species %in% c("Muntjac", "Sambar"),
         ALT_zone %in% c("E1", "E2", "E3"),
         !is.na(I_zone_all),
         I_zone_all > 0) %>%
  ggplot(aes(x = year, y = I_zone_all,
             colour = ALT_zone, group = ALT_zone)) +
  geom_line() +
  geom_point() +
  scale_y_log10() +
  facet_wrap(~ species, scales = "free_y") +
  theme_minimal() +
  labs(
    title  = "Muntjac & Sambar: low-elevation absolute intensity (E1–E3)",
    y      = "I_zone_all (log10 scale)",
    x      = "Year",
    colour = "Elevation zone"
  )

print(p_ms)


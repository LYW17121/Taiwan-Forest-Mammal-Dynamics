## =========================
## 0. 載入套件
## =========================
library(dplyr)
library(readr)
library(ggplot2)

## =========================
## 1. 讀入物種 × 年 × 海拔帶 表
## =========================
# 路徑請依你的實際專案調整
base_path <- "R_2023-thesis/herbOI2015-2024"

in_file  <- file.path(
  base_path,
  "SpeciesYearZone_AltZones_AllSpecies_500m_bw5km.csv"
)

syz <- read_csv(in_file,
                show_col_types = FALSE)

# 確認欄位型別
syz <- syz %>%
  mutate(
    species    = as.character(species),
    year       = as.integer(year),
    ALT_zone   = factor(ALT_zone,
                        levels = c("urban_low", "foothill",
                                   "shallow", "mid_high", "high_core")),
    I_zone_all  = as.numeric(I_zone_all),
    I_total_all = as.numeric(I_total_all)
  )

# 如果有 NA 或 0 值，我們後面會在模型前處理

## =========================
## 2. 對每個物種 × 海拔帶做
##    log(I_zone_all + 1) ~ year 的迴歸
## =========================

trend_absI <- syz %>%
  group_by(species, ALT_zone) %>%
  group_modify(~{
    df <- .x %>%
      filter(!is.na(I_zone_all),
             I_zone_all >= 0)
    
    # 樣本太少就不做模型
    if (nrow(df) < 3) {
      return(
        tibble(
          n        = nrow(df),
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
      slope     = unname(coef(m)[2]),              # 每年變化量（log 尺度）
      p_value   = s$coefficients["year", "Pr(>|t|)"],
      r2        = s$r.squared
    )
  }) %>%
  ungroup()

# 看一下結果
print(trend_absI)

## =========================
## 3. 輸出「絕對活動強度」的趨勢表
## =========================

out_trend_absI <- file.path(
  base_path,
  "SpeciesYearZone_Trend_AbsI_AllSpecies_500m_bw5km.csv"
)

write_csv(trend_absI, out_trend_absI)

## =========================
## 4. 畫圖：六個物種 × 海拔帶的 I_zone_all 時序線
## =========================

# 為了讓尺度比較好看，用 log10 Y 軸
p_all <- syz %>%
  filter(!is.na(I_zone_all),
         I_zone_all > 0) %>%
  ggplot(aes(x = year, y = I_zone_all,
             colour = ALT_zone, group = ALT_zone)) +
  geom_line() +
  geom_point() +
  scale_y_log10() +
  facet_wrap(~ species, scales = "free_y") +
  theme_minimal() +
  labs(
    title = "Absolute activity intensity (I_zone_all) by elevation zone",
    y = "I_zone_all (log10 scale)",
    x = "Year",
    colour = "ALT_zone"
  )

print(p_all)

## =========================
## 5. 如果想只看某幾個海拔帶或物種
##    （例如：Muntjac + Sambar 的 urban_low / foothill / shallow）
## =========================

p_ms <- syz %>%
  filter(species %in% c("Muntjac", "Sambar"),
         ALT_zone %in% c("urban_low", "foothill", "shallow","mid_high","high_core"),
         I_zone_all > 0) %>%
  ggplot(aes(x = year, y = I_zone_all,
             colour = ALT_zone, group = ALT_zone)) +
  geom_line() +
  geom_point() +
  scale_y_log10() +
  facet_wrap(~ species, scales = "free_y") +
  theme_minimal() +
  labs(
    title = "Muntjac & Sambar: low-elevation absolute intensity",
    y = "I_zone_all (log10 scale)",
    x = "Year",
    colour = "ALT_zone"
  )

print(p_ms)

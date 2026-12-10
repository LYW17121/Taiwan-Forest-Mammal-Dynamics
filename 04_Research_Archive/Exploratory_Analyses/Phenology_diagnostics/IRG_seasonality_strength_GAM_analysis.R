# ---- Packages ----
library(readr); library(dplyr); library(lubridate); library(tidyr)
library(ggplot2); library(mgcv)

# ---- Load ----
df <- read_csv("R_IRG/Sambar_CTs_test/Sambar_IRG_full_table_altitude.csv")

# ---- Choose IRG column (可改成 "scaled") ----
value_col <- "irg"

df1 <- df %>%
  rename(value = !!value_col) %>%
  mutate(date  = ymd(paste0(yr, "-01-01")) + days(DayOfYear - 1L),
         month = month(date))

# ---- (1) 以「月」彙整 IRG（sum 或 mean 擇一；整個專案保持一致）----
irg_month <- df1 %>%
  group_by(id, yr, month) %>%
  summarise(irg_m = sum(pmax(value, 0), na.rm = TRUE), .groups = "drop")

# ---- (2) 只保留 12 個月完整的 site×year（避免把缺測當 0）----
irg_complete <- irg_month %>%
  group_by(id, yr) %>%
  complete(month = 1:12, fill = list(irg_m = NA_real_)) %>%
  filter(!any(is.na(irg_m))) %>%
  ungroup()

# ---- (3) 熵 H（bits）、標準化熵 Hnorm、集中度 D、年內振幅 R、S = D * (R / Rmax) ----
# Rmax 用 95th 百分位數，更抗極端值；若要理論最大，用 max( )。
Rmax_global <- irg_complete %>%
  group_by(id, yr) %>%
  summarise(R = max(irg_m) - min(irg_m), .groups="drop") %>%
  summarise(Rmax = quantile(R, 0.95, na.rm=TRUE)) %>% pull(Rmax)

irg_feat <- irg_complete %>%
  group_by(id, yr) %>%
  mutate(p = irg_m / sum(irg_m)) %>%
  summarise(
    H_bits = -sum(ifelse(p > 0, p * log2(p), 0)),
    Hmax   = log2(12),
    Hnorm  = H_bits / Hmax,
    D_IRG  = 1 - Hnorm,
    Meff   = 2^H_bits,
    R      = max(irg_m) - min(irg_m),
    S_IRG  = D_IRG * pmin(R / Rmax_global, 1)  # clipped to [0,1]
  ) %>% ungroup()

# 接回 altitude（以 id 的第一筆為準）
alt_tbl <- df %>% group_by(id) %>% summarise(altitude = first(altitude), .groups="drop")
irg_feat <- irg_feat %>% left_join(alt_tbl, by = "id")

# ---- (4) 快速視覺化 ----
ggplot(irg_feat, aes(S_IRG)) +
  geom_histogram(binwidth = 0.05, boundary = 0) +
  labs(title = "IRG Seasonality S 分布", x = "S_IRG = D * (R/Rmax)", y = "Count")

ggplot(irg_feat, aes(altitude, S_IRG)) +
  geom_point(alpha=.5) + geom_smooth(method="lm", se=TRUE) +
  labs(title = "Altitude vs IRG Seasonality (S)", x = "Altitude (m)", y = "S_IRG")

# ---- (5) GAM（允許非線性），只用 altitude；之後可加棲地等共變數 ----
m_gam <- gam(S_IRG ~ s(altitude, k=5), data = irg_feat, method = "REML")
summary(m_gam)     # 檢視 EDF、p-value、R^2
plot(m_gam, shade=TRUE, pages=1)

# ---- (6) 殘差檢查 ----
par(mfrow=c(1,2)); gam.check(m_gam); par(mfrow=c(1,1))

# ---- (7)（可選）若資料裡有經緯度欄位 lon/lat，可加空間平滑與 Moran's I ----
if (all(c("lon","lat") %in% names(df))) {
  # 先做 site 座標表
  coords <- df %>% group_by(id) %>% summarise(lon=first(lon), lat=first(lat), .groups="drop")
  irg_feat <- irg_feat %>% left_join(coords, by="id")
  
  m_gam_sp <- gam(S_IRG ~ s(altitude, k=5) + s(lon, lat, bs="gp", k=50),
                  data = irg_feat, method="REML")
  summary(m_gam_sp); plot(m_gam_sp, pages=1, shade=TRUE)
  
  # Moran's I on residuals（k-NN = 10）
  library(spdep)
  nb  <- knn2nb(knearneigh(as.matrix(irg_feat[,c("lon","lat")]), k=10))
  lw  <- nb2listw(nb, style="W")
  mor <- moran.test(residuals(m_gam_sp), lw)
  print(mor)
}

# 只看重點欄位，依 S_IRG 由大到小
irg_feat %>%
  dplyr::select(id, yr, H_bits, Hnorm, D_IRG, Meff, R, S_IRG, altitude) %>%
  dplyr::arrange(dplyr::desc(S_IRG)) %>%
  print(n = 30, width = Inf)   # 顯示前 30 列

# 快速總覽
dplyr::glimpse(irg_feat)
summary(irg_feat$S_IRG)
summary(irg_feat$D_IRG)


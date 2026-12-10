# =========================
# Wrap ΔDOY into circular distance
# =========================

# English comments as requested
wrap_doy_diff <- function(d, year = NULL){
  # Wrap day-of-year difference into [-half_year, +half_year]
  # Supports leap years if 'year' is provided.
  d <- as.numeric(d)
  if (is.null(year)) {
    # Default to 365-day year
    n <- 365
    half <- floor(n / 2)  # 182
    return(((d + half) %% n) - half)
  } else {
    year <- as.integer(year)
    is_leap <- (year %% 4 == 0 & year %% 100 != 0) | (year %% 400 == 0)
    n <- ifelse(is_leap, 366, 365)
    half <- floor(n / 2)  # 183 for 366, 182 for 365
    return(((d + half) %% n) - half)
  }
}

# Make wrapped delta (recommended: use year-aware version)
peak_irg <- peak_irg %>%
  mutate(
    delta_DOY_wrap = if ("delta_DOY" %in% names(peak_irg)) wrap_doy_diff(delta_DOY, yr) else NA_real_
  )

# Quick check
cat("\n[INFO] delta_DOY_wrap summary:\n")
print(summary(peak_irg$delta_DOY_wrap))

# =========================
# Replot with wrapped delta
# =========================

# 1) Wrapped ΔDOY vs altitude
p2w <- ggplot(peak_irg, aes(x = altitude, y = delta_DOY_wrap)) +
  geom_point(alpha = 0.5) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_smooth(method = "lm", se = TRUE) +
  theme_minimal() +
  labs(x = "Altitude (m)", y = "ΔDOY_wrap (RAI - IRG)", title = "Synchrony (ΔDOY_wrap) vs altitude")
print(p2w)

# 2) Wrapped ΔDOY by altitude zone
p3w <- ggplot(peak_irg, aes(x = ALT_zone, y = delta_DOY_wrap)) +
  geom_boxplot(outlier.alpha = 0.3) +
  geom_hline(yintercept = 0, linetype = 2) +
  theme_minimal() +
  labs(x = "Altitude zone", y = "ΔDOY_wrap (RAI - IRG)", title = "Synchrony (ΔDOY_wrap) by altitude zone")
print(p3w)

# 3) Simple LM output (optional)
m_wrap <- lm(delta_DOY_wrap ~ altitude, data = peak_irg)
cat("\n[INFO] lm(delta_DOY_wrap ~ altitude):\n")
print(summary(m_wrap))
# =============================================================================
# Script name:
#   TS1_wrap_deltaDOY_and_replot_v0.R
#
# 中文說明（白話、但盡量不囉嗦）：
# 你的主題是比較「草食獸活動峰值（RAI peak）」和「植被綠化速率峰值（IRG peak）」的時間差，
# 常用的指標是 ΔDOY = (RAI peak DOY) - (IRG peak DOY)。
#
# 但 DOY 是一年循環的（1~365/366），所以 ΔDOY 會有一個經典問題：
# 例如 IRG peak 在 12/30（DOY 很大），RAI peak 在 1/05（DOY 很小），
# 直算 ΔDOY 會變成很大的負值或正值，看起來像差很多天，
# 但其實只是跨年而已，真正的差距可能只有幾天。
#
# 這份腳本的目的，就是把 ΔDOY 變成「循環距離」：
# 把所有差值重新包回到「最短距離」的範圍：
#   [-182, +182]（一般年）或 [-183, +183]（閏年）
# 這樣跨年的情況就不會被誤判成差了 300 多天。
#
# 然後你會做三件事：
# 1) 建立 delta_DOY_wrap（包起來後的 ΔDOY）
# 2) 用 delta_DOY_wrap 重畫：與海拔的散點 + 線性趨勢
# 3) 用 delta_DOY_wrap 重畫：海拔帶（ALT_zone）箱型圖
# 4) （可選）跑一個很簡單的 lm：delta_DOY_wrap ~ altitude
#
# 重要備註（關於進度/版本）：
# - 這段做法是「早期常見的快速修正」，用來避免跨年造成的假大差距。
# - 你目前的主線分析其實已經往更完整的年尺度/分層（海拔帶、植群帶、grid）和
#   更正式的模型（例如 GLMM、或以 peak / synchrony 指標做階層分析）在走。
# - 所以這段腳本比較像「資料前處理 + exploratory plot（探索性視覺化）」。
#   如果你後來改用更完整的 circular statistics（例如 sin/cos 轉換）或用年內相位方法，
#   這個版本可能就不是最新的核心做法，但它仍然很適合當 sanity check。
#
# 這份腳本假設你已經有一個資料框 peak_irg，至少包含：
# - delta_DOY：原始的 ΔDOY（RAI - IRG）
# - yr：年份（用來判斷閏年；若沒有 yr 也能跑，只是固定當 365 天）
# - altitude：海拔（m）
# - ALT_zone：海拔帶（例如 E1~E5）
#
# =============================================================================


# =========================
# Part A) Wrap ΔDOY into circular distance
# =========================

# English comments as requested
wrap_doy_diff <- function(d, year = NULL){
  # Wrap day-of-year difference into [-half_year, +half_year]
  # Supports leap years if 'year' is provided.
  d <- as.numeric(d)
  if (is.null(year)) {
    # Default to 365-day year
    n <- 365
    half <- floor(n / 2)  # 182
    return(((d + half) %% n) - half)
  } else {
    year <- as.integer(year)
    is_leap <- (year %% 4 == 0 & year %% 100 != 0) | (year %% 400 == 0)
    n <- ifelse(is_leap, 366, 365)
    half <- floor(n / 2)  # 183 for 366, 182 for 365
    return(((d + half) %% n) - half)
  }
}

# Make wrapped delta (recommended: use year-aware version)
# - 如果 peak_irg 沒有 delta_DOY 這欄，就先給 NA（避免整段爆炸）
peak_irg <- peak_irg %>%
  mutate(
    delta_DOY_wrap = if ("delta_DOY" %in% names(peak_irg)) wrap_doy_diff(delta_DOY, yr) else NA_real_
  )

# Quick check: 看一下包起來後的範圍是否合理（應該落在約 -183~+183）
cat("\n[INFO] delta_DOY_wrap summary:\n")
print(summary(peak_irg$delta_DOY_wrap))


# =========================
# Part B) Replot with wrapped delta (exploratory plots)
# =========================

# 1) Wrapped ΔDOY vs altitude
# - 目的是快速看：海拔越高，ΔDOY_wrap 是否更接近 0（更同步）或偏正/偏負（有系統延遲）
p2w <- ggplot(peak_irg, aes(x = altitude, y = delta_DOY_wrap)) +
  geom_point(alpha = 0.5) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_smooth(method = "lm", se = TRUE) +
  theme_minimal() +
  labs(
    x = "Altitude (m)",
    y = "ΔDOY_wrap (RAI - IRG)",
    title = "Synchrony (ΔDOY_wrap) vs altitude"
  )
print(p2w)

# 2) Wrapped ΔDOY by altitude zone
# - 目的是快速看：不同海拔帶的同步程度分布（是否某一帶更接近 0、或變異更大）
p3w <- ggplot(peak_irg, aes(x = ALT_zone, y = delta_DOY_wrap)) +
  geom_boxplot(outlier.alpha = 0.3) +
  geom_hline(yintercept = 0, linetype = 2) +
  theme_minimal() +
  labs(
    x = "Altitude zone",
    y = "ΔDOY_wrap (RAI - IRG)",
    title = "Synchrony (ΔDOY_wrap) by altitude zone"
  )
print(p3w)

# 3) Simple LM output (optional)
# - 這只是很粗的線性關係檢查，不代表你正式模型的結論
m_wrap <- lm(delta_DOY_wrap ~ altitude, data = peak_irg)
cat("\n[INFO] lm(delta_DOY_wrap ~ altitude):\n")
print(summary(m_wrap))


# =========================
# End of script
# =========================
# 你跑完後最該檢查的東西其實只有兩個：
# 1) summary(delta_DOY_wrap) 的範圍是否合理（不要出現 300、-400 這種怪值）
# 2) 圖上多數點是否集中在 0 附近、以及是否出現隨海拔的系統性偏移
# =============================================================================


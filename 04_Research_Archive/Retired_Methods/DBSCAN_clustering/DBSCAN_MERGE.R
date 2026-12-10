library(readxl)
library(dplyr)
library(tidyr)
library(writexl)

base_path <- "R_2023-thesis/herbOI2015-2024"

species_vec <- c("Sambar", "Muntjac", "WildBoar",
                 "Goat", "Macaque", "BlackBear")

## 1. 讀六個物種檔案（DBSCAN 版），加上 species 欄位，合併成一個表 ----

oi_list <- lapply(species_vec, function(sp) {
  in_file <- file.path(base_path, paste0(sp, "OI2015-2024DBSCAN.xlsx"))
  df <- read_excel(in_file)
  df$species <- sp
  df
})

oi_all <- bind_rows(oi_list)

# 看一下欄位名稱確認前7欄是 meta，後面是年月
print(names(oi_all)[1:15])

## 2. 明確定義年月欄位（避免 regex 抓錯）----

# 根據你說的：前面幾個欄位是
# COUNTRY, SITE, CID, AREA, ALT, X, Y, 然後才是 OI
# DBSCANXY 是我們自己加在最後，所以先列出「非年月」欄：

meta_cols <- c("COUNTRY", "SITE", "CID", "AREA", "ALT", "X", "Y",
               "DBSCANXY", "species")

month_cols <- setdiff(names(oi_all), meta_cols)

# 檢查一下我們認定的年月欄位
message("Detected ", length(month_cols), " month columns: ",
        paste(head(month_cols), collapse = ", "), " ...")

# 如果這裡印出來的不是你預期的年月欄名，記得跟我說，我再幫你調

## 3. long format + 確保 OI 是 numeric ----

oi_long <- oi_all %>%
  pivot_longer(
    cols      = all_of(month_cols),
    names_to  = "ym",
    values_to = "OI_raw"
  ) %>%
  mutate(
    # 強制轉 numeric，避免字串 / 混合型態
    OI   = as.numeric(OI_raw),
    year = suppressWarnings(as.integer(substr(ym, 1, 4)))
  )

# 簡單檢查一下 OI 的 summary
print(summary(oi_long$OI))

## 4. group_by 做 annual_OI / n_month / pres ----

site_year_all <- oi_long %>%
  group_by(
    species,
    COUNTRY, SITE, CID, AREA, ALT, X, Y, DBSCANXY,
    year
  ) %>%
  summarise(
    annual_OI = mean(OI, na.rm = TRUE),
    n_month   = sum(!is.na(OI)),
    .groups   = "drop"
  ) %>%
  mutate(
    # 如果該年所有月份都是 NA，mean(..., na.rm=TRUE) 會變 NaN → 改成 NA
    annual_OI = ifelse(is.nan(annual_OI), NA_real_, annual_OI),
    pres      = as.integer(!is.na(annual_OI) & annual_OI > 0)
  )

# 再檢查一下 annual_OI 的分佈
print(summary(site_year_all$annual_OI))
table(site_year_all$pres, useNA = "ifany")

## 5. 存成一個新的 site_year 檔案 ----

out_sy_file <- file.path(base_path, "AllSpecies_site_year_OI2015-2024DBSCAN.xlsx")
write_xlsx(site_year_all, path = out_sy_file)
message("Saved site_year table: ", out_sy_file)
head(site_year_all, 20)

# =============================================================================
# 合併六物種「DBSCAN 版」月資料 → 轉 long format → 計算 site-year 年度指標
#
# 這支腳本在做的事（白話到很累也看得懂）：
# 你手上有 6 個物種的相機資料檔（都已經加上 DBSCANXY 分群欄位），
# 每個檔案是「一列 = 一台相機」，後面很多欄位是每個月的 OI 值（例如 2015-01、2015-02…）。
#
# 但你後續分析（例如做 GLMM、做空間平滑、做年度比較）通常更需要「年度資料」：
# 也就是把每台相機在每一年，整理成一筆資料（site-year）。
#
# 所以這支腳本做三件核心工作：
# 1) 讀入六個物種的 DBSCAN 檔案，全部合併成一張大表（加上 species 欄）
# 2) 明確指定「哪些欄是 meta、哪些欄是月份」，把 wide 月表轉成 long 月表
# 3) 以「物種 × 相機(CID) × 年份(year)」為單位，計算年度平均 OI、觀測月份數、是否出現(pres)
#
# 最後輸出一個新的年度資料檔：
#   AllSpecies_site_year_OI2015-2024DBSCAN.xlsx
#
# 這個輸出檔每一列代表：
#   一個物種 × 一台相機 × 一年
# 並包含：
#   annual_OI（年度平均 OI）、n_month（該年有資料的月份數）、pres（是否>0）
#
# -----------------------------------------------------------------------------
# 一、輸入檔案與你要處理的物種
# -----------------------------------------------------------------------------
# base_path：所有檔案所在資料夾
# species_vec：你要合併的六個物種檔名前綴
#
# 你會讀入這 6 個檔案（每個都應該已經有 DBSCANXY 欄位）：
# - SambarOI2015-2024DBSCAN.xlsx
# - MuntjacOI2015-2024DBSCAN.xlsx
# - WildBoarOI2015-2024DBSCAN.xlsx
# - GoatOI2015-2024DBSCAN.xlsx
# - MacaqueOI2015-2024DBSCAN.xlsx
# - BlackBearOI2015-2024DBSCAN.xlsx
#
# -----------------------------------------------------------------------------
# 二、Step 1：讀六個檔案 + 加 species 欄 + 合併
# -----------------------------------------------------------------------------
# oi_list <- lapply(species_vec, function(sp) {...})
# 對每個物種：
# - 讀入 Excel
# - 新增一個欄位 df$species <- sp（用來標示這列是哪個物種）
#
# oi_all <- bind_rows(oi_list)
# 把六個物種資料疊在一起，變一張大表。
#
# print(names(oi_all)[1:15])
# 只是讓你快速確認欄位是否看起來正常（特別是 meta 欄和月份欄）。
#
# -----------------------------------------------------------------------------
# 三、Step 2：明確定義「meta 欄」與「月份欄」
# -----------------------------------------------------------------------------
# 你不想用 regex 猜月份欄（怕抓錯），所以改用「排除法」：
# 先列出你確定不是月份的欄位 meta_cols，
# 再用 setdiff() 把剩下的欄位都當成 month_cols。
#
# meta_cols = c("COUNTRY","SITE","CID","AREA","ALT","X","Y","DBSCANXY","species")
#
# month_cols <- setdiff(names(oi_all), meta_cols)
# 代表：除了 meta_cols 之外的所有欄位，都當作月份欄。
#
# message(...) 會印出：
# - 你抓到多少個月份欄位
# - 前幾個月份欄名長什麼樣
#
# 這一步的目的很單純：
# 你要確保 month_cols 真的是像 2015-01、2015-02 這種欄，
# 而不是把奇怪的欄也誤當成月份（例如多出來的備註欄）。
#
# -----------------------------------------------------------------------------
# 四、Step 3：wide → long（把每個月欄位「拉長」成一列一列）
# -----------------------------------------------------------------------------
# oi_long <- oi_all %>% pivot_longer(...)
#
# pivot_longer 之後，每一列會變成：
# - meta 欄（COUNTRY, SITE, CID, ALT... DBSCANXY, species）
# - ym：月份欄名（例如 "2018-07"）
# - OI_raw：該月份的原始值（可能是數字，也可能是字串）
#
# mutate(
#   OI = as.numeric(OI_raw),
#   year = as.integer(substr(ym, 1, 4))
# )
#
# 這裡做兩件非常重要的事：
# 1) 把 OI_raw 強制轉成 numeric（避免 Excel 讀進來變成文字）
#    如果遇到不能轉的東西，就會變 NA。
# 2) 從 ym 的前四個字抓出年份 year（例如 "2018-07" → 2018）
#
# print(summary(oi_long$OI))
# 讓你快速看看 OI 的分布是否合理（例如是否大多是 0、是否 NA 太多）。
#
# -----------------------------------------------------------------------------
# 五、Step 4：以 site-year 為單位，計算年度指標
# -----------------------------------------------------------------------------
# site_year_all <- oi_long %>%
#   group_by(species, COUNTRY, SITE, CID, AREA, ALT, X, Y, DBSCANXY, year) %>%
#   summarise(...)
#
# 這一步的直白意思：
# 你把同一個「物種 × 相機 × 年份」底下的 12 個月資料收集起來，
# 然後算出年度摘要。
#
# 你算了兩個主要年度量：
# - annual_OI = mean(OI, na.rm = TRUE)
#   → 該年所有有資料月份的 OI 平均
# - n_month = sum(!is.na(OI))
#   → 該年有資料的月份數（effort 的最直覺版本）
#
# 接著你再做：
# - annual_OI = ifelse(is.nan(annual_OI), NA_real_, annual_OI)
#   因為如果那一年 12 個月全部都是 NA，
#   mean(..., na.rm=TRUE) 會變 NaN（不是 NA），你把它修正回 NA。
#
# - pres = as.integer(!is.na(annual_OI) & annual_OI > 0)
#   pres 是「是否出現」的粗指標：
#   如果 annual_OI > 0 → pres = 1
#   如果 annual_OI 是 NA 或 0 → pres = 0
#
# 重要提醒（避免未來自己誤讀）：
# pres=0 不一定代表「真的不存在」，
# 也可能是「該年沒有資料」導致 annual_OI=NA，最後 pres 被設成 0。
# 你如果要區分「0」和「缺資料」，要再另外做一個旗標（例如 has_data = n_month>0）。
#
# -----------------------------------------------------------------------------
# 六、Step 5：輸出年度資料檔
# -----------------------------------------------------------------------------
# out_sy_file = "AllSpecies_site_year_OI2015-2024DBSCAN.xlsx"
# write_xlsx(site_year_all, path = out_sy_file)
# 把年度資料存成 Excel，方便之後直接讀來做分析。
#
# head(site_year_all, 20)
# 只是讓你快速看一下輸出長相是否正確。
#
# -----------------------------------------------------------------------------
# 七、這份腳本最常出問題的地方（最直白提醒）
# -----------------------------------------------------------------------------
# 1) month_cols 會把「所有非 meta 欄」都當月份欄。
#    如果你的原始 Excel 裡多了一些非月份的欄（例如 Notes、tag），
#    它也會被當作月份欄 → 會造成 year 抓錯、OI 轉 numeric 變 NA 一堆。
#    所以你一定要看 message 印出來的 month_cols 前幾個欄名是否合理。
#
# 2) annual_OI 用 mean(OI)：
#    如果你真正想要的是年度總量（sum）或年度最大值（max），
#    這裡要改。你現在寫的是「平均」。
#
# 3) pres 的定義依賴 annual_OI > 0：
#    這個定義適合做「有無活動」的粗分類，
#    但如果你後面要做 occupancy 或 detection/effort 討論，
#    建議同時保留 n_month（你已保留）並考慮把 NA 明確分開處理。
# =============================================================================

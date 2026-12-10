## ============================================================
## TOTAL effort from AllSpeciesOI2015-2024DBSCAN.xlsx
## (species-agnostic effort)
## ============================================================

## 0) Packages
pkgs <- c("readxl","dplyr","tidyr","stringr","tibble","purrr")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

## 1) Paths
base_path <- "R_2023-thesis/herbOI2015-2024"
allsp_xlsx <- file.path(base_path, "AllSpeciesOI2015-2024DBSCAN.xlsx")
stopifnot(file.exists(allsp_xlsx))

## 2) Helpers
pick_col <- function(nms, candidates){
  hit <- candidates[tolower(candidates) %in% tolower(nms)]
  if (length(hit) == 0) return(NA_character_)
  # return the real column name in nms (preserve case)
  real <- nms[tolower(nms) == tolower(hit[1])][1]
  real
}

detect_month_cols <- function(nms){
  # Accept YYYY-MM, YYYY_MM, YYYY.MM
  nms[stringr::str_detect(nms, "^\\d{4}[-_.]\\d{2}$")]
}

## 3) Read the first sheet (most common)
all_raw <- readxl::read_excel(allsp_xlsx, sheet = 1)
all_raw <- as.data.frame(all_raw)  # keep things simple
nms <- names(all_raw)

cid_col <- pick_col(nms, c("CID","cid","CameraID","camera_id"))
alt_col <- pick_col(nms, c("ALT","alt","Elevation","elev","elevation"))
sp_col  <- pick_col(nms, c("species","Species","SP","sp"))

if (is.na(cid_col) || is.na(alt_col)) {
  stop("Cannot find required columns. Need CID and ALT in AllSpecies file.\n",
       "Detected columns: ", paste(nms, collapse = ", "))
}

month_cols <- detect_month_cols(nms)
if (length(month_cols) == 0) stop("No YYYY-MM style month columns detected in AllSpecies file.")

## 4) Wide -> long
all_long <- all_raw %>%
  dplyr::mutate(
    CID = as.character(.data[[cid_col]]),
    ALT = suppressWarnings(as.numeric(.data[[alt_col]])),
    species = if (!is.na(sp_col)) as.character(.data[[sp_col]]) else NA_character_
  ) %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(month_cols),
    names_to = "ym",
    values_to = "OI_raw"
  ) %>%
  dplyr::mutate(
    ym = stringr::str_replace_all(ym, "[-_.]", "-"),
    year  = as.integer(stringr::str_sub(ym, 1, 4)),
    month = as.integer(stringr::str_sub(ym, 6, 7)),
    OI_chr = as.character(OI_raw),
    OI_chr = dplyr::na_if(OI_chr, "-"),
    OI_chr = dplyr::na_if(OI_chr, ""),
    OI_chr = dplyr::na_if(OI_chr, "NA"),
    OI     = suppressWarnings(as.numeric(OI_chr)),
    is_obs = !is.na(OI),
    ALT_zone = dplyr::case_when(
      is.na(ALT) ~ NA_character_,
      ALT < 300  ~ "E1",
      ALT < 800  ~ "E2",
      ALT < 1200 ~ "E3",
      ALT < 2000 ~ "E4",
      TRUE       ~ "E5"
    ),
    ALT_zone = factor(ALT_zone, levels = c("E1","E2","E3","E4","E5"))
  ) %>%
  dplyr::filter(!is.na(CID), !is.na(year), !is.na(month), !is.na(ALT_zone))

## 5) KEY: camera-month observed? (species-agnostic)
## If ANY species has non-NA in that CID-year-month -> obs_any = TRUE
cam_month_obs <- all_long %>%
  dplyr::group_by(CID, year, month, ALT_zone) %>%
  dplyr::summarise(
    obs_any = any(is_obs),
    .groups = "drop"
  )

## 6) Annual effort per CID-year (total months observed)
effort_cam_year <- cam_month_obs %>%
  dplyr::group_by(CID, year, ALT_zone) %>%
  dplyr::summarise(
    months_obs_total = sum(obs_any),
    .groups = "drop"
  ) %>%
  dplyr::filter(months_obs_total > 0)

## 7) Zone-year total effort
total_effort_zy <- effort_cam_year %>%
  dplyr::group_by(year, ALT_zone) %>%
  dplyr::summarise(
    tot_eff_cam_year   = dplyr::n(),                    # number of CID-year with any effort
    tot_eff_months_obs = sum(months_obs_total),         # total observed months
    tot_n_cam          = dplyr::n_distinct(CID),         # distinct cameras
    .groups = "drop"
  )

cat("\n[INFO] total_effort_zy (head):\n")
print(head(total_effort_zy, 10))

## ============================================================
## JOIN total effort back to syz2 and build total-effort rates
## (Assumes syz2 already exists from your v3.1 script)
## ============================================================
stopifnot(exists("syz2"))
stopifnot(all(c("species","year","ALT_zone","I_zone_all") %in% names(syz2)))

syz_total <- syz2 %>%
  dplyr::left_join(total_effort_zy, by = c("year","ALT_zone")) %>%
  dplyr::mutate(
    I_rate_total_months = dplyr::if_else(
      !is.na(tot_eff_months_obs) & tot_eff_months_obs > 0,
      I_zone_all / tot_eff_months_obs,
      NA_real_
    )
  )

cat("\n[INFO] % non-NA total effort in syz_total:\n")
print(syz_total %>% dplyr::summarise(pct_total_eff_nonNA = mean(!is.na(tot_eff_months_obs)) * 100))

## ============================================================
## OPTIONAL: compare Muntjac (species-effort vs total-effort)
## Requires you still have trend_rateI_months / trend_adjI_months
## from your v3.1 run in the environment
## ============================================================

fit_lm_extract <- function(dat, formula, slope_term = "year_c") {
  if (dplyr::n_distinct(dat$year_c) < 3) {
    return(tibble::tibble(
      n_year = dplyr::n_distinct(dat$year_c),
      intercept = NA_real_, slope = NA_real_, p_value = NA_real_, r2 = NA_real_
    ))
  }
  m <- stats::lm(formula, data = dat)
  s <- summary(m)
  tibble::tibble(
    n_year = dplyr::n_distinct(dat$year_c),
    intercept = unname(coef(m)[1]),
    slope = unname(coef(m)[slope_term]),
    p_value = s$coefficients[slope_term, "Pr(>|t|)"],
    r2 = s$r.squared
  )
}

min_year <- min(syz_total$year, na.rm = TRUE)
syz_total <- syz_total %>% dplyr::mutate(year_c = year - min_year)

trend_rate_total_months <- syz_total %>%
  dplyr::filter(!is.na(I_rate_total_months), I_rate_total_months >= 0) %>%
  dplyr::group_by(species, ALT_zone) %>%
  tidyr::nest() %>%
  dplyr::mutate(res = purrr::map(data, ~fit_lm_extract(.x, log1p(I_rate_total_months) ~ year_c))) %>%
  dplyr::select(-data) %>%
  tidyr::unnest(res) %>%
  dplyr::mutate(model = "RateI_total_months") %>%
  dplyr::ungroup()

trend_adj_total_months <- syz_total %>%
  dplyr::filter(!is.na(I_zone_all), I_zone_all >= 0,
                !is.na(tot_eff_months_obs), tot_eff_months_obs > 0) %>%
  dplyr::group_by(species, ALT_zone) %>%
  tidyr::nest() %>%
  dplyr::mutate(res = purrr::map(
    data, ~fit_lm_extract(.x, log1p(I_zone_all) ~ year_c + log1p(tot_eff_months_obs))
  )) %>%
  dplyr::select(-data) %>%
  tidyr::unnest(res) %>%
  dplyr::mutate(model = "AdjI_total_months") %>%
  dplyr::ungroup()

if (exists("trend_rateI_months") && exists("trend_adjI_months")) {
  m_species <- dplyr::bind_rows(trend_rateI_months, trend_adjI_months) %>%
    dplyr::filter(species == "Muntjac") %>%
    dplyr::select(ALT_zone, model, slope, p_value)
  
  m_total <- dplyr::bind_rows(trend_rate_total_months, trend_adj_total_months) %>%
    dplyr::filter(species == "Muntjac") %>%
    dplyr::select(ALT_zone, model, slope, p_value)
  
  m_comp_total <- dplyr::bind_rows(m_species, m_total) %>%
    tidyr::pivot_wider(names_from = model, values_from = c(slope, p_value)) %>%
    dplyr::arrange(ALT_zone)
  
  cat("\n[COMPARE] Muntjac: species-effort vs total-effort\n")
  print(m_comp_total)
} else {
  cat("\n[WARN] trend_rateI_months / trend_adjI_months not found. Only total-effort trends computed.\n")
  cat("\n[INFO] Muntjac total-effort trends:\n")
  print(dplyr::bind_rows(trend_rate_total_months, trend_adj_total_months) %>%
          dplyr::filter(species == "Muntjac") %>%
          dplyr::select(ALT_zone, model, slope, p_value, r2, n_year) %>%
          dplyr::arrange(ALT_zone, model))
}

cat("\nDONE.\n")

print(m_comp_total, width = Inf)
# =============================================================================
# TOTAL effort from AllSpeciesOI2015-2024DBSCAN.xlsx（species-agnostic effort）
#
# 這支腳本在做的事很單純：用「全物種」資料判斷相機是否有運作，重建每個海拔帶×年份的監測量（effort），
# 再把這個 effort 合併回 syz2（你的 v3.1 彙總表），產生「用 total-effort 校正後」的強度指標與趨勢比較。
#
# 為什麼要做 total-effort？
# 因為物種別 effort（只用水鹿/山羌原始月表）會讓很多物種沒有 effort 值（NA），覆蓋率不高。
# total-effort 的想法是：不管哪個物種，只要該相機該月任何一個物種有非 NA 值，就代表相機那個月「有運作」。
# 這樣幾乎所有物種都能拿到同一套 effort 代理值，方便後續做 effort 校正與趨勢判讀。
#
# -----------------------------------------------------------------------------
# 一、輸入資料與你需要記得的欄位
# -----------------------------------------------------------------------------
# 1) AllSpeciesOI2015-2024DBSCAN.xlsx（本腳本讀取）
#    必要欄位：
#    - CID：相機代碼
#    - ALT：海拔（m）
#    - YYYY-MM（月欄位；如 2015-01、2015_01、2015.01 都可）
#    可能有 species 欄位，但這裡不靠它做 effort（只要任何物種有值即可）
#
# 2) syz2（環境中必須先存在；由你 v3.1 腳本建立）
#    必要欄位：
#    - species, year, ALT_zone, I_zone_all
#    這裡的 ALT_zone 應該已經是 E1–E5。
#
# -----------------------------------------------------------------------------
# 二、海拔分帶（ALT_zone）定義（跟前面 v3.1 一樣）
# -----------------------------------------------------------------------------
# 用 ALT 直接切五帶，讓 AllSpecies 的資料也能對應到 E1–E5：
# - E1：< 300
# - E2：300–800
# - E3：800–1200
# - E4：1200–2000
# - E5：≥ 2000
#
# -----------------------------------------------------------------------------
# 三、effort 的核心定義（全物種、最白話版本）
# -----------------------------------------------------------------------------
# 1) 先把 AllSpecies wide（月欄位很多）轉成 long（每列 = CID × 年 × 月）
# 2) 對每一列定義：
#    is_obs = 這格 OI 不是 NA（表示該月該物種「有資料」）
# 3) 再把同一個 CID-year-month（同一台相機同一年同一個月）彙整成：
#    obs_any = 只要「任何物種」在那個 CID-year-month 有 is_obs=TRUE，就算該相機該月有運作
#    （也就是 any(is_obs)）
#
# 直覺：我不在乎那個月拍到哪個物種，只在乎相機到底有沒有在跑、有沒有產生有效資料。
#
# -----------------------------------------------------------------------------
# 四、effort 的三個層級（你看到的三個表）
# -----------------------------------------------------------------------------
# (A) cam_month_obs（CID-year-month 層級）
#     欄位：CID, year, month, ALT_zone, obs_any
#     obs_any=TRUE 表示那台相機那個月確定有運作（至少有一個物種有非 NA 值）
#
# (B) effort_cam_year（CID-year 層級）
#     months_obs_total = 一年中 obs_any=TRUE 的月份數（0~12）
#     再過濾掉 months_obs_total==0 的相機年（表示那年完全沒運作資料）
#
# (C) total_effort_zy（zone-year 層級；本腳本的重點輸出）
#     - tot_eff_cam_year   = 有任何有效月份的 CID-year 筆數（可理解成有效相機年數）
#     - tot_eff_months_obs = 所有相機年的 months_obs_total 加總（最常用的 total effort）
#     - tot_n_cam          = 不重複相機數
#
# 你印出的 head 例如：
# 2015 E1：tot_eff_cam_year=52、tot_eff_months_obs=208、tot_n_cam=52
# 白話解讀：2015 年在 E1 有 52 台相機有資料；但全年有效月份加起來只有 208 個月，表示早期缺口很大。
#
# -----------------------------------------------------------------------------
# 五、把 total effort 合併回 syz2，產生「total-effort 校正後」指標
# -----------------------------------------------------------------------------
# syz_total = syz2 left_join(total_effort_zy by (year, ALT_zone)
# 然後新增：
# I_rate_total_months = I_zone_all / tot_eff_months_obs
#
# 這個值的意思就是：
# 「在該海拔帶×年份，I_zone_all 的總量，平均分攤到總有效監測月份後的強度」
# 用來避免某年相機運作月份很少，導致 I_zone_all 看起來被壓低。
#
# 你也會印出 pct_total_eff_nonNA（tot_eff_months_obs 非 NA 的比例），
# 這是用來確認 total-effort 覆蓋率有多高（通常會比物種別 effort 高很多）。
#
# -----------------------------------------------------------------------------
# 六、趨勢模型（只針對 total-effort 指標做，方便跟 v3.1 對照）
# -----------------------------------------------------------------------------
# 1) RateI_total_months 趨勢：
#    log1p(I_rate_total_months) ~ year_c
#
# 2) AdjI_total_months（控制 total effort）趨勢：
#    log1p(I_zone_all) ~ year_c + log1p(tot_eff_months_obs)
#
# year_c = year - min_year（年份中心化）
# log1p 是為了處理 0 與跨量級（不然直接 log 或直接回歸很容易怪）。
# 每個「物種×海拔帶」獨立跑 lm；若 year_c 的不同年份 <3，則回 NA，避免亂估趨勢。
#
# -----------------------------------------------------------------------------
# 七、（可選）比較：Muntjac 的 species-effort vs total-effort
# -----------------------------------------------------------------------------
# 如果你的環境裡還留著 v3.1 產出的：
# - trend_rateI_months（物種別 RateI）
# - trend_adjI_months  （物種別 AdjI）
# 那這裡會把它們與 total-effort 的兩個模型結果合併成一張比較表 m_comp_total。
#
# 你印出的例子顯示兩套 effort 的 slope 幾乎一致（例如 E1 的 RateI 與 AdjI 斜率相同），
# 白話意思是：total-effort 作為 effort 代理，在這份資料下不太會把趨勢方向搞反，可用來做全物種的 effort 校正。
#
# -----------------------------------------------------------------------------
# 八、讀趨勢斜率（slope）的最直覺規則
# -----------------------------------------------------------------------------
# slope > 0：隨年份上升；slope < 0：隨年份下降（都在 log1p 尺度）
# 判讀時最實用的套路：
# - AbsI（沒校正）如果看起來上升/下降，先不要太快相信
# - 看 RateI_total_months 或 AdjI_total_months：
#   如果校正後仍然上升/下降，才比較像「真的變」
#   如果校正後趨勢變弱或不顯著，常見原因是「那只是相機運作量變動造成的假象」
#
# -----------------------------------------------------------------------------
# 九、這個 total-effort 的限制（記得就好）
# -----------------------------------------------------------------------------
# total-effort 代表「相機整體運作」的 proxy，不是某一個物種專屬的偵測努力量。
# 如果某物種本身特別容易缺值或辨識困難，total-effort 可能無法完全反映那個物種的資料缺口。
# 但在需要「全物種一致的 effort 校正基準」時，它通常比「只有兩個物種有 effort」更實用。
# =============================================================================


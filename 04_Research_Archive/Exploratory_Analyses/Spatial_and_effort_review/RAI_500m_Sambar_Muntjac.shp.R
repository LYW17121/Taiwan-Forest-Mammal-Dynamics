## =========================================================
## 0. Packages & basic paths
## =========================================================
library(readxl)
library(readr)
library(dplyr)
library(sf)
library(ggplot2)

# base folder for your RAI work
base_path <- "R_2023-thesis/herbOI2015-2024"

# make an output folder if not exists
out_dir <- file.path(base_path, "output_500m_grid")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

## =========================================================
## 1. Read camera / OI data and rebuild 500m grid_sf
## =========================================================

# 1-1. Read all-species site-year table (with DBSCAN etc.)
sy_file <- file.path(base_path, "AllSpecies_site_year_OI2015-2024DBSCAN.xlsx")

site_year_all <- read_excel(sy_file)

# 1-2. Make sure numeric columns are numeric
site_year_all <- site_year_all %>%
  mutate(
    ALT = as.numeric(ALT),
    X   = as.numeric(X),
    Y   = as.numeric(Y)
  )

# 1-3. Camera metadata: one row per camera
camera_meta <- site_year_all %>%
  select(COUNTRY, SITE, CID, AREA, ALT, X, Y, DBSCANXY) %>%
  distinct() %>%
  filter(!is.na(X), !is.na(Y))

# 1-4. Convert to sf and make 500m grid
cam_sf <- st_as_sf(
  camera_meta,
  coords = c("X", "Y"),
  crs    = 3826   # TWD97 / TM2
)

grid500 <- st_make_grid(
  cam_sf,
  cellsize = 500,   # 500 m grid
  square   = TRUE
)

grid_sf <- st_sf(
  grid_id  = seq_along(grid500),
  geometry = grid500
)

# 1-5. Assign ALT_grid using nearest camera ALT
grid_centers <- st_centroid(grid_sf)

nearest_idx <- st_nearest_feature(grid_centers, cam_sf)

grid_sf$ALT_grid <- camera_meta$ALT[nearest_idx]

# 1-6. Save grid_sf for later use
saveRDS(grid_sf,
        file.path(base_path, "grid_sf_500m.rds"))

## =========================================================
## 2. Read smoothed RAI (grid level) and attach geometry
## =========================================================

# 2-1. Read smoothed grid-level data (already computed before)
smooth_file <- file.path(base_path, "grid_smooth_AllSpecies_500m_bw5km.rds")
grid_smooth_all <- readRDS(smooth_file)

# 2-2. Read the grid_sf we just created
grid_sf <- readRDS(file.path(base_path, "grid_sf_500m.rds"))

# 2-3. Keep only two target species
target_species <- c("Sambar", "Muntjac")

grid_smooth_sub <- grid_smooth_all %>%
  filter(species %in% target_species)

# 2-4. Join smoothing results to grid polygons
#      Each row = one 500m cell × species × year, with geometry
grid_sf_all <- grid_sf %>%
  left_join(grid_smooth_sub, by = "grid_id") %>%
  filter(!is.na(I_grid)) %>%      # keep only cells with data
  st_as_sf()                      # ensure it's sf

# check structure
print(grid_sf_all)

## =========================================================
## 3. Export as Shapefile (for QGIS) + CSV
## =========================================================

# NOTE: shapefile field names should be short (<=10 chars)
# Here we keep: grid_id, ALT_grid, species, year, p_grid, I_grid

# 3-1. Shapefile: all species & years in ONE file
shp_file <- file.path(out_dir, "RAI_500m_Sambar_Muntjac.shp")

st_write(
  grid_sf_all %>%
    select(grid_id, ALT_grid, species, year, p_grid, I_grid),
  shp_file,
  delete_layer = TRUE
)

# 3-2. CSV: attribute table without geometry
csv_file <- file.path(out_dir, "RAI_500m_Sambar_Muntjac.csv")

grid_attr <- grid_sf_all %>%
  st_drop_geometry() %>%
  select(grid_id, ALT_grid, species, year, p_grid, I_grid)

write_csv(grid_attr, csv_file)

## =========================================================
## 4. Example: plot a 500m activity heatmap in R
##    (You can change species / year as you like)
## =========================================================

# (optional) read Taiwan boundary for context, if you have a shapefile
# Replace the path below with your real boundary shp/gpkg.
# If you don't have it yet, you can comment this block out.

# tw_border <- st_read("R_2023-thesis/shp/Taiwan_boundary.shp")
# tw_border <- st_transform(tw_border, st_crs(grid_sf_all))

# Choose one species and one year to visualize
plot_species <- "Sambar"
plot_year    <- 2020

grid_plot <- grid_sf_all %>%
  filter(species == plot_species,
         year    == plot_year)

ggplot() +
  geom_sf(data = grid_plot,
          aes(fill = I_grid),
          color = NA) +               # no borders between cells
  # geom_sf(data = tw_border,
  #         fill  = NA,
  #         color = "black",
  #         linewidth = 0.3) +
  scale_fill_viridis_c(
    option = "C",
    trans  = "log10",
    na.value = "transparent"
  ) +
  coord_sf() +
  labs(
    title = paste0(plot_species, " activity (I_grid), ", plot_year),
    fill  = "I_grid\n(log10)"
  ) +
  theme_minimal()
# =============================================================================
# 500 m 格網（grid_sf）重建 + 平滑 RAI（I_grid）掛回多邊形 + 匯出 QGIS Shapefile/CSV
#
# 這支腳本要做的事（一句話）：
# 用相機點位資料重建「500m 方格網」，替每個格網填入代表性海拔（ALT_grid），
# 再把你已經算好的平滑格網強度（grid_smooth_AllSpecies_500m_bw5km.rds 內的 I_grid 等欄位）
# 掛回格網多邊形，最後輸出成 Shapefile（給 QGIS 看圖）與 CSV（純屬性表）。
#
# 為什麼要這樣做？
# 因為平滑後的 RAI 結果（I_grid）本來只有「grid_id × species × year」的表格，
# 沒有多邊形 geometry，QGIS 不能直接把它畫成格網熱圖。
# 這支腳本就是把「表格結果」和「格網 geometry」接起來，變成可視化、可做 GIS 分析的空間資料。
#
# -----------------------------------------------------------------------------
# 一、輸入 / 輸出檔案（先記住這幾個）
# -----------------------------------------------------------------------------
# 輸入 1：AllSpecies_site_year_OI2015-2024DBSCAN.xlsx
#   用途：拿相機座標（X, Y）與海拔（ALT），用來建格網與填 ALT_grid。
#
# 輸入 2：grid_smooth_AllSpecies_500m_bw5km.rds
#   用途：你先前已經算好的「格網層級平滑結果」，至少要包含：
#   - grid_id：格網編號（必須能對上格網）
#   - species：物種
#   - year：年份
#   - I_grid：平滑後的活動強度
#   - p_grid：你存的另一個格網變數（例如 presence / probability / density proxy）
#
# 輸出資料夾：R_2023-thesis/herbOI2015-2024/output_500m_grid/
# 輸出 1：RAI_500m_Sambar_Muntjac.shp
#   用途：QGIS 直接開、直接畫格網熱圖
# 輸出 2：RAI_500m_Sambar_Muntjac.csv
#   用途：純屬性表（沒有 geometry），方便檢查/後續統計
# 中間產物：grid_sf_500m.rds
#   用途：把 500m 格網（含 ALT_grid）存起來，下次不用重建格網
#
# -----------------------------------------------------------------------------
# 二、基本設定（套件、路徑、輸出資料夾）
# -----------------------------------------------------------------------------
# 套件：
# - readxl / readr / dplyr：讀檔與資料整理
# - sf：空間物件與格網建立、輸出 Shapefile
# - ggplot2：最後用來畫示意熱圖（可選）
#
# base_path：你整個 RAI/格網工作所在資料夾
# out_dir：輸出 shp/csv 的資料夾，如果不存在就建立
#
# -----------------------------------------------------------------------------
# 三、步驟 1：讀相機資料，重建 500m 格網 grid_sf
# -----------------------------------------------------------------------------
# 1-1 讀入 AllSpecies_site_year_OI2015-2024DBSCAN.xlsx
# 這張表是「site-year」層級，但其中包含相機的基本欄位（CID、ALT、X、Y…）。
#
# 1-2 把 ALT、X、Y 強制轉 numeric
# 目的：避免讀入後被當成文字，後面 st_as_sf / 計算會出錯。
#
# 1-3 抽出 camera_meta（相機層級的 metadata）
# 做法：
# - 只保留相機不會變的欄位（COUNTRY, SITE, CID, AREA, ALT, X, Y, DBSCANXY）
# - distinct()：同一台相機在表裡可能出現多次（不同年），這裡把它濃縮成「每台相機一列」
# - filter(!is.na(X), !is.na(Y))：沒有座標的相機不能用來建格網，直接排除
#
# 1-4 把相機點轉成 sf（cam_sf）
# - coords = c("X","Y")
# - crs = 3826（TWD97 / TM2）
# 這步做完後，每台相機變成一個點 geometry。
#
# 1-5 建立 500m 方格網（grid500）
# st_make_grid(cam_sf, cellsize=500, square=TRUE)
# 白話意思：用相機點的外包範圍當作框，鋪滿 500m × 500m 的方格。
#
# 1-6 把格網變成 sf（grid_sf），加上 grid_id
# grid_id = 1, 2, 3, ...，每格一個編號。
#
# 1-7 替每個格網填 ALT_grid（格網代表海拔）
# 做法很直覺：
# - 先算每個格網的中心點（grid_centers）
# - 找最近的相機點（st_nearest_feature）
# - 用那台最近相機的 ALT 當作該格網的 ALT_grid
#
# 這裡的 ALT_grid 不是「格網真實平均海拔」，而是一個簡單的代表值（最近鄰近似）；
# 用途主要是：之後要分海拔帶、做趨勢或畫圖時，格網有一個可用的海拔欄位。
#
# 1-8 存成 grid_sf_500m.rds
# 目的：下次不用再 st_make_grid + nearest ALT，直接 readRDS 就好。
#
# -----------------------------------------------------------------------------
# 四、步驟 2：讀平滑結果（grid_smooth_all），掛回格網多邊形
# -----------------------------------------------------------------------------
# 2-1 讀入 grid_smooth_AllSpecies_500m_bw5km.rds
# 這份是你之前已經算好的平滑格網資料（表格），核心欄位至少要有：
# grid_id、species、year、I_grid（以及 p_grid 若你有）
#
# 2-2 再讀一次剛存的 grid_sf_500m.rds
# 目的：確保現在的格網物件跟你要 join 的 grid_id 是同一套。
#
# 2-3 篩選目標物種
# target_species = c("Sambar", "Muntjac")
# 先只做水鹿/山羌，結果會比較小、比較好檢查，也比較不會把 shp 弄得超大。
#
# 2-4 用 grid_id 把平滑結果掛回格網多邊形
# grid_sf_all = grid_sf %>% left_join(grid_smooth_sub, by="grid_id")
#
# 這一步的結果會變成：
# 「每一列 = 一個 500m 格網 × 物種 × 年份」，而且有 geometry（可直接 GIS 使用）。
# 因為同一個格網會對應到多個 species × year，所以 grid_id 會重複出現是正常的。
#
# filter(!is.na(I_grid)) 的意思：
# 只保留真正有平滑結果的格網（沒有資料的格網就不輸出、不畫）。
#
# st_as_sf() 是保險措施：確保 join 後仍是 sf 物件。
#
# -----------------------------------------------------------------------------
# 五、步驟 3：輸出 Shapefile 與 CSV（給 QGIS / 統計用）
# -----------------------------------------------------------------------------
# 3-1 輸出 Shapefile（RAI_500m_Sambar_Muntjac.shp）
# 注意：Shapefile 欄位名稱有長度限制（一般建議 <= 10 字元），
# 你這裡選擇輸出欄位：
# - grid_id, ALT_grid, species, year, p_grid, I_grid
# 這樣 QGIS 打開會很乾淨，欄位也夠用。
#
# st_write(..., delete_layer=TRUE)
# 意思是：如果同名圖層已存在就覆蓋，避免你每次輸出都要手動刪舊檔。
#
# 3-2 輸出 CSV（RAI_500m_Sambar_Muntjac.csv）
# st_drop_geometry()：把 geometry 拿掉，只留屬性欄位
# 目的：讓你可以用一般表格工具查看、快速檢查數值。
#
# -----------------------------------------------------------------------------
# 六、步驟 4：在 R 內快速畫一張格網熱圖（只是示意/檢查）
# -----------------------------------------------------------------------------
# 你可以指定：
# plot_species = "Sambar"
# plot_year    = 2020
# 然後 grid_plot 會只取該物種該年的格網多邊形，直接 ggplot 畫格網熱圖。
#
# aes(fill = I_grid) 代表用 I_grid 當顏色強度。
# color = NA 代表格網之間不畫邊框（看起來像連續 heatmap）。
#
# scale_fill_viridis_c(trans="log10")
# 這裡用 log10 是因為 I_grid 往往跨度很大，不取 log 會整張圖只剩極少數亮點。
# （如果某些格網 I_grid=0 或非常小，log10 會有行為差異；必要時可改成 log1p 尺度或先濾掉 0。）
#
# 如果你有台灣邊界 shp/gpkg，可以把 tw_border 那段解除註解，
# 疊上去就會更好辨識位置。
# =============================================================================


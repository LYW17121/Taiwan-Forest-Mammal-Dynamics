## ==== Packages ====
library(readxl)
library(dplyr)
library(tidyr)
library(sf)
library(writexl)
library(ggplot2)

## ==== 0. Paths & read site_year_all ====
base_path <- "R_2023-thesis/herbOI2015-2024"

sy_file <- file.path(base_path, "AllSpecies_site_year_OI2015-2024DBSCAN.xlsx")
site_year_all <- read_excel(sy_file)

# Make sure types are correct
site_year_all <- site_year_all %>%
  mutate(
    ALT       = as.numeric(ALT),
    X         = as.numeric(X),
    Y         = as.numeric(Y),
    annual_OI = as.numeric(annual_OI),
    year      = as.integer(year),
    pres      = as.integer(pres)
  )

## ==== 1. Camera meta & 以 DBSCAN cluster + buffer 定義 500m grid ====

camera_meta <- site_year_all %>%
  select(COUNTRY, SITE, CID, AREA, ALT, X, Y, DBSCANXY) %>%
  distinct() %>%
  filter(!is.na(X), !is.na(Y))

# Cameras as sf
cam_sf <- st_as_sf(
  camera_meta,
  coords = c("X", "Y"),
  crs = 3826
)

# 1a. 只取有分到 cluster 的相機 (排除 DBSCANXY == 0 或 NA)
cam_cluster <- cam_sf %>%
  filter(!is.na(DBSCANXY), DBSCANXY != 0)

# 1b. 依 DBSCANXY 做 convex hull，得到每個 cluster 的大致多邊形
cluster_poly <- cam_cluster %>%
  group_by(DBSCANXY) %>%
  summarise(
    geometry = st_convex_hull(st_union(geometry)),
    .groups  = "drop"
  )

# 1c. 對每個 cluster polygon 做 buffer（例如 2 km；你可以改成 3km 或 5km）
buffer_km  <- 2
cluster_buf <- st_buffer(cluster_poly, dist = buffer_km * 1000)

# 1d. 把所有 cluster buffer 合成一個「研究區域」多邊形
study_area <- st_union(cluster_buf)

# 1e. 在 study_area 的 bbox 上畫 500m 格網，然後只保留有跟 study_area 相交的格子
grid_raw <- st_make_grid(
  study_area,
  cellsize = 500,
  square   = TRUE
)

grid_sf <- st_sf(
  grid_id  = seq_along(grid_raw),
  geometry = grid_raw
) %>%
  mutate(
    intersects = lengths(st_intersects(., study_area)) > 0
  ) %>%
  filter(intersects) %>%
  select(-intersects)

# 1f. 格網中心（給 smoothing & 最近相機用）
grid_centers <- st_centroid(grid_sf)

# 1g. Camera coordinates (numeric) for smoothing
cam_coords <- cam_sf %>%
  mutate(
    x = st_coordinates(geometry)[,1],
    y = st_coordinates(geometry)[,2]
  ) %>%
  st_drop_geometry() %>%
  select(CID, x, y)


## ==== 2. Kernel smoothing function: one species × one year ====

smooth_one_species_year <- function(sp, yr,
                                    site_year,
                                    cam_coords,
                                    grid_sf,
                                    bandwidth_km = 5) {
  h <- bandwidth_km * 1000  # bandwidth in meters
  
  # Subset to given species + year & join coordinates
  sub <- site_year %>%
    filter(species == sp,
           year    == yr,
           !is.na(annual_OI)) %>%      # only rows with annual_OI
    left_join(cam_coords, by = "CID") %>%
    filter(!is.na(x), !is.na(y))      # remove rows without coordinates
  
  if (nrow(sub) == 0) {
    return(NULL)
  }
  
  # Camera points for this subset
  pts_sf <- st_as_sf(
    sub,
    coords = c("x", "y"),
    crs = st_crs(grid_sf)
  )
  
  # Distance: each grid cell center -> each camera
  grid_centers <- st_centroid(grid_sf)
  D <- st_distance(grid_centers, pts_sf)  # units: m
  
  # Convert to plain numeric matrix
  Dm <- as.numeric(D)
  Dm <- matrix(Dm, nrow = nrow(grid_sf), ncol = nrow(sub))
  
  # Gaussian kernel weights
  W <- exp(-(Dm^2) / (2 * h^2))
  # Optional: truncate beyond 3*h
  W[Dm > (3 * h)] <- 0
  
  pres <- as.numeric(sub$pres)        # 0/1
  oi   <- as.numeric(sub$annual_OI)   # continuous index
  
  wsum <- rowSums(W)
  
  n_grid <- nrow(grid_sf)
  p_grid <- rep(NA_real_, n_grid)
  I_grid <- rep(NA_real_, n_grid)
  
  valid <- wsum > 0
  
  if (any(valid)) {
    num_p <- as.numeric(W %*% pres)  # [n_grid x 1]
    num_I <- as.numeric(W %*% oi)
    
    p_grid[valid] <- num_p[valid] / wsum[valid]
    I_grid[valid] <- num_I[valid] / wsum[valid]
  }
  
  out <- data.frame(
    grid_id = grid_sf$grid_id,
    species = sp,
    year    = yr,
    p_grid  = p_grid,
    I_grid  = I_grid
  )
  
  return(out)
}

## ==== 3. Run smoothing for all 6 species & all years ====

species_vec <- sort(unique(site_year_all$species))
year_vec    <- sort(unique(site_year_all$year))

bandwidth_km <- 5   # kernel bandwidth（5km），之後可以改做敏感度分析

res_list <- list()
idx <- 1

for (sp in species_vec) {
  for (yr in year_vec) {
    cat("Smoothing:", sp, yr, "...\n")
    tmp <- smooth_one_species_year(
      sp         = sp,
      yr         = yr,
      site_year  = site_year_all,
      cam_coords = cam_coords,
      grid_sf    = grid_sf,
      bandwidth_km = bandwidth_km
    )
    if (!is.null(tmp)) {
      res_list[[idx]] <- tmp
      idx <- idx + 1
    }
  }
}

grid_smooth_all <- bind_rows(res_list)
grid_smooth_all <- as_tibble(grid_smooth_all)

## ==== 4. Save smoothed values (optional raw output) ====

saveRDS(grid_smooth_all,
        file = file.path(
          base_path,
          paste0("grid_smooth_AllSpecies_10000m_bw", bandwidth_km, "km.rds")
        ))

# CSV 如有需要再打開
# write.csv(grid_smooth_all,
#           file = file.path(base_path,
#                            paste0("grid_smooth_AllSpecies_500m_bw",
#                                   bandwidth_km, "km.csv")),
#           row.names = FALSE)

## ==== 5. Quick check: plot one species & year (optional) ====

sp_test <- "Sambar"
yr_test <- 2019

# 先把該物種該年的 p_grid 接到 grid_sf 上
plot_sf <- grid_sf %>%
  left_join(
    grid_smooth_all %>%
      filter(species == sp_test, year == yr_test),
    by = "grid_id"
  )

ggplot() +
  geom_sf(data = plot_sf, aes(fill = p_grid)) +
  scale_fill_viridis_c(na.value = NA) +
  coord_sf() +
  ggtitle(paste(
    sp_test, yr_test,
    "p_grid (kernel-smoothed presence, 500m grid,",
    bandwidth_km, "km)"
  ))


## ==== 6. Assign AREA / COUNTRY / DBSCANXY / ALT to each grid (nearest camera) ====

# 6.1 find nearest camera for each grid cell center
nearest_idx <- st_nearest_feature(grid_centers, cam_sf)

# 6.2 camera attributes (drop geometry)
camera_attr <- cam_sf %>%
  st_drop_geometry() %>%
  select(CID, AREA, COUNTRY, DBSCANXY, ALT)

# 6.3 build grid_meta: grid-level spatial attributes
grid_meta <- grid_sf %>%
  mutate(
    nearest_row = nearest_idx,
    nearest_CID = camera_attr$CID[nearest_row]
  ) %>%
  left_join(camera_attr,
            by = c("nearest_CID" = "CID")) %>%
  rename(
    ALT_grid = ALT  # rename to distinguish from camera-level ALT
  ) %>%
  select(
    grid_id, geometry,
    nearest_CID, AREA, COUNTRY, DBSCANXY, ALT_grid
  )

## ==== 7. Join smoothed values + grid attributes → grid_smooth_full ====

grid_smooth_full <- grid_smooth_all %>%
  left_join(
    grid_meta %>% st_drop_geometry(),
    by = "grid_id"
  )

# Save full table (without geometry) for analysis
out_full_file <- file.path(
  base_path,
  paste0("grid_smooth_full_AllSpecies_500m_bw", bandwidth_km, "km.xlsx")
)
write_xlsx(grid_smooth_full, path = out_full_file)

# 如果你想要保留帶 geometry 的版本（R 內部用）：
# saveRDS(
#   list(grid_smooth = grid_smooth_all,
#        grid_meta   = grid_meta,
#        grid_smooth_full = grid_smooth_full),
#   file = file.path(
#     base_path,
#     paste0("grid_smooth_with_meta_AllSpecies_500m_bw", bandwidth_km, "km.rds")
#   )
# )
summary(grid_smooth_full$p_grid)
summary(grid_smooth_full$I_grid)
head(grid_smooth_full)
table(grid_smooth_full$species)
table(grid_smooth_full$DBSCANXY, useNA = "ifany")

library(dplyr)
library(sf)

## 6.1 找每個格網中心最近的相機 ----
grid_centers <- st_centroid(grid_sf)

nearest_idx <- st_nearest_feature(grid_centers, cam_sf)

camera_attr <- cam_sf %>%
  st_drop_geometry() %>%
  select(CID, AREA, COUNTRY, DBSCANXY, ALT)

## 6.2 建 grid_meta：格網層級的空間屬性 ----
grid_meta <- grid_sf %>%
  mutate(
    nearest_row = nearest_idx,
    nearest_CID = camera_attr$CID[nearest_row]
  ) %>%
  left_join(camera_attr,
            by = c("nearest_CID" = "CID")) %>%
  rename(
    ALT_grid = ALT   # 和相機 ALT 區分
  ) %>%
  select(
    grid_id, geometry,
    nearest_CID, AREA, COUNTRY, DBSCANXY, ALT_grid
  )
grid_smooth_full <- grid_smooth_all %>%
  left_join(
    grid_meta %>% st_drop_geometry(),
    by = "grid_id"
  )

# 建議用 RDS 存起來（不要再寫 xlsx 了，列數太多）
saveRDS(
  grid_smooth_full,
  file = file.path(
    base_path,
    paste0("grid_smooth_full_AllSpecies_DBSCANbuf_500m_bw",
           bandwidth_km, "km.rds")
  )
)
library(Hmisc)
cog_all <- grid_smooth_full %>%
  filter(!is.na(ALT_grid), !is.na(I_grid)) %>%
  group_by(species, year) %>%
  summarise(
    total_I = sum(I_grid, na.rm = TRUE),
    COG_ALT = ifelse(total_I > 0,
                     sum(I_grid * ALT_grid, na.rm = TRUE) / total_I,
                     NA_real_),
    q25_ALT = ifelse(total_I > 0,
                     wtd.quantile(ALT_grid,
                                  weights = I_grid,
                                  probs = 0.25,
                                  na.rm = TRUE),
                     NA_real_),
    q50_ALT = ifelse(total_I > 0,
                     wtd.quantile(ALT_grid,
                                  weights = I_grid,
                                  probs = 0.5,
                                  na.rm = TRUE),
                     NA_real_),
    q75_ALT = ifelse(total_I > 0,
                     wtd.quantile(ALT_grid,
                                  weights = I_grid,
                                  probs = 0.75,
                                  na.rm = TRUE),
                     NA_real_),
    .groups = "drop"
  )
library(ggplot2)

sambar_cog <- cog_all %>% filter(species == "Sambar")

ggplot(sambar_cog, aes(x = year, y = COG_ALT)) +
  geom_line() +
  geom_point() +
  labs(
    title = "Sambar grid-based COG_ALT (all clusters)",
    x = "Year", y = "Altitude COG (m)"
  )
cog_cluster <- grid_smooth_full %>%
  filter(!is.na(ALT_grid),
         !is.na(I_grid),
         !is.na(DBSCANXY),
         DBSCANXY != 0) %>%        # 想排除噪音 cluster 0 的話
  group_by(species, DBSCANXY, year) %>%
  summarise(
    total_I = sum(I_grid, na.rm = TRUE),
    COG_ALT = ifelse(total_I > 0,
                     sum(I_grid * ALT_grid, na.rm = TRUE) / total_I,
                     NA_real_),
    .groups = "drop"
  )

# 只看 Sambar，各 DBSCAN 群的 COG_ALT ~ year
sambar_cog_cl <- cog_cluster %>% filter(species == "Sambar")

ggplot(sambar_cog_cl,
       aes(x = year, y = COG_ALT, color = factor(DBSCANXY))) +
  geom_line() +
  geom_point() +
  labs(
    title = "Sambar grid-based COG_ALT by DBSCAN cluster",
    x = "Year", y = "Altitude COG (m)",
    color = "DBSCAN cluster"
  )
#3
library(dplyr)
library(Hmisc)

cog_cluster <- grid_smooth_full %>%
  filter(!is.na(ALT_grid),
         !is.na(I_grid),
         !is.na(DBSCANXY),
         DBSCANXY != 0) %>%   # 排除 DBSCAN 噪音點（0）; 要保留就把這行拿掉
  group_by(species, DBSCANXY, year) %>%
  summarise(
    total_I = sum(I_grid, na.rm = TRUE),
    COG_ALT = ifelse(
      total_I > 0,
      sum(I_grid * ALT_grid, na.rm = TRUE) / total_I,
      NA_real_
    ),
    .groups = "drop"
  )
cog_trend <- cog_cluster %>%
  group_by(species, DBSCANXY) %>%
  # 至少要有 4 個年份才做回歸（你可以改成 >=3 / >=5）
  filter(sum(!is.na(COG_ALT)) >= 4) %>%
  do({
    df <- .
    
    # 如果 total_I 全是 0 或 NA，就跳過
    if (all(is.na(df$COG_ALT)) || sum(df$total_I, na.rm = TRUE) == 0) {
      return(data.frame(
        slope    = NA_real_,
        p_value  = NA_real_,
        r2       = NA_real_,
        n_year   = nrow(df),
        min_year = min(df$year),
        max_year = max(df$year),
        mean_I   = mean(df$total_I, na.rm = TRUE)
      ))
    }
    
    # 加權線性回歸：COG_ALT ~ year，權重用 total_I
    fit <- lm(COG_ALT ~ year, data = df, weights = total_I)
    s   <- summary(fit)
    
    data.frame(
      slope    = coef(fit)[["year"]],                           # 每年上升/下降幾公尺
      p_value  = coef(s)[ "year", "Pr(>|t|)" ],
      r2       = s$r.squared,
      n_year   = nrow(df),
      min_year = min(df$year),
      max_year = max(df$year),
      mean_I   = mean(df$total_I, na.rm = TRUE)
    )
  }) %>%
  ungroup()
cog_trend <- cog_trend %>%
  mutate(
    trend_cat = case_when(
      !is.na(slope) & !is.na(p_value) & p_value <= 0.05 & slope > 0  ~ "up",
      !is.na(slope) & !is.na(p_value) & p_value <= 0.05 & slope < 0  ~ "down",
      TRUE                                                           ~ "flat"
    )
  )
cog_trend <- cog_trend %>%
  mutate(
    trend_cat = case_when(
      !is.na(slope) & !is.na(p_value) & p_value <= 0.05 & slope > 0  ~ "up",
      !is.na(slope) & !is.na(p_value) & p_value <= 0.05 & slope < 0  ~ "down",
      TRUE                                                           ~ "flat"
    )
  )
print(cog_trend)

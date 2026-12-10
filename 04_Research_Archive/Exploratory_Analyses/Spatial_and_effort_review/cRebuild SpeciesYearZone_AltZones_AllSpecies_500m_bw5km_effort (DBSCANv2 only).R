## ============================================================
## Rebuild SpeciesYearZone_AltZones_AllSpecies_500m_bw5km_effort (DBSCANv2 only)
## - No DBSCAN re-run (use DBSCAN labels already in v2 tables)
## - 500m grid + Gaussian kernel bw=5km
## - Main analysis: species-specific effort (months_obs_sp) -> annual_mean_sp
## - Sensitivity: total effort (months_obs_all) and CID-threshold checks (>=6 vs >=9)
## - Outputs:
##     (1) SpeciesYearZone_AltZones_AllSpecies_500m_bw5km_effort_DBSCANv2.csv
##     (2) CIDTrendSensitivity_DBSCANv2_months6vs9.csv
##     (3) CIDTrendSensitivity_Summary_DBSCANv2_months6vs9.csv
##     (4) CIDTrendSensitivity_WorstCID_DBSCANv2_months6vs9.csv
## - Replot facet line figure using log1p scale (recommended)
## Comments in English for R code as you prefer
## ============================================================

## =========================
## 0) Packages
## =========================
library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(purrr)
library(sf)
library(terra)
library(ggplot2)

## =========================
## 1) Paths & settings
## =========================
base_path <- "R_2023-thesis/herbOI2015-2024"

species_files <- tibble::tribble(
  ~species,     ~file,
  "BlackBear",  "BlackBearOI2015-2024DBSCANv2.csv",
  "Goat",       "GoatOI2015-2024DBSCANv2.csv",
  "Macaque",    "MacaqueOI2015-2024DBSCANv2.csv",
  "Muntjac",    "MuntjacOI2015-2024DBSCANv2.csv",
  "Sambar",     "SambarOI2015-2024DBSCANv2.csv",
  "WildBoar",   "WildBoarOI2015-2024DBSCANv2.csv"
)

## CRS (change if your X/Y is not TWD97 TM2(121))
crs_epsg   <- 3826

## Grid resolution (m)
grid_res_m <- 500

## Kernel bandwidth (km -> m)
bw_km <- 5
bw_m  <- bw_km * 1000

## Buffer around points for raster template
buffer_m <- 3 * bw_m

## DBSCAN column already inside v2 tables
dbscan_candidates <- c("DS_cluster_regional", "DS_cluster")

## Optional altitude raster to assign ALT_grid per cell
alt_raster_file <- file.path(base_path, "ALT_500m.tif")

## Output files
out_syz_effort <- file.path(base_path, "SpeciesYearZone_AltZones_AllSpecies_500m_bw5km_effort_DBSCANv2.csv")
out_grid_rds   <- file.path(base_path, "grid_smooth_AllSpecies_500m_bw5km_effort_DBSCANv2.rds")

out_cid_all    <- file.path(base_path, "CIDTrendSensitivity_DBSCANv2_months6vs9.csv")
out_cid_sum    <- file.path(base_path, "CIDTrendSensitivity_Summary_DBSCANv2_months6vs9.csv")
out_cid_worst  <- file.path(base_path, "CIDTrendSensitivity_WorstCID_DBSCANv2_months6vs9.csv")

## =========================
## 2) Helpers
## =========================
get_month_cols <- function(nm){
  nm[str_detect(nm, "^\\d{4}-\\d{2}$")]
}

standardize_month_headers_if_needed <- function(df){
  mc <- get_month_cols(names(df))
  if (length(mc) == 0) stop("No month columns detected (YYYY-MM).")
  
  parsed <- suppressWarnings(as.Date(paste0(mc, "-01")))
  ok_parse <- all(!is.na(parsed))
  ok_unique <- length(unique(mc)) == length(mc)
  ok_increasing <- ok_parse && all(diff(parsed) >= 0)
  
  if (ok_parse && ok_unique && ok_increasing) return(df)
  
  if (any(!is.na(parsed))) {
    start_date <- min(parsed, na.rm = TRUE)
  } else {
    start_date <- as.Date("2015-01-01")
  }
  seq_m <- seq.Date(from = start_date, by = "month", length.out = length(mc))
  new_mc <- format(seq_m, "%Y-%m")
  
  names(df)[match(mc, names(df))] <- new_mc
  df
}

pick_dbscan_col <- function(df){
  hit <- intersect(dbscan_candidates, names(df))
  if (length(hit) == 0) {
    stop("No DBSCAN column found. Expected one of: ",
         paste(dbscan_candidates, collapse = ", "))
  }
  hit[1]
}

wide_to_long <- function(df, species){
  df %>%
    mutate(species = species) %>%
    pivot_longer(
      cols = matches("^\\d{4}-\\d{2}$"),
      names_to = "ym",
      values_to = "oi"
    ) %>%
    mutate(
      oi = na_if(oi, "-"),
      oi = na_if(oi, ""),
      oi = suppressWarnings(as.numeric(oi)),
      date = as.Date(paste0(ym, "-01")),
      year = as.integer(format(date, "%Y")),
      month = as.integer(format(date, "%m"))
    )
}

## Safe extent builder (prevents [ext] invalid extent)
make_template_safe <- function(xy_df, res_m, buffer_m, crs_epsg){
  xy_df <- xy_df %>% filter(is.finite(X), is.finite(Y))
  if (nrow(xy_df) == 0) return(NULL)
  
  xmin <- min(xy_df$X, na.rm = TRUE) - buffer_m
  xmax <- max(xy_df$X, na.rm = TRUE) + buffer_m
  ymin <- min(xy_df$Y, na.rm = TRUE) - buffer_m
  ymax <- max(xy_df$Y, na.rm = TRUE) + buffer_m
  
  ## If collapsed range, pad by 1 cell
  if (!is.finite(xmin) || !is.finite(xmax) || !is.finite(ymin) || !is.finite(ymax)) return(NULL)
  if (xmin >= xmax) { xmin <- xmin - res_m; xmax <- xmax + res_m }
  if (ymin >= ymax) { ymin <- ymin - res_m; ymax <- ymax + res_m }
  
  ext0 <- terra::ext(xmin, xmax, ymin, ymax)
  terra::rast(extent = ext0, resolution = res_m, crs = paste0("EPSG:", crs_epsg))
}

gaussian_kernel <- function(res_m, bw_m, trunc = 3){
  radius <- trunc * bw_m
  n <- ceiling(radius / res_m)
  x <- seq(-n, n) * res_m
  w <- outer(x, x, function(dx, dy){
    exp(-(dx^2 + dy^2) / (2 * bw_m^2))
  })
  w / sum(w)
}

make_ALT_zone <- function(ALT_grid){
  dplyr::case_when(
    ALT_grid < 300   ~ "urban_low",
    ALT_grid < 800   ~ "foothill",
    ALT_grid < 1200  ~ "shallow",
    ALT_grid < 2000  ~ "mid_high",
    TRUE             ~ "high_core"
  )
}

assign_alt_grid <- function(grid_df, cam_sf, alt_r = NULL){
  if (!is.null(alt_r)) {
    pts <- terra::vect(grid_df, geom = c("X","Y"), crs = terra::crs(alt_r))
    grid_df$ALT_grid <- terra::extract(alt_r, pts)[,2]
    return(grid_df)
  }
  ## fallback: nearest camera ALT
  gsf <- sf::st_as_sf(grid_df, coords = c("X","Y"), crs = sf::st_crs(cam_sf))
  idx <- sf::st_nearest_feature(gsf, cam_sf)
  grid_df$ALT_grid <- cam_sf$ALT[idx]
  grid_df
}

## =========================
## 3) Read v2 short tables -> long (monthly)
## =========================
read_one_species <- function(species, file){
  in_file <- file.path(base_path, file)
  if (!file.exists(in_file)) stop("Missing file: ", in_file)
  
  df <- read_csv(in_file, show_col_types = FALSE)
  df <- standardize_month_headers_if_needed(df)
  
  needed <- c("COUNTRY","AREA","SITE","CID","X","Y","ALT")
  miss <- setdiff(needed, names(df))
  if (length(miss) > 0) stop(species, " missing columns: ", paste(miss, collapse = ", "))
  
  dbscan_col <- pick_dbscan_col(df)
  
  df_long <- wide_to_long(df, species = species) %>%
    rename(DBSCAN_tmp = all_of(dbscan_col)) %>%
    mutate(
      ## enforce numeric coordinates early
      X = suppressWarnings(as.numeric(X)),
      Y = suppressWarnings(as.numeric(Y)),
      ALT = suppressWarnings(as.numeric(ALT)),
      DBSCAN_tmp = as.character(DBSCAN_tmp)
    )
  
  df_long
}

df_long_all <- purrr::pmap_dfr(
  list(species_files$species, species_files$file),
  ~read_one_species(..1, ..2)
)

## =========================
## 4) Build camera-year with TWO effort definitions
##     - months_obs_sp: per species
##     - months_obs_all: union across all species (total monitoring months)
## =========================

## 4-1) total effort months (CID-year): union of observed months across species
eff_all <- df_long_all %>%
  group_by(COUNTRY, AREA, SITE, CID, year, month) %>%
  summarise(any_obs = any(!is.na(oi)), .groups = "drop") %>%
  group_by(COUNTRY, AREA, SITE, CID, year) %>%
  summarise(months_obs_all = sum(any_obs), .groups = "drop")

## 4-2) species-specific camera-year
cam_year_sp <- df_long_all %>%
  group_by(species, COUNTRY, AREA, SITE, CID, year) %>%
  summarise(
    ## keep a representative coordinate/altitude per CID-year
    X = suppressWarnings(first(na.omit(X))),
    Y = suppressWarnings(first(na.omit(Y))),
    ALT = suppressWarnings(first(na.omit(ALT))),
    DBSCAN_label = suppressWarnings(first(na.omit(DBSCAN_tmp))),
    annual_sum = sum(oi, na.rm = TRUE),
    months_obs_sp = sum(!is.na(oi)),
    .groups = "drop"
  ) %>%
  left_join(eff_all, by = c("COUNTRY","AREA","SITE","CID","year")) %>%
  mutate(
    annual_mean_sp  = ifelse(months_obs_sp  > 0, annual_sum / months_obs_sp,  NA_real_),
    annual_mean_all = ifelse(months_obs_all > 0, annual_sum / months_obs_all, NA_real_),
    ## numeric cluster id (stable within this run)
    DBSCAN_label = as.character(DBSCAN_label),
    DBSCANXY = as.integer(factor(DBSCAN_label))
  )

## Drop missing/noise DBSCAN labels if needed (recommended for stability)
cam_year_sp <- cam_year_sp %>%
  filter(!is.na(DBSCAN_label), DBSCAN_label != "") %>%
  filter(is.finite(X), is.finite(Y)) %>%
  filter(months_obs_sp > 0)

## =========================
## 5) Optional altitude raster
## =========================
alt_r <- NULL
if (file.exists(alt_raster_file)) {
  alt_r <- terra::rast(alt_raster_file)
  if (is.na(terra::crs(alt_r))) terra::crs(alt_r) <- paste0("EPSG:", crs_epsg)
}

## =========================
## 6) 500m grid + bw5km smoothing
##     Main (effort-corrected): use annual_mean_sp as intensity
## =========================
w <- gaussian_kernel(res_m = grid_res_m, bw_m = bw_m, trunc = 3)

keys <- cam_year_sp %>%
  distinct(species, DBSCANXY, DBSCAN_label, year) %>%
  arrange(species, year, DBSCANXY)

grid_list <- vector("list", nrow(keys))

for (i in seq_len(nrow(keys))) {
  sp  <- keys$species[i]
  cl  <- keys$DBSCANXY[i]
  lab <- keys$DBSCAN_label[i]
  yr  <- keys$year[i]
  
  message(sprintf("Smoothing [%d/%d] %s | year=%d | cluster=%s",
                  i, nrow(keys), sp, yr, lab))
  
  sub <- cam_year_sp %>%
    filter(species == sp, year == yr, DBSCANXY == cl) %>%
    filter(is.finite(X), is.finite(Y)) %>%
    filter(is.finite(annual_mean_sp))
  
  if (nrow(sub) == 0) next
  
  r0 <- make_template_safe(sub, res_m = grid_res_m, buffer_m = buffer_m, crs_epsg = crs_epsg)
  if (is.null(r0)) next
  
  v <- terra::vect(sub, geom = c("X","Y"), crs = paste0("EPSG:", crs_epsg))
  
  ## Rasterize intensity; background=0 keeps empty cells as 0
  r_raw <- terra::rasterize(v, r0, field = "annual_mean_sp", fun = "sum", background = 0)
  
  ## Smooth via focal sum with Gaussian weights
  r_smooth <- terra::focal(r_raw, w = w, fun = "sum",
                           na.policy = "omit", fillvalue = 0, expand = TRUE)
  
  d <- as.data.frame(r_smooth, xy = TRUE, na.rm = FALSE)
  names(d) <- c("X","Y","I_grid")
  
  ## keep finite grid cells only; keep zeros
  d <- d %>% filter(is.finite(I_grid))
  if (nrow(d) == 0) next
  
  ## Convert to probability surface within each (sp,yr,cluster) if needed
  sI <- sum(d$I_grid, na.rm = TRUE)
  d$p_grid <- ifelse(sI > 0, d$I_grid / sI, NA_real_)
  
  cam_sf <- sf::st_as_sf(sub, coords = c("X","Y"), crs = crs_epsg, remove = FALSE)
  d <- assign_alt_grid(d, cam_sf = cam_sf, alt_r = alt_r)
  
  d$species <- sp
  d$year <- yr
  d$DBSCANXY <- cl
  d$DBSCAN_label <- lab
  
  grid_list[[i]] <- d
}

grid_smooth <- bind_rows(grid_list)

## Save intermediate
saveRDS(grid_smooth, out_grid_rds)
message("Saved grid_smooth: ", out_grid_rds)

## =========================
## 7) Aggregate -> SpeciesYearZone (effort-corrected intensity)
##     Use complete() so every (species, year) has all 5 zones (zeros allowed)
## =========================
zone_levels <- c("urban_low","foothill","shallow","mid_high","high_core")

syz_effort <- grid_smooth %>%
  filter(is.finite(I_grid)) %>%
  mutate(
    ALT_zone = make_ALT_zone(ALT_grid),
    ALT_zone = factor(ALT_zone, levels = zone_levels)
  ) %>%
  group_by(species, year, ALT_zone) %>%
  summarise(I_zone_all = sum(I_grid, na.rm = TRUE), .groups = "drop") %>%
  tidyr::complete(
    species,
    year = sort(unique(year)),
    ALT_zone = factor(zone_levels, levels = zone_levels),
    fill = list(I_zone_all = 0)
  ) %>%
  group_by(species, year) %>%
  mutate(
    I_total_all = sum(I_zone_all, na.rm = TRUE),
    prop_I_all  = ifelse(I_total_all > 0, I_zone_all / I_total_all, NA_real_)
  ) %>%
  ungroup()

write_csv(syz_effort, out_syz_effort)
message("Wrote: ", out_syz_effort)

## =========================
## 8) CID-level sensitivity analysis (months_obs >= 6 vs >= 9)
##     - require >= 3 years per CID after thresholding
##     - slopes: log1p(metric) ~ year
## =========================

## NOTE:
## Avoid using .data[[...]] inside lm() formula (not a dplyr data-mask context).
## We create a temporary numeric column `.value` then fit lm(log1p(.value) ~ year).
fit_cid_slope <- function(df, value_col){
  
  v <- suppressWarnings(as.numeric(df[[value_col]]))
  keep <- is.finite(v) & is.finite(df$year)
  
  df <- df[keep, , drop = FALSE]
  df$.value <- v[keep]
  
  if (nrow(df) < 3) return(NULL)
  if (dplyr::n_distinct(df$year) < 3) return(NULL)
  
  m <- lm(log1p(.value) ~ year, data = df)
  s <- summary(m)
  
  tibble::tibble(
    n_years = dplyr::n_distinct(df$year),
    slope   = unname(coef(m)[2]),
    r2      = s$r.squared
  )
}

run_cid_sensitivity <- function(cam_year_df, effort_col, metric, thr){
  ## metric:
  ## - "annual_sum"  uses annual_sum
  ## - "annual_mean" uses annual_mean_sp if effort_col==months_obs_sp, else annual_mean_all
  value_col <- dplyr::case_when(
    metric == "annual_sum" ~ "annual_sum",
    metric == "annual_mean" & effort_col == "months_obs_sp"  ~ "annual_mean_sp",
    metric == "annual_mean" & effort_col == "months_obs_all" ~ "annual_mean_all",
    TRUE ~ "annual_sum"
  )
  
  cam_year_df %>%
    filter(is.finite(.data[[effort_col]]), .data[[effort_col]] >= thr) %>%
    group_by(species, COUNTRY, AREA, SITE, CID) %>%
    group_modify(~{
      out <- fit_cid_slope(.x, value_col = value_col)
      if (is.null(out)) return(tibble::tibble(n_years = 0, slope = NA_real_, r2 = NA_real_))
      out
    }) %>%
    ungroup() %>%
    filter(n_years >= 3, is.finite(slope)) %>%
    mutate(
      effort_col = effort_col,
      metric = metric,
      thr = thr
    )
}

cid_all <- bind_rows(
  ## Main (species-specific effort)
  run_cid_sensitivity(cam_year_sp, "months_obs_sp",  "annual_sum",  6),
  run_cid_sensitivity(cam_year_sp, "months_obs_sp",  "annual_sum",  9),
  run_cid_sensitivity(cam_year_sp, "months_obs_sp",  "annual_mean", 6),
  run_cid_sensitivity(cam_year_sp, "months_obs_sp",  "annual_mean", 9),
  
  ## Sensitivity (total effort)
  run_cid_sensitivity(cam_year_sp, "months_obs_all", "annual_sum",  6),
  run_cid_sensitivity(cam_year_sp, "months_obs_all", "annual_sum",  9),
  run_cid_sensitivity(cam_year_sp, "months_obs_all", "annual_mean", 6),
  run_cid_sensitivity(cam_year_sp, "months_obs_all", "annual_mean", 9)
)

write_csv(cid_all, out_cid_all)
message("Wrote: ", out_cid_all)

## 8-2) Check consistency between thresholds (6 vs 9)
cid_wide <- cid_all %>%
  select(species, COUNTRY, AREA, SITE, CID, effort_col, metric, thr, slope) %>%
  pivot_wider(names_from = thr, values_from = slope, names_prefix = "thr_")

cid_summary <- cid_wide %>%
  group_by(species, effort_col, metric) %>%
  summarise(
    n_cid = sum(is.finite(thr_6) & is.finite(thr_9)),
    cor_6_9 = suppressWarnings(cor(thr_6, thr_9, use = "complete.obs")),
    sign_agree = mean(sign(thr_6) == sign(thr_9), na.rm = TRUE),
    mean_abs_diff = mean(abs(thr_6 - thr_9), na.rm = TRUE),
    p95_abs_diff  = suppressWarnings(quantile(abs(thr_6 - thr_9), 0.95, na.rm = TRUE)),
    n_sign_flip = sum(sign(thr_6) != sign(thr_9), na.rm = TRUE),
    .groups = "drop"
  )

write_csv(cid_summary, out_cid_sum)
message("Wrote: ", out_cid_sum)

## 8-3) Worst CID list (largest abs difference between thresholds)
cid_worst <- cid_wide %>%
  mutate(abs_diff = abs(thr_6 - thr_9)) %>%
  filter(is.finite(abs_diff)) %>%
  arrange(desc(abs_diff)) %>%
  group_by(species, effort_col, metric) %>%
  slice_head(n = 50) %>%
  ungroup()

write_csv(cid_worst, out_cid_worst)
message("Wrote: ", out_cid_worst)

## Optional: print a compact decision hint
print(cid_summary %>% arrange(desc(p95_abs_diff)))

## =========================
## 9) Replot facet line figure (log1p scale to avoid weirdness)
##     - This matches your “I_zone_all + 1” fix
## =========================
syz_plot <- syz_effort %>%
  mutate(
    ALT_zone_E = case_when(
      ALT_zone == "urban_low" ~ "E1",
      ALT_zone == "foothill"  ~ "E2",
      ALT_zone == "shallow"   ~ "E3",
      ALT_zone == "mid_high"  ~ "E4",
      ALT_zone == "high_core" ~ "E5",
      TRUE ~ NA_character_
    ),
    ALT_zone_E = factor(ALT_zone_E, levels = c("E1","E2","E3","E4","E5"))
  )

p_all <- syz_plot %>%
  filter(!is.na(ALT_zone_E)) %>%
  ggplot(aes(x = year, y = I_zone_all + 1, colour = ALT_zone_E, group = ALT_zone_E)) +
  geom_line() +
  geom_point() +
  scale_y_log10() +
  facet_wrap(~ species, scales = "free_y") +
  theme_minimal() +
  labs(
    title  = "Absolute activity intensity (I_zone_all) by elevation zone (E1–E5) [effort-corrected]",
    y      = "I_zone_all + 1 (log10 scale)",
    x      = "Year",
    colour = "Elevation zone"
  )

print(p_all)


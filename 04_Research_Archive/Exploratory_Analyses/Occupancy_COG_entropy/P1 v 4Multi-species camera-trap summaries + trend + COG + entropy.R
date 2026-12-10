## ============================================================
## P1 v4: Multi-species camera-trap summaries + trend + COG + entropy
## - Input: *OI2015-2024DBSCANv2.csv (wide monthly columns)
## - Output: CSV tables + plots
## Notes:
##   - Comments in English (per your preference)
##   - Uses months_obs >= 9 (main) and >= 6 (robustness)
## ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(broom)
})

## ---- Paths ----
base_path <- "herbOI2015-2024"
if (dir.exists("/mnt/data")) {
  # optional: if you keep files in the ChatGPT sandbox
  # base_path <- "/mnt/data/herbOI2015-2024"
}

species_files <- tibble::tribble(
  ~species,     ~file,
  "BlackBear",  "BlackBearOI2015-2024DBSCANv2.csv",
  "Goat",       "GoatOI2015-2024DBSCANv2.csv",
  "Macaque",    "MacaqueOI2015-2024DBSCANv2.csv",
  "Muntjac",    "MuntjacOI2015-2024DBSCANv2.csv",
  "Sambar",     "SambarOI2015-2024DBSCANv2.csv",
  "WildBoar",   "WildBoarOI2015-2024DBSCANv2.csv"
)

## ---- Helpers ----
assign_alt_zone <- function(alt) {
  case_when(
    alt < 300  ~ "E1",
    alt < 800  ~ "E2",
    alt < 1200 ~ "E3",
    alt < 2000 ~ "E4",
    TRUE       ~ "E5"
  )
}

month_cols_detect <- function(df) {
  # detect columns like "2015-09"
  nm <- names(df)
  nm[str_detect(nm, "^\\d{4}-\\d{2}$")]
}

read_one_species <- function(species, file) {
  path <- file.path(base_path, file)
  message("[READ] ", species, " <- ", path)
  df <- readr::read_csv(path, show_col_types = FALSE)
  df <- df %>%
    mutate(
      species = species,
      ALT_zone = assign_alt_zone(ALT)
    )
  df
}

## ---- 0) Load all species ----
dat_list <- pmap(species_files, read_one_species)
names(dat_list) <- species_files$species

## ---- 1) Schema consistency checks ----
core_cols <- c("COUNTRY","SITE","CID","AREA","DS_cluster","DS_cluster_regional","ALT","X","Y","species","ALT_zone")

schema_tbl <- imap_dfr(dat_list, ~{
  tibble(
    species = .y,
    n_rows  = nrow(.x),
    n_cols  = ncol(.x),
    month_cols = paste0(month_cols_detect(.x) %>% head(3), collapse = ", "),
    has_core = all(core_cols %in% names(.x))
  )
})
print(schema_tbl)

stopifnot(all(schema_tbl$has_core))

# Check CID set consistency across species
cid_sets <- imap(dat_list, ~ sort(unique(.x$CID)))
cid_ref  <- cid_sets[[1]]
cid_same <- map_lgl(cid_sets, ~ identical(.x, cid_ref))
if (!all(cid_same)) {
  warning("CID sets are NOT identical across species. This is allowed, but double-check merges.")
}

## ---- 2) Pivot to long monthly table ----
to_long_monthly <- function(df) {
  mcols <- month_cols_detect(df)
  df %>%
    pivot_longer(
      cols = all_of(mcols),
      names_to = "yyyymm",
      values_to = "OI"
    ) %>%
    mutate(
      yyyymm = ym(yyyymm),
      year = year(yyyymm),
      month = month(yyyymm),
      # IMPORTANT: keep NA as missing effort; 0 as valid zero detection
      OI = as.numeric(OI)
    )
}

dat_long <- map_dfr(dat_list, to_long_monthly)

## ---- 3) Camera-year summaries (months_obs, annual_sum, annual_mean) ----
cam_year <- dat_long %>%
  group_by(species, CID, COUNTRY, SITE, AREA, DS_cluster, DS_cluster_regional, ALT, ALT_zone, X, Y, year) %>%
  summarise(
    months_obs = sum(!is.na(OI)),
    months_pos = sum(!is.na(OI) & OI > 0),
    annual_sum = sum(OI, na.rm = TRUE),
    annual_mean = if_else(months_obs > 0, annual_sum / months_obs, NA_real_),
    .groups = "drop"
  )

## ---- 4) Zone-year tables (for trend + plots) ----
make_zone_year <- function(cam_year_df, threshold) {
  cam_year_df %>%
    filter(months_obs >= threshold) %>%
    group_by(species, ALT_zone, year) %>%
    summarise(
      I_zone_all = sum(annual_sum, na.rm = TRUE),
      effort_months = sum(months_obs, na.rm = TRUE),
      I_rate = if_else(effort_months > 0, I_zone_all / effort_months, NA_real_),
      n_cam_year = n(),  # number of camera-year records after threshold
      .groups = "drop"
    ) %>%
    mutate(threshold = threshold)
}

zone_year_9 <- make_zone_year(cam_year, 9)
zone_year_6 <- make_zone_year(cam_year, 6)
zone_year   <- bind_rows(zone_year_9, zone_year_6)

## ---- 5) Trend slopes per species x zone (log1p(I_rate) ~ year_c) ----
fit_trend <- function(df) {
  df %>%
    group_by(species, ALT_zone, threshold) %>%
    filter(!is.na(I_rate)) %>%
    mutate(year_c = year - min(year, na.rm = TRUE)) %>%
    group_modify(~{
      if (nrow(.x) < 4) return(tibble())  # require enough years
      m <- lm(log1p(I_rate) ~ year_c, data = .x)
      out <- broom::tidy(m) %>%
        filter(term == "year_c") %>%
        transmute(
          slope = estimate,
          se = std.error,
          p = p.value,
          n_year = nrow(.x),
          year_min = min(.x$year),
          year_max = max(.x$year)
        )
      out
    }) %>%
    ungroup()
}

trend_tbl <- fit_trend(zone_year)

readr::write_csv(trend_tbl, "trend_slopes_log1p_Irate_by_zone_threshold.csv")
readr::write_csv(zone_year,  "zone_year_Irate_effort_threshold.csv")

## ---- 5b) Robustness: compare slopes between thresholds (9 vs 6) ----
trend_wide <- trend_tbl %>%
  select(species, ALT_zone, threshold, slope) %>%
  pivot_wider(names_from = threshold, values_from = slope, names_prefix = "th_")

robust_corr <- trend_wide %>%
  group_by(species) %>%
  summarise(
    cor_9_6 = cor(th_9, th_6, use = "complete.obs"),
    .groups = "drop"
  )
print(robust_corr)
readr::write_csv(robust_corr, "robustness_slope_correlation_9_vs_6.csv")

## ---- 6) Plot: annual activity intensity time series (I_rate) ----
p_rate <- zone_year %>%
  ggplot(aes(x = year, y = I_rate, group = interaction(species, ALT_zone))) +
  geom_line() +
  facet_grid(species ~ ALT_zone, scales = "free_y") +
  theme_bw() +
  labs(x = "Year", y = "I_rate = I_zone_all / effort_months", title = "Zone-year activity intensity (rate)")

ggsave("Fig_zone_year_Irate_facets.png", p_rate, width = 14, height = 10, dpi = 300)

## ---- 7) tCOG, sCOG, activity entropy (yearly) ----
# tCOG and entropy use monthly totals across cameras (after threshold)
month_mid_doy <- function(y, m) {
  # use middle day of month as representative time
  as.integer(yday(as.Date(sprintf("%d-%02d-15", y, m))))
}

calc_cog_entropy <- function(dat_long_df, threshold) {
  # filter by camera-year threshold first
  keep_cam_year <- cam_year %>%
    filter(months_obs >= threshold) %>%
    transmute(species, CID, year)
  
  dat_long_df %>%
    inner_join(keep_cam_year, by = c("species","CID","year")) %>%
    group_by(species, ALT_zone, year, month) %>%
    summarise(I_m = sum(OI, na.rm = TRUE), .groups = "drop") %>%
    group_by(species, ALT_zone, year) %>%
    summarise(
      I_year = sum(I_m, na.rm = TRUE),
      # tCOG in DOY (weighted mean of month-mid DOY)
      tCOG_DOY = {
        doy <- month_mid_doy(year[1], month)
        if (sum(I_m, na.rm = TRUE) > 0) sum(doy * I_m, na.rm = TRUE) / sum(I_m, na.rm = TRUE) else NA_real_
      },
      # Shannon entropy of monthly distribution (standardized by log(12))
      H = {
        if (sum(I_m, na.rm = TRUE) > 0) {
          p <- I_m / sum(I_m, na.rm = TRUE)
          -sum(p * log(p), na.rm = TRUE)
        } else NA_real_
      },
      H_std = if_else(!is.na(H), H / log(12), NA_real_),
      .groups = "drop"
    ) %>%
    mutate(threshold = threshold)
}

cogent_9 <- calc_cog_entropy(dat_long, 9)
cogent_6 <- calc_cog_entropy(dat_long, 6)
cogent   <- bind_rows(cogent_9, cogent_6)

# sCOG along altitude gradient: weighted mean ALT (camera-level annual_sum)
calc_sCOG <- function(cam_year_df, threshold) {
  cam_year_df %>%
    filter(months_obs >= threshold) %>%
    group_by(species, year) %>%
    summarise(
      I_year = sum(annual_sum, na.rm = TRUE),
      sCOG_ALT = if_else(sum(annual_sum, na.rm = TRUE) > 0,
                         sum(ALT * annual_sum, na.rm = TRUE) / sum(annual_sum, na.rm = TRUE),
                         NA_real_),
      .groups = "drop"
    ) %>%
    mutate(threshold = threshold)
}

sCOG <- bind_rows(
  calc_sCOG(cam_year, 9),
  calc_sCOG(cam_year, 6)
)

readr::write_csv(cogent, "tCOG_entropy_by_zone_threshold.csv")
readr::write_csv(sCOG,   "sCOG_ALT_by_species_threshold.csv")

## ---- 8) Simple hypothesis tests (examples you can expand) ----
# Example A: Is slope > 0 more common in lower altitude zones?
# Here we correlate slope with zone midpoint altitude
zone_mid <- tibble(
  ALT_zone = c("E1","E2","E3","E4","E5"),
  alt_mid  = c(150, 550, 1000, 1600, 2500)
)

trend_with_alt <- trend_tbl %>%
  left_join(zone_mid, by = "ALT_zone")

# Correlation test per species and threshold
cor_tests <- trend_with_alt %>%
  group_by(species, threshold) %>%
  summarise(
    cor = cor(slope, alt_mid, use = "complete.obs"),
    p = cor.test(slope, alt_mid)$p.value,
    n = sum(!is.na(slope)),
    .groups = "drop"
  )

print(cor_tests)
readr::write_csv(cor_tests, "correlation_slope_vs_altmid_by_species_threshold.csv")

# Example B: Trend significance table (p-values already in trend_tbl)
sig_summary <- trend_tbl %>%
  mutate(sig = case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ ""
  )) %>%
  arrange(species, ALT_zone, threshold)

readr::write_csv(sig_summary, "trend_significance_table.csv")


# ============================================================
# 02_build_annual_RAI_station_year_v3.R
#
# Purpose:
# Build station-year annual RAI tables from monthly long table.
#
# Main annual RAI:
#   annual_RAI = sum(D_est) / sum(H) * 2400
#
# Equivalent:
#   annual_RAI = 2.4 * sum(OI_1000h * H) / sum(H)
#
# Robustness metric:
#   mean_monthly_RAI = arithmetic mean of monthly RAI values
#                     across valid observed months
#
# Notes:
# - Rows with H <= 0 or missing H are not treated as valid observations.
# - D_est is used for annual RAI because D was reconstructed from OI and H.
# - D is retained only as a diagnostic rounded count.
# ============================================================

rm(list = ls())

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(forcats)

# ============================================================
# 0) Paths
# ============================================================

base_dir <- "G:/My Drive/R/R_2023-thesis/herbOI2015-2024"

v3_dir <- file.path(base_dir, "animal_RAI_v3_from_raw_xlsx")

monthly_path <- file.path(
  v3_dir,
  "animal_RAI_2015_2024_monthly_long_v3.csv"
)

out_dir <- file.path(v3_dir, "annual_station_year_outputs_v3")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1) Settings
# ============================================================

species_levels_all <- c(
  "Sambar", "Muntjac", "Serow", "Macaque", "WildBoar", "BlackBear"
)

species_levels_main <- c(
  "Sambar", "Muntjac", "Serow", "Macaque", "WildBoar"
)

zone_levels <- c("E1", "E2", "E3", "E4", "E5")

settings <- list(
  main_min_months = 9,
  alt_min_months = 6
)

# ============================================================
# 2) Read monthly long table
# ============================================================

monthly_raw <- readr::read_csv(monthly_path, show_col_types = FALSE)

monthly <- monthly_raw %>%
  mutate(
    species = as.character(species),
    species = factor(species, levels = species_levels_all),
    
    CID = as.character(CID),
    year = as.integer(year),
    month = as.integer(month),
    ym = sprintf("%04d-%02d", year, month),
    
    H = suppressWarnings(as.numeric(H)),
    OI_1000h = suppressWarnings(as.numeric(OI_1000h)),
    D_est = suppressWarnings(as.numeric(D_est)),
    D = suppressWarnings(as.numeric(D)),
    RAI = suppressWarnings(as.numeric(RAI)),
    
    alt = suppressWarnings(as.numeric(alt)),
    Zone = as.character(alt_zone),
    Zone = factor(Zone, levels = zone_levels),
    
    X = suppressWarnings(as.numeric(X)),
    Y = suppressWarnings(as.numeric(Y)),
    
    valid_obs_species = as.logical(valid_obs_species),
    
    # Conservative operational flag.
    # This is the broader station-month effort definition.
    valid_obs_total = !is.na(H) & H > 0,
    
    # Explicit QC flag: OI exists but H cannot be used.
    H_invalid_but_OI_present = !is.na(OI_1000h) & (is.na(H) | H <= 0)
  )

# ============================================================
# 3) Build equal-count elevation quintiles
# ============================================================

camera_alt_lookup <- monthly %>%
  distinct(CID, alt) %>%
  filter(!is.na(alt)) %>%
  arrange(alt) %>%
  mutate(
    alt_quintile_num = dplyr::ntile(alt, 5),
    alt_quintile = paste0("Q", alt_quintile_num)
  )

quintile_ranges <- camera_alt_lookup %>%
  group_by(alt_quintile_num, alt_quintile) %>%
  summarise(
    n_camera = n_distinct(CID),
    alt_min = min(alt, na.rm = TRUE),
    alt_max = max(alt, na.rm = TRUE),
    alt_median = median(alt, na.rm = TRUE),
    .groups = "drop"
  )

monthly <- monthly %>%
  left_join(
    camera_alt_lookup %>% select(CID, alt_quintile_num, alt_quintile),
    by = "CID"
  ) %>%
  mutate(
    alt_quintile = factor(alt_quintile, levels = paste0("Q", 1:5))
  )

readr::write_csv(
  quintile_ranges,
  file.path(out_dir, "QC_altitude_quintile_ranges_v3.csv")
)

# ============================================================
# 4) QC before annual aggregation
# ============================================================

qc_H_invalid_but_OI_present <- monthly %>%
  filter(H_invalid_but_OI_present) %>%
  select(
    species, species_cn, CID, year, month, ym,
    OI_1000h, H,
    X, Y, alt, Zone,
    office, workstation, station_type, macro_region_raw
  ) %>%
  arrange(CID, year, month, species)

qc_monthly_summary <- monthly %>%
  summarise(
    n_rows = n(),
    n_species = n_distinct(species),
    n_CID = n_distinct(CID),
    n_year = n_distinct(year),
    n_month_rows_species_valid = sum(valid_obs_species, na.rm = TRUE),
    n_month_rows_total_valid = sum(valid_obs_total, na.rm = TRUE),
    n_H_invalid_but_OI_present = sum(H_invalid_but_OI_present, na.rm = TRUE),
    n_missing_Zone = sum(is.na(Zone)),
    n_missing_alt_quintile = sum(is.na(alt_quintile)),
    .groups = "drop"
  )

readr::write_csv(
  qc_H_invalid_but_OI_present,
  file.path(out_dir, "QC_H_invalid_but_OI_present_v3.csv")
)

readr::write_csv(
  qc_monthly_summary,
  file.path(out_dir, "QC_monthly_input_summary_v3.csv")
)

# ============================================================
# 5) Function: build station-year annual RAI
# ============================================================

build_station_year <- function(monthly_df,
                               effort_type = c("species", "total"),
                               min_months = 9) {
  
  effort_type <- match.arg(effort_type)
  
  out <- monthly_df %>%
    mutate(
      is_obs_effort = case_when(
        effort_type == "species" ~ valid_obs_species,
        effort_type == "total"   ~ valid_obs_total,
        TRUE ~ FALSE
      ),
      
      # Within valid effort months, missing OI is treated differently
      # depending on effort definition.
      #
      # Species effort:
      #   valid months require non-missing OI and H > 0.
      #
      # Total effort:
      #   station-month is valid if H > 0; species-specific missing OI
      #   is treated as zero detection.
      D_effort = case_when(
        is_obs_effort & !is.na(D_est) ~ D_est,
        is_obs_effort & is.na(D_est)  ~ 0,
        TRUE ~ NA_real_
      ),
      
      OI_effort = case_when(
        is_obs_effort & !is.na(OI_1000h) ~ OI_1000h,
        is_obs_effort & is.na(OI_1000h)  ~ 0,
        TRUE ~ NA_real_
      ),
      
      RAI_effort = case_when(
        is_obs_effort & !is.na(RAI) ~ RAI,
        is_obs_effort & is.na(RAI)  ~ 0,
        TRUE ~ NA_real_
      ),
      
      H_effort = if_else(is_obs_effort, H, NA_real_)
    ) %>%
    group_by(
      species, species_cn,
      CID, X, Y, alt, Zone,
      alt_quintile_num, alt_quintile,
      year
    ) %>%
    summarise(
      months_obs = sum(is_obs_effort, na.rm = TRUE),
      months_pos = sum(is_obs_effort & !is.na(D_effort) & D_effort > 0, na.rm = TRUE),
      months_zero = sum(is_obs_effort & !is.na(D_effort) & D_effort == 0, na.rm = TRUE),
      months_missing = 12 - months_obs,
      
      H_total = sum(H_effort, na.rm = TRUE),
      D_est_total = sum(D_effort, na.rm = TRUE),
      D_total_rounded = round(D_est_total),
      D_total_round_error = abs(D_est_total - D_total_rounded),
      
      # Main response:
      # annual RAI based on total reconstructed detections and total effort.
      annual_RAI = if_else(
        H_total > 0,
        D_est_total / H_total * 2400,
        NA_real_
      ),
      
      # Equivalent weighted-OI expression.
      annual_RAI_weighted_OI = if_else(
        H_total > 0,
        2.4 * sum(OI_effort * H_effort, na.rm = TRUE) / H_total,
        NA_real_
      ),
      
      # Robustness response:
      # arithmetic mean of monthly RAI across valid observed months.
      mean_monthly_RAI = if_else(
        months_obs > 0,
        mean(RAI_effort, na.rm = TRUE),
        NA_real_
      ),
      
      mean_monthly_OI_1000h = if_else(
        months_obs > 0,
        mean(OI_effort, na.rm = TRUE),
        NA_real_
      ),
      
      .groups = "drop"
    ) %>%
    mutate(
      effort_type = effort_type,
      min_months = min_months,
      pass_min_months = months_obs >= min_months,
      
      species = factor(species, levels = species_levels_all),
      Zone = factor(Zone, levels = zone_levels),
      alt_quintile = factor(alt_quintile, levels = paste0("Q", 1:5))
    ) %>%
    filter(pass_min_months)
  
  return(out)
}

# ============================================================
# 6) Build annual station-year datasets
# ============================================================

annual_main_species_m9 <- build_station_year(
  monthly_df = monthly,
  effort_type = "species",
  min_months = settings$main_min_months
)

annual_species_m6 <- build_station_year(
  monthly_df = monthly,
  effort_type = "species",
  min_months = settings$alt_min_months
)

annual_total_m9 <- build_station_year(
  monthly_df = monthly,
  effort_type = "total",
  min_months = settings$main_min_months
)

annual_all_settings <- bind_rows(
  annual_main_species_m9 %>% mutate(analysis_setting = "main_speciesEffort_m9"),
  annual_species_m6 %>% mutate(analysis_setting = "robust_speciesEffort_m6"),
  annual_total_m9 %>% mutate(analysis_setting = "robust_totalEffort_m9")
)

# Main paper species only
annual_main5_species_m9 <- annual_main_species_m9 %>%
  filter(species %in% species_levels_main) %>%
  mutate(species = factor(species, levels = species_levels_main))

annual_main5_species_m6 <- annual_species_m6 %>%
  filter(species %in% species_levels_main) %>%
  mutate(species = factor(species, levels = species_levels_main))

annual_main5_total_m9 <- annual_total_m9 %>%
  filter(species %in% species_levels_main) %>%
  mutate(species = factor(species, levels = species_levels_main))

annual_main5_all_settings <- annual_all_settings %>%
  filter(species %in% species_levels_main) %>%
  mutate(species = factor(species, levels = species_levels_main))

# ============================================================
# 7) QC after annual aggregation
# ============================================================

qc_annual_summary_by_setting <- annual_all_settings %>%
  group_by(analysis_setting, effort_type, min_months, species) %>%
  summarise(
    n_station_year = n(),
    n_CID = n_distinct(CID),
    n_year = n_distinct(year),
    mean_months_obs = mean(months_obs, na.rm = TRUE),
    min_months_obs = min(months_obs, na.rm = TRUE),
    max_months_obs = max(months_obs, na.rm = TRUE),
    mean_H_total = mean(H_total, na.rm = TRUE),
    mean_annual_RAI = mean(annual_RAI, na.rm = TRUE),
    max_annual_RAI = max(annual_RAI, na.rm = TRUE),
    .groups = "drop"
  )

qc_annual_by_zone <- annual_main5_species_m9 %>%
  group_by(species, Zone) %>%
  summarise(
    n_station_year = n(),
    n_CID = n_distinct(CID),
    n_year = n_distinct(year),
    mean_annual_RAI = mean(annual_RAI, na.rm = TRUE),
    median_annual_RAI = median(annual_RAI, na.rm = TRUE),
    max_annual_RAI = max(annual_RAI, na.rm = TRUE),
    .groups = "drop"
  )

qc_annual_RAI_equivalence <- annual_all_settings %>%
  mutate(
    diff_main_vs_weighted = annual_RAI - annual_RAI_weighted_OI,
    abs_diff_main_vs_weighted = abs(diff_main_vs_weighted)
  ) %>%
  summarise(
    n_station_year = n(),
    max_abs_diff = max(abs_diff_main_vs_weighted, na.rm = TRUE),
    mean_abs_diff = mean(abs_diff_main_vs_weighted, na.rm = TRUE),
    .groups = "drop"
  )

qc_main_vs_mean_monthly <- annual_main5_species_m9 %>%
  group_by(species) %>%
  summarise(
    n_station_year = n(),
    cor_annual_RAI_mean_monthly_RAI = cor(
      annual_RAI,
      mean_monthly_RAI,
      use = "complete.obs"
    ),
    .groups = "drop"
  )

readr::write_csv(
  qc_annual_summary_by_setting,
  file.path(out_dir, "QC_annual_summary_by_setting_v3.csv")
)

readr::write_csv(
  qc_annual_by_zone,
  file.path(out_dir, "QC_annual_main5_by_zone_v3.csv")
)

readr::write_csv(
  qc_annual_RAI_equivalence,
  file.path(out_dir, "QC_annual_RAI_equivalence_v3.csv")
)

readr::write_csv(
  qc_main_vs_mean_monthly,
  file.path(out_dir, "QC_main_annual_RAI_vs_mean_monthly_RAI_v3.csv")
)

# ============================================================
# 8) Export annual datasets
# ============================================================

readr::write_csv(
  annual_main_species_m9,
  file.path(out_dir, "animal_RAI_2015_2024_annual_station_year_all6_speciesEffort_m9_v3.csv")
)

readr::write_csv(
  annual_species_m6,
  file.path(out_dir, "animal_RAI_2015_2024_annual_station_year_all6_speciesEffort_m6_v3.csv")
)

readr::write_csv(
  annual_total_m9,
  file.path(out_dir, "animal_RAI_2015_2024_annual_station_year_all6_totalEffort_m9_v3.csv")
)

readr::write_csv(
  annual_all_settings,
  file.path(out_dir, "animal_RAI_2015_2024_annual_station_year_all6_allSettings_v3.csv")
)

readr::write_csv(
  annual_main5_species_m9,
  file.path(out_dir, "animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3.csv")
)

readr::write_csv(
  annual_main5_species_m6,
  file.path(out_dir, "animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m6_v3.csv")
)

readr::write_csv(
  annual_main5_total_m9,
  file.path(out_dir, "animal_RAI_2015_2024_annual_station_year_main5_totalEffort_m9_v3.csv")
)

readr::write_csv(
  annual_main5_all_settings,
  file.path(out_dir, "animal_RAI_2015_2024_annual_station_year_main5_allSettings_v3.csv")
)

# ============================================================
# 9) Console summary
# ============================================================

message("\nDone: annual station-year RAI tables created.")
message("Output folder: ", out_dir)

message("\nMonthly input summary:")
print(qc_monthly_summary)

message("\nAnnual summary by setting:")
print(qc_annual_summary_by_setting)

message("\nAnnual RAI equivalence check:")
print(qc_annual_RAI_equivalence)

message("\nCorrelation between annual_RAI and mean_monthly_RAI:")
print(qc_main_vs_mean_monthly)

if (nrow(qc_H_invalid_but_OI_present) > 0) {
  message("\nNote: Some rows had OI present but invalid H and were excluded from annual RAI.")
  message("See: QC_H_invalid_but_OI_present_v3.csv")
}
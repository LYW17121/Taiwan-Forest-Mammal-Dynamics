# ============================================================
# 01_build_animal_monthly_long_from_raw_xlsx.R
#
# Purpose:
# Convert raw Excel workbooks of monthly OI and camera operating hours
# into an analysis-ready monthly long table for annual RAI calculation.
#
# Output:
# - animal_RAI_2015_2024_monthly_long_v3.csv
# - camera_hours_2015_2024_monthly_long_v3.csv
# - QC_unmatched_locations_v3.csv
# - QC_detection_count_reconstruction_v3.csv
# ============================================================

rm(list = ls())

library(readxl)
library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)

# ============================================================
# 0) Paths
# ============================================================

base_dir <- "G:/My Drive/R/R_2023-thesis/herbOI2015-2024"

hours_path <- file.path(
  base_dir,
  "2015年9月-2024年7月野生動物長期監測計畫315相機工作時數20241020更新.xlsx"
)

oi_path <- file.path(
  base_dir,
  "2015年9月-2024年7月野生動物長期監測計畫315相機樣點動物OI20241020更新.xlsx"
)

loc_path <- file.path(
  base_dir,
  "CTS_ALL_LOCATIONS.csv"
)

out_dir <- file.path(base_dir, "animal_RAI_v3_from_raw_xlsx")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1) Global settings
# ============================================================

start_month <- as.Date("2015-09-01")
end_month   <- as.Date("2024-07-01")

month_seq <- seq.Date(from = start_month, to = end_month, by = "month")

month_lookup <- tibble(
  month_index = seq_along(month_seq),
  ym = format(month_seq, "%Y-%m"),
  year = as.integer(format(month_seq, "%Y")),
  month = as.integer(format(month_seq, "%m"))
)

n_months <- nrow(month_lookup)

target_species <- tibble::tribble(
  ~species_cn, ~species,
  "水鹿",     "Sambar",
  "山羌",     "Muntjac",
  "獼猴",     "Macaque",
  "山羊",     "Serow",
  "野豬",     "WildBoar",
  "黑熊",     "BlackBear"
)

species_levels <- c("Sambar", "Muntjac", "Serow", "Macaque", "WildBoar", "BlackBear")

# ============================================================
# 2) Helper functions
# ============================================================

clean_cid <- function(x) {
  x %>%
    as.character() %>%
    str_trim() %>%
    str_remove("\\s*\\(.*\\)$")
}

make_alt_zone <- function(alt) {
  case_when(
    is.na(alt) ~ NA_character_,
    alt < 300  ~ "E1",
    alt < 800  ~ "E2",
    alt < 1200 ~ "E3",
    alt < 2000 ~ "E4",
    TRUE       ~ "E5"
  )
}

parse_numeric_safe <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  x[x %in% c("", "-", "NA", "NaN", "NULL")] <- NA_character_
  suppressWarnings(readr::parse_number(x))
}

# ============================================================
# 3) Read location table
# ============================================================

locations <- readr::read_csv(loc_path, show_col_types = FALSE) %>%
  mutate(
    CID = clean_cid(CID),
    X = suppressWarnings(as.numeric(X)),
    Y = suppressWarnings(as.numeric(Y)),
    ALT_loc = suppressWarnings(as.numeric(ALT)),
    alt_zone = make_alt_zone(ALT_loc)
  ) %>%
  select(
    CID,
    X, Y,
    ALT_loc,
    alt_zone,
    everything()
  ) %>%
  distinct(CID, .keep_all = TRUE)

# ============================================================
# 4) Read camera-hour workbook and convert to long format
# ============================================================

hours_raw <- readxl::read_excel(
  hours_path,
  sheet = "相機運作時數",
  col_names = TRUE,
  col_types = "text"
)

# Expected structure:
# columns 1–4: metadata
# columns 5 onward: monthly camera operating hours from 2015-09 to 2024-07

if ((ncol(hours_raw) - 4) != n_months) {
  stop(
    "Camera-hour workbook has unexpected number of monthly columns.\n",
    "Expected: ", n_months, "\n",
    "Detected: ", ncol(hours_raw) - 4
  )
}

hour_month_cols <- names(hours_raw)[5:ncol(hours_raw)]

hour_col_lookup <- tibble(
  month_col = hour_month_cols,
  month_index = seq_along(hour_month_cols)
) %>%
  left_join(month_lookup, by = "month_index")

hours_long <- hours_raw %>%
  rename(
    branch = 1,
    workstation = 2,
    CID_raw = 3,
    station_type_hours = 4
  ) %>%
  mutate(
    CID = clean_cid(CID_raw)
  ) %>%
  pivot_longer(
    cols = all_of(hour_month_cols),
    names_to = "month_col",
    values_to = "H_raw"
  ) %>%
  left_join(hour_col_lookup, by = "month_col") %>%
  mutate(
    H = parse_numeric_safe(H_raw)
  ) %>%
  select(
    CID, CID_raw,
    year, month, ym,
    H,
    branch, workstation, station_type_hours
  )

readr::write_csv(
  hours_long,
  file.path(out_dir, "camera_hours_2015_2024_monthly_long_v3.csv")
)

# ============================================================
# 5) Read one animal OI sheet and convert to long format
# ============================================================

read_species_oi_sheet <- function(species_cn, species_en) {
  
  message("[Reading OI sheet] ", species_cn, " -> ", species_en)
  
  dat <- readxl::read_excel(
    oi_path,
    sheet = species_cn,
    col_names = FALSE,
    skip = 2,
    col_types = "text"
  )
  
  # Expected OI sheet structure after skipping the first two header rows:
  # columns 1–7: metadata
  # columns 8:(7+n_months): monthly OI
  # final column after monthly values: historical average OI_3, ignored here
  
  if (ncol(dat) < (7 + n_months)) {
    stop(
      "OI sheet has too few columns for species: ", species_cn, "\n",
      "Expected at least: ", 7 + n_months, "\n",
      "Detected: ", ncol(dat)
    )
  }
  
  meta_cols <- c(
    "office",
    "workstation",
    "CID_raw",
    "station_type",
    "macro_region_raw",
    "ALT_oi_raw",
    "protection_note"
  )
  
  month_cols <- paste0("m_", sprintf("%03d", seq_len(n_months)))
  
  names(dat)[1:7] <- meta_cols
  names(dat)[8:(7 + n_months)] <- month_cols
  
  dat %>%
    select(
      all_of(meta_cols),
      all_of(month_cols)
    ) %>%
    mutate(
      species_cn = species_cn,
      species = species_en,
      CID = clean_cid(CID_raw),
      ALT_oi = parse_numeric_safe(ALT_oi_raw)
    ) %>%
    pivot_longer(
      cols = all_of(month_cols),
      names_to = "month_col",
      values_to = "OI_raw"
    ) %>%
    mutate(
      month_index = as.integer(str_remove(month_col, "m_")),
      OI_1000h = parse_numeric_safe(OI_raw)
    ) %>%
    left_join(month_lookup, by = "month_index") %>%
    select(
      species, species_cn,
      CID, CID_raw,
      year, month, ym,
      OI_1000h, OI_raw,
      ALT_oi,
      office, workstation, station_type, macro_region_raw, protection_note
    )
}

oi_long <- purrr::map2_dfr(
  target_species$species_cn,
  target_species$species,
  read_species_oi_sheet
) %>%
  mutate(
    species = factor(species, levels = species_levels)
  )

# ============================================================
# 6) Join OI with camera hours and location table
# ============================================================

animal_monthly_long <- oi_long %>%
  left_join(
    hours_long %>% select(CID, year, month, ym, H),
    by = c("CID", "year", "month", "ym")
  ) %>%
  left_join(
    locations %>% select(CID, X, Y, ALT_loc, alt_zone),
    by = "CID"
  ) %>%
  mutate(
    alt = dplyr::coalesce(ALT_loc, ALT_oi),
    alt_zone = dplyr::coalesce(alt_zone, make_alt_zone(alt)),
    
    valid_obs_species = !is.na(OI_1000h) & !is.na(H) & H > 0,
    
    # Reconstruct monthly independent detection count from OI and camera hours.
    # OI_1000h = D / H * 1000
    D_est = if_else(valid_obs_species, OI_1000h * H / 1000, NA_real_),
    D = if_else(valid_obs_species, round(D_est), NA_real_),
    D_round_error = if_else(valid_obs_species, abs(D_est - D), NA_real_),
    D_integer_ok = if_else(valid_obs_species, D_round_error < 1e-6, NA),
    
    # Monthly RAI on the 100 camera-trap day scale.
    # RAI = D / H * 2400 = OI_1000h * 2.4
    RAI = if_else(valid_obs_species, D_est / H * 2400, NA_real_),
    RAI_from_OI = if_else(valid_obs_species, OI_1000h * 2.4, NA_real_)
  ) %>%
  select(
    species, species_cn,
    CID, CID_raw,
    X, Y,
    alt, alt_zone,
    year, month, ym,
    D, D_est, D_round_error, D_integer_ok,
    H,
    OI_1000h,
    RAI,
    valid_obs_species,
    ALT_oi, ALT_loc,
    office, workstation, station_type, macro_region_raw, protection_note,
    everything()
  )

# Add total-effort flag across the six retained species.
# This does not decide the final analysis setting yet; it only stores a useful station-month flag.
total_effort_flag <- animal_monthly_long %>%
  group_by(CID, year, month, ym) %>%
  summarise(
    valid_obs_total_6species = any(valid_obs_species, na.rm = TRUE),
    .groups = "drop"
  )

animal_monthly_long <- animal_monthly_long %>%
  left_join(total_effort_flag, by = c("CID", "year", "month", "ym"))

# ============================================================
# 7) QC tables
# ============================================================

qc_unmatched_locations <- animal_monthly_long %>%
  filter(is.na(X) | is.na(Y) | is.na(ALT_loc)) %>%
  distinct(CID, CID_raw, ALT_oi, species, species_cn) %>%
  arrange(CID, species)

qc_detection_count <- animal_monthly_long %>%
  filter(valid_obs_species) %>%
  summarise(
    n_valid_month_rows = n(),
    n_bad_integer_reconstruction = sum(!D_integer_ok, na.rm = TRUE),
    max_D_round_error = max(D_round_error, na.rm = TRUE),
    mean_D_round_error = mean(D_round_error, na.rm = TRUE),
    n_missing_H_with_valid_OI = sum(!is.na(OI_1000h) & (is.na(H) | H <= 0), na.rm = TRUE),
    .groups = "drop"
  )

qc_detection_count_by_species <- animal_monthly_long %>%
  filter(valid_obs_species) %>%
  group_by(species) %>%
  summarise(
    n_valid_month_rows = n(),
    n_bad_integer_reconstruction = sum(!D_integer_ok, na.rm = TRUE),
    max_D_round_error = max(D_round_error, na.rm = TRUE),
    mean_D_round_error = mean(D_round_error, na.rm = TRUE),
    .groups = "drop"
  )

qc_bad_detection_rows <- animal_monthly_long %>%
  filter(valid_obs_species, !D_integer_ok) %>%
  arrange(desc(D_round_error)) %>%
  select(
    species, CID, year, month, ym,
    OI_1000h, H, D_est, D, D_round_error,
    X, Y, alt, alt_zone
  )

qc_join_summary <- animal_monthly_long %>%
  summarise(
    n_rows = n(),
    n_species = n_distinct(species),
    n_CID = n_distinct(CID),
    n_CID_with_location = n_distinct(CID[!is.na(X) & !is.na(Y)]),
    n_CID_without_location = n_distinct(CID[is.na(X) | is.na(Y)]),
    n_valid_species_months = sum(valid_obs_species, na.rm = TRUE),
    n_missing_H_when_OI_present = sum(!is.na(OI_1000h) & (is.na(H) | H <= 0), na.rm = TRUE),
    .groups = "drop"
  )

# ============================================================
# 8) Export
# ============================================================

readr::write_csv(
  animal_monthly_long,
  file.path(out_dir, "animal_RAI_2015_2024_monthly_long_v3.csv")
)

readr::write_csv(
  qc_unmatched_locations,
  file.path(out_dir, "QC_unmatched_locations_v3.csv")
)

readr::write_csv(
  qc_detection_count,
  file.path(out_dir, "QC_detection_count_reconstruction_v3.csv")
)

readr::write_csv(
  qc_detection_count_by_species,
  file.path(out_dir, "QC_detection_count_reconstruction_by_species_v3.csv")
)

readr::write_csv(
  qc_bad_detection_rows,
  file.path(out_dir, "QC_bad_detection_reconstruction_rows_v3.csv")
)

readr::write_csv(
  qc_join_summary,
  file.path(out_dir, "QC_join_summary_v3.csv")
)

# ============================================================
# 9) Console summary
# ============================================================

message("\nDone: animal monthly long table created.")
message("Output folder: ", out_dir)

print(qc_join_summary)
print(qc_detection_count)
print(qc_detection_count_by_species)

if (nrow(qc_unmatched_locations) > 0) {
  message("\nWarning: some CID values were not matched to CTS_ALL_LOCATIONS.csv.")
  message("Please check: QC_unmatched_locations_v3.csv")
}

if (nrow(qc_bad_detection_rows) > 0) {
  message("\nWarning: some OI × H / 1000 values were not close to integers.")
  message("Please check: QC_bad_detection_reconstruction_rows_v3.csv")
}


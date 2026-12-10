# Refactored from the v3 workbook and annual RAI builders.
# Join monthly OI3, camera-hours and elevation, then aggregate effort-weighted RAI.
# Uses readxl, readr, dplyr and tidyr.

# 01. Inputs and settings ----
library(readxl)
library(readr)
library(dplyr)
library(tidyr)

raw_dir <- "data/raw"
derived_dir <- "data/derived"
prefix <- "2015年9月-2024年7月野生動物長期監測計畫315相機"
hours_path <- file.path(raw_dir, paste0(prefix, "工作時數20241020更新.xlsx"))
oi_path <- file.path(raw_dir, paste0(prefix, "樣點動物OI20241020更新.xlsx"))
location_path <- file.path(raw_dir, "CTS_ALL_LOCATIONS.csv")
months <- format(seq(as.Date("2015-09-01"), as.Date("2024-07-01"), by = "month"), "%Y-%m")
sheets <- c(Sambar = "水鹿", Muntjac = "山羌", Serow = "山羊",
            Macaque = "獼猴", WildBoar = "野豬", BlackBear = "黑熊")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)

# 02. Workbook import ----
clean_cid <- function(x) trimws(sub("\\s*\\(.*\\)$", "", trimws(x)))
parse_value <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "-", "NA", "NaN", "NULL")] <- NA_character_
  value <- parse_number(x)
  if (any(!is.na(x) & !is.finite(value))) stop("Unparseable numeric entries")
  value
}

month_long <- function(x, metadata, exact = FALSE) {
  required <- length(metadata) + length(months)
  if (ncol(x) < required || (exact && ncol(x) != required)) {
    stop("Unexpected workbook column count")
  }
  x <- x[seq_len(required)]
  names(x) <- c(metadata, months)
  output <- x |>
    mutate(CID = clean_cid(CID_raw)) |>
    pivot_longer(all_of(months), names_to = "ym", values_to = "value")
  if (any(is.na(output$CID) | output$CID == "")) stop("Missing station identifier")
  if (anyDuplicated(output[c("CID", "ym")])) stop("Duplicate normalized station-month")
  output
}

hours_raw <- read_excel(hours_path, sheet = "相機運作時數", col_types = "text")
month_year <- as.integer(substr(months, 1, 4))
month_number <- as.integer(substr(months, 6, 7))
expected_hours <- paste0(month_year, "年", month_number, "月")
if (!identical(names(hours_raw), c("分署", "工作站", "相機位置名稱", "樣點類型",
                                   expected_hours))) stop("Unexpected camera-hour header")
hours <- hours_raw |>
  month_long(c("branch", "workstation", "CID_raw", "station_type_hours"), exact = TRUE) |>
  transmute(CID, ym, H = parse_value(value))

oi <- bind_rows(lapply(names(sheets), function(sp) {
  sheet <- sheets[[sp]]
  header <- read_excel(oi_path, sheet = sheet, range = cell_rows(1:2),
                       col_names = FALSE, col_types = "text", .name_repair = "minimal")
  monthly_columns <- 7L + seq_along(months)
  # Four species sheets omit the 2024 year cell but retain January–July month labels.
  year_starts <- !duplicated(month_year)
  required_year_labels <- year_starts & (month_year < 2024L | sp %in% c("Sambar", "BlackBear"))
  if (ncol(header) < max(monthly_columns) ||
      !identical(sub("年$", "", unname(unlist(header[1, monthly_columns[required_year_labels]]))),
                 as.character(month_year[required_year_labels])) ||
      !identical(unname(unlist(header[2, monthly_columns])), paste0(month_number, "月"))) {
    stop("Unexpected OI3 month header in sheet: ", sheet)
  }
  read_excel(oi_path, sheet = sheet, col_names = FALSE, skip = 2,
             col_types = "text", .name_repair = "minimal") |>
    month_long(c("office", "workstation", "CID_raw", "station_type",
                 "macro_region_raw", "ALT_oi_raw", "protection_note")) |>
    transmute(species = sp, CID, CID_raw, ym, OI_1000h = parse_value(value),
              ALT_oi = parse_value(ALT_oi_raw))
}))

locations <- read_csv(location_path, col_types = cols(.default = col_character())) |>
  transmute(CID = clean_cid(CID), ALT_loc = parse_value(ALT)) |>
  distinct()
if (any(is.na(locations$CID) | locations$CID == "") || anyDuplicated(locations$CID)) {
  stop("Invalid or conflicting location identifiers")
}
if (any(hours$H < 0, na.rm = TRUE) || any(oi$OI_1000h < 0, na.rm = TRUE)) {
  stop("Negative effort or OI3")
}

# 03. Monthly observations ----
monthly <- oi |>
  left_join(hours, by = c("CID", "ym")) |>
  left_join(locations, by = "CID") |>
  mutate(
    year = as.integer(substr(ym, 1, 4)),
    month = as.integer(substr(ym, 6, 7)),
    alt = coalesce(ALT_loc, ALT_oi),
    Zone = cut(alt, c(-Inf, 300, 800, 1200, 2000, Inf),
               right = FALSE, labels = paste0("E", 1:5)),
    valid_obs_total = !is.na(H) & H > 0,
    valid_obs_species = valid_obs_total & !is.na(OI_1000h),
    D_est = if_else(valid_obs_species, OI_1000h * H / 1000, NA_real_),
    D = round(D_est),
    RAI = if_else(valid_obs_species, 2.4 * OI_1000h, NA_real_)
  )
elevation_conflicts <- monthly |>
  filter(!is.na(alt)) |>
  distinct(CID, alt) |>
  count(CID) |>
  filter(n > 1)
if (nrow(elevation_conflicts)) stop("Conflicting elevations for a normalized station ID")
qc_monthly <- monthly |>
  group_by(species) |>
  summarise(rows = n(), species_valid = sum(valid_obs_species),
            total_valid = sum(valid_obs_total), missing_alt = sum(is.na(alt)),
            OI_without_effort = sum(!is.na(OI_1000h) & !valid_obs_total),
            .groups = "drop")
print(qc_monthly, n = Inf)
write_csv(qc_monthly, file.path(derived_dir, "monthly_qc.csv"))
write_csv(monthly, file.path(derived_dir, "animal_monthly.csv"))

# 04. Annual aggregation ----
aggregate_annual <- function(data, effort) {
  eligible <- if (effort == "species") data$valid_obs_species else data$valid_obs_total
  data[eligible, ] |>
    group_by(species, CID, year) |>
    summarise(
      alt = first(alt[!is.na(alt)]),
      Zone = first(Zone[!is.na(Zone)]),
      months_obs = n(),
      H_total = sum(H),
      D_est_total = sum(coalesce(D_est, 0)),
      annual_RAI = 2400 * D_est_total / H_total,
      .groups = "drop"
    ) |>
    mutate(effort_type = effort)
}

# Valid zero OI contributes effort in both settings. Missing OI contributes only under Total effort.
annual <- bind_rows(aggregate_annual(monthly, "species"), aggregate_annual(monthly, "total"))
write_csv(annual, file.path(derived_dir, "animal_annual.csv"))
writeLines(capture.output(sessionInfo()), file.path(derived_dir, "sessionInfo_preparation.txt"))

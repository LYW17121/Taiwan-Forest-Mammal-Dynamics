# =============================================================================
# CTS_EVI_v4_1_calculate_IRG_v1.R
# Purpose:
#   Calculate IRG from CTS_MOD13Q1_MYD13Q1_EVI_NDVI_2015_2024_500m_v4_1_QA1_noGeometry.csv
#   using the irg package double-logistic workflow.
#
# Key decisions:
#   1) Use EVI as the vegetation index for fitting.
#   2) EVI/NDVI in v4.1 are already scaled to 0-1 by GEE; DO NOT divide by 10000.
#   3) SummaryQA <= 1 was already applied at pixel level in GEE.
#   4) Terra and Aqua are kept as a joint 8-day-like time series; no sensor averaging is done before IRG.
#   5) IRG is calculated from smoothed fitted EVI, then positive IRG is summarized.
# =============================================================================

options(error = NULL)
options(warn = 1)

# ---- 0) Packages ----
pkgs <- c(
  "readr", "dplyr", "tidyr", "lubridate", "stringr",
  "data.table", "ggplot2", "scales", "broom", "irg"
)
to_install <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(to_install) > 0) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

# ---- 1) Paths ----
raw_path <- "IRG2015-2024/CTS_MOD13Q1_MYD13Q1_EVI_NDVI_2015_2024_500m_v4_1_QA1_noGeometry.csv"
out_dir  <- "IRG2015-2024/CTS_IRG_v4_1_outputs"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 2) Read raw EVI table ----
evi_raw <- read_csv(raw_path, show_col_types = FALSE)

need <- c(
  "plot_id", "date", "year", "dayofyear", "month", "sensor",
  "EVI", "NDVI", "valid_pixel_count", "good_QA_fraction",
  "altitude", "alt_zone"
)
miss <- setdiff(need, names(evi_raw))
if (length(miss) > 0) stop("Missing required columns: ", paste(miss, collapse = ", "))

# ---- 3) Basic preprocessing and QC ----
# Notes:
# - v4.1 EVI is already QA-aware and scaled. Do not divide by 10000.
# - valid_pixel_count == 0 should correspond to EVI = NA.
# - We keep sensor for QC, but do not model Terra and Aqua separately.
evi_clean <- evi_raw %>%
  transmute(
    id = as.character(plot_id),
    date = as.Date(date),
    yr = as.integer(year),
    DayOfYear = as.integer(dayofyear),
    month = as.integer(month),
    sensor = as.character(sensor),
    EVI = as.numeric(EVI),
    NDVI = as.numeric(NDVI),
    valid_pixel_count = as.integer(valid_pixel_count),
    good_QA_fraction = as.numeric(good_QA_fraction),
    altitude = as.numeric(altitude),
    ALT_zone = as.character(alt_zone)
  ) %>%
  mutate(
    # Remove very small negative / invalid values for fitting. Keep raw table separately if needed.
    EVI_clean = if_else(is.finite(EVI) & EVI >= 0 & EVI <= 1, EVI, NA_real_),
    NDVI_clean = if_else(is.finite(NDVI) & NDVI >= 0 & NDVI <= 1, NDVI, NA_real_),
    ALT_zone = case_when(
      altitude < 300  ~ "E1_<300",
      altitude < 800  ~ "E2_300_800",
      altitude < 1200 ~ "E3_800_1200",
      altitude < 2000 ~ "E4_1200_2000",
      TRUE            ~ "E5_>=2000"
    ),
    ALT_zone = factor(ALT_zone, levels = c("E1_<300", "E2_300_800", "E3_800_1200", "E4_1200_2000", "E5_>=2000"))
  )

# Sensor-level check: this is only QC, not correction.
sensor_qc <- evi_clean %>%
  group_by(sensor, yr) %>%
  summarise(
    n_rows = n(),
    n_EVI = sum(!is.na(EVI_clean)),
    mean_EVI = mean(EVI_clean, na.rm = TRUE),
    median_EVI = median(EVI_clean, na.rm = TRUE),
    mean_good_QA_fraction = mean(good_QA_fraction, na.rm = TRUE),
    .groups = "drop"
  )
write_csv(sensor_qc, file.path(out_dir, "QC_sensor_year_EVI_summary.csv"))

# Station-year coverage check.
coverage <- evi_clean %>%
  group_by(id, yr, ALT_zone) %>%
  summarise(
    n_total = n(),                         # expected 46
    n_good_EVI = sum(!is.na(EVI_clean)),
    n_zero_valid_pixel = sum(valid_pixel_count == 0, na.rm = TRUE),
    mean_good_QA_fraction = mean(good_QA_fraction, na.rm = TRUE),
    altitude = first(altitude),
    .groups = "drop"
  ) %>%
  mutate(
    eligible_ge24 = n_good_EVI >= 24,
    eligible_ge30 = n_good_EVI >= 30,
    eligible_ge35 = n_good_EVI >= 35
  )
write_csv(coverage, file.path(out_dir, "QC_station_year_EVI_coverage.csv"))

coverage_zone_year <- coverage %>%
  group_by(ALT_zone, yr) %>%
  summarise(
    n_station_year = n(),
    mean_n_good_EVI = mean(n_good_EVI, na.rm = TRUE),
    median_n_good_EVI = median(n_good_EVI, na.rm = TRUE),
    min_n_good_EVI = min(n_good_EVI, na.rm = TRUE),
    pct_ge24 = mean(eligible_ge24) * 100,
    pct_ge30 = mean(eligible_ge30) * 100,
    pct_ge35 = mean(eligible_ge35) * 100,
    .groups = "drop"
  )
write_csv(coverage_zone_year, file.path(out_dir, "QC_zone_year_EVI_coverage.csv"))

# ---- 4) Build input for irg package ----
# The irg package expects NDVI, filtered, scaled, and t.
# Here NDVI = EVI_clean only for package compatibility.
# Do NOT interpret this as NDVI-based IRG. This is EVI-based IRG.

min_obs_for_fit <- 24  # preliminary threshold. Try 30 later for sensitivity.

eligible_id_year <- coverage %>%
  filter(n_good_EVI >= min_obs_for_fit) %>%
  select(id, yr)

irg_input <- evi_clean %>%
  semi_join(eligible_id_year, by = c("id", "yr")) %>%
  filter(!is.na(EVI_clean)) %>%
  group_by(id, yr, DayOfYear) %>%
  summarise(
    date = min(date),
    NDVI = mean(EVI_clean, na.rm = TRUE),          # required by irg package; actually EVI
    EVI_observed = mean(EVI_clean, na.rm = TRUE),  # explicit EVI name for later checking
    n_sensor_phase = n(),
    sensor_list = paste(sort(unique(sensor)), collapse = ";"),
    valid_pixel_count = sum(valid_pixel_count, na.rm = TRUE),
    good_QA_fraction = mean(good_QA_fraction, na.rm = TRUE),
    altitude = first(altitude),
    ALT_zone = first(ALT_zone),
    .groups = "drop"
  ) %>%
  arrange(id, yr, DayOfYear)

write_csv(
  irg_input,
  file.path(out_dir, "CTS_EVI_v4_1_input_for_irg_package.csv")
)

# Convert to data.table because irg package functions modify by reference.
ndvi <- data.table::as.data.table(irg_input)

# ---- IMPORTANT FIX ----
# Do NOT run:
# irg::filter_ndvi(ndvi)
# irg::scale_ndvi(ndvi)
#
# Reason:
# v4.1 has already been QA-filtered in GEE using SummaryQA <= 1.
# EVI is already scaled to 0–1.
# Therefore we manually create the columns expected by the later irg functions.

ndvi[, filtered := NDVI]
ndvi[, scaled := NDVI]

# Create scaled day-of-year variable t
irg::scale_doy(ndvi)

# Check before model fitting
required_for_fit <- c("id", "yr", "DayOfYear", "t", "NDVI", "filtered", "scaled")
miss_fit <- setdiff(required_for_fit, names(ndvi))

if (length(miss_fit) > 0) {
  stop("Missing columns before fitting: ", paste(miss_fit, collapse = ", "))
}

# ---- 5) Fit double logistic and calculate IRG ----

# model_start modifies ndvi by reference and adds xmidS_start / xmidA_start
irg::model_start(ndvi, id = "id", year = "yr")

mods <- irg::model_params(
  ndvi,
  returns = "models",
  id = "id",
  year = "yr",
  xmidS = "xmidS_start",
  xmidA = "xmidA_start",
  scalS = 0.05,
  scalA = 0.01
)

fit <- irg::model_ndvi(mods, observed = FALSE)

irg::calc_irg(fit)

fit_dt <- data.table::as.data.table(fit)

# Rename explicitly for interpretation
fit_dt[, EVI_fitted := fitted]
fit_dt[, IRG := irg]
fit_dt[, IRG_pos := pmax(IRG, 0)]

fit_dt[, date := as.Date(paste0(yr, "-01-01")) + (DayOfYear - 1L)]
fit_dt[, month := lubridate::month(date)]

# Add station metadata
meta_tbl <- irg_input %>%
  group_by(id) %>%
  summarise(
    altitude = first(altitude),
    ALT_zone = first(ALT_zone),
    .groups = "drop"
  )

fit_out <- fit_dt %>%
  as_tibble() %>%
  left_join(meta_tbl, by = "id", suffix = c("", "_meta"))

write_csv(
  fit_out,
  file.path(out_dir, "CTS_IRG_daily_fit_v4_1_EVI_based.csv")
)

# ---- 5) Fit double logistic and calculate IRG ----
# These function names follow the original workflow.
# filter_ndvi(), scale_ndvi(), and scale_doy() modify ndvi by reference.
irg::filter_ndvi(ndvi)
irg::scale_ndvi(ndvi)
irg::scale_doy(ndvi)

# Starting values and double logistic model.
irg::model_start(ndvi, id = "id", year = "yr")

mods <- irg::model_params(
  ndvi,
  returns = "models",
  id = "id", year = "yr",
  xmidS = "xmidS_start", xmidA = "xmidA_start",
  scalS = 0.05,
  scalA = 0.01
)

fit <- irg::model_ndvi(mods, observed = FALSE)
irg::calc_irg(fit)  # creates/updates column 'irg' by reference in fit

fit_dt <- data.table::as.data.table(fit)

# =========================================================
# ---- 6) Repair fitted output and build fit_out ----
# =========================================================

# Convert fitted output to data.table
fit_dt <- data.table::as.data.table(fit)

# 6.1 If DayOfYear is missing, reconstruct it from t
# model_ndvi(observed = FALSE) may return fitted values with t but without DayOfYear.
if (!"DayOfYear" %in% names(fit_dt)) {
  if (!"t" %in% names(fit_dt)) {
    stop("Neither DayOfYear nor t exists in fitted output.")
  }
  
  t_max <- max(fit_dt$t, na.rm = TRUE)
  
  if (t_max <= 1.01) {
    fit_dt[, DayOfYear := pmin(365L, pmax(1L, as.integer(round(t * 365))))]
  } else {
    fit_dt[, DayOfYear := pmin(365L, pmax(1L, as.integer(round(t))))]
  }
}

# 6.2 Standardize fitted EVI and IRG column names
if ("fitted" %in% names(fit_dt)) {
  fit_dt[, EVI_fitted := fitted]
} else if (!"EVI_fitted" %in% names(fit_dt)) {
  stop("No fitted or EVI_fitted column found in fit_dt.")
}

if ("irg" %in% names(fit_dt)) {
  fit_dt[, IRG := irg]
} else if (!"IRG" %in% names(fit_dt)) {
  stop("No irg or IRG column found after calc_irg().")
}

fit_dt[, IRG_pos := pmax(IRG, 0)]

# 6.3 Convert condition/list columns such as nls_error to text before as_tibble()
bad_cols <- names(fit_dt)[vapply(fit_dt, function(x) {
  is.list(x) || inherits(x, "condition")
}, logical(1))]

if (length(bad_cols) > 0) {
  for (cc in bad_cols) {
    new_cc <- paste0(cc, "_text")
    
    col_values <- fit_dt[[cc]]
    
    fit_dt[[new_cc]] <- vapply(col_values, function(z) {
      if (inherits(z, "condition")) {
        return(conditionMessage(z))
      }
      if (is.null(z) || length(z) == 0) {
        return(NA_character_)
      }
      paste(as.character(z), collapse = "; ")
    }, character(1))
    
    fit_dt[[cc]] <- NULL
  }
}

# 6.4 Convert to tibble and attach date/month/metadata
fit_out <- fit_dt %>%
  tibble::as_tibble() %>%
  mutate(
    id = as.character(id),
    yr = as.integer(yr),
    DayOfYear = as.integer(DayOfYear),
    date = as.Date(paste0(yr, "-01-01")) + lubridate::days(DayOfYear - 1L),
    month = lubridate::month(date),
    IRG_pos = pmax(IRG, 0)
  ) %>%
  left_join(
    evi_clean %>%
      distinct(id, altitude, ALT_zone),
    by = "id"
  ) %>%
  left_join(
    coverage %>%
      mutate(
        eligible_ge24 = n_good_EVI >= 24,
        eligible_ge30 = n_good_EVI >= 30,
        eligible_ge35 = n_good_EVI >= 35
      ) %>%
      select(id, yr, n_good_EVI, eligible_ge24, eligible_ge30, eligible_ge35),
    by = c("id", "yr")
  )

write_csv(
  fit_out,
  file.path(out_dir, "CTS_IRG_daily_fit_v4_1_EVI_based.csv")
)


# =========================================================
# ---- 7) Model / IRG QC ----
# =========================================================

model_qc <- fit_out %>%
  group_by(id, yr) %>%
  summarise(
    n_fit_rows = n(),
    n_EVI_fitted_NA = sum(is.na(EVI_fitted)),
    n_IRG_NA = sum(is.na(IRG)),
    prop_IRG_NA = mean(is.na(IRG)),
    n_good_EVI = first(n_good_EVI),
    ALT_zone = first(ALT_zone),
    nls_error_text = if ("nls_error_text" %in% names(.)) {
      paste(unique(na.omit(nls_error_text)), collapse = " | ")
    } else {
      NA_character_
    },
    .groups = "drop"
  ) %>%
  mutate(
    fit_ok = n_IRG_NA == 0 | prop_IRG_NA < 0.10
  )

write_csv(
  model_qc,
  file.path(out_dir, "QC_model_fit_IRG_status.csv")
)

print(
  model_qc %>%
    summarise(
      n_station_year = n(),
      n_fit_ok = sum(fit_ok, na.rm = TRUE),
      prop_fit_ok = mean(fit_ok, na.rm = TRUE),
      mean_prop_IRG_NA = mean(prop_IRG_NA, na.rm = TRUE)
    )
)

print(
  model_qc %>%
    count(ALT_zone, fit_ok)
)


# =========================================================
# ---- 8) Monthly IRG metrics, using fit_ok station-years only ----
# =========================================================

fit_ok_keys <- model_qc %>%
  filter(fit_ok) %>%
  select(id, yr)

fit_out_ok <- fit_out %>%
  semi_join(fit_ok_keys, by = c("id", "yr"))

# Ensure these names exist
if (!"IRG_pos" %in% names(fit_out_ok)) {
  fit_out_ok <- fit_out_ok %>%
    mutate(IRG_pos = pmax(IRG, 0))
}

if (!"EVI_fitted" %in% names(fit_out_ok) && "fitted" %in% names(fit_out_ok)) {
  fit_out_ok <- fit_out_ok %>%
    mutate(EVI_fitted = fitted)
}

meta_tbl <- evi_clean %>%
  distinct(id, altitude, ALT_zone)

# dpos_month = monthly sum of positive IRG
irg_month <- fit_out_ok %>%
  group_by(id, yr, month) %>%
  summarise(
    dpos_month = sum(IRG_pos, na.rm = TRUE),
    IRG_month_mean = mean(IRG, na.rm = TRUE),
    EVI_fitted_month_mean = mean(EVI_fitted, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(id, yr) %>%
  tidyr::complete(
    month = 1:12,
    fill = list(
      dpos_month = 0,
      IRG_month_mean = NA_real_,
      EVI_fitted_month_mean = NA_real_
    )
  ) %>%
  ungroup() %>%
  left_join(meta_tbl, by = "id")

write_csv(
  irg_month,
  file.path(out_dir, "CTS_IRG_monthly_v4_1_EVI_based_fitOK.csv")
)


# =========================================================
# ---- 9) Annual resource metrics ----
# =========================================================

shannon_entropy <- function(p) {
  p <- p[is.finite(p) & !is.na(p) & p > 0]
  if (length(p) == 0) return(NA_real_)
  -sum(p * log(p))
}

# 9.1 Rmax for seasonality strength S_IRG
# Use 95th percentile to reduce dominance by extreme station-years.
Rmax_global <- irg_month %>%
  group_by(id, yr) %>%
  summarise(
    R_month = max(dpos_month, na.rm = TRUE) - min(dpos_month, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  summarise(
    Rmax = quantile(R_month, 0.95, na.rm = TRUE)
  ) %>%
  pull(Rmax)

# 9.2 Annual metrics from monthly positive IRG
irg_year <- irg_month %>%
  group_by(id, yr) %>%
  mutate(
    IRG_total_tmp = sum(dpos_month, na.rm = TRUE),
    p = if_else(IRG_total_tmp > 0, dpos_month / IRG_total_tmp, NA_real_)
  ) %>%
  summarise(
    IRG_total = sum(dpos_month, na.rm = TRUE),
    H = shannon_entropy(p),
    H_norm = H / log(12),
    D_IRG = 1 - H_norm,
    Meff = exp(H),
    R_month = max(dpos_month, na.rm = TRUE) - min(dpos_month, na.rm = TRUE),
    S_IRG = D_IRG * pmin(R_month / Rmax_global, 1),
    peak_month = if (sum(dpos_month, na.rm = TRUE) > 0) {
      month[which.max(dpos_month)]
    } else {
      NA_integer_
    },
    peak_month_IRG = if (sum(dpos_month, na.rm = TRUE) > 0) {
      max(dpos_month, na.rm = TRUE)
    } else {
      NA_real_
    },
    centroid_month = if (sum(dpos_month, na.rm = TRUE) > 0) {
      sum(month * p, na.rm = TRUE)
    } else {
      NA_real_
    },
    altitude = first(altitude),
    ALT_zone = first(ALT_zone),
    .groups = "drop"
  )

# 9.3 Annual metrics from daily fitted EVI and daily IRG
evi_fit_year <- fit_out_ok %>%
  group_by(id, yr) %>%
  summarise(
    EVI_fitted_mean = mean(EVI_fitted, na.rm = TRUE),
    EVI_fitted_max = max(EVI_fitted, na.rm = TRUE),
    EVI_fitted_min = min(EVI_fitted, na.rm = TRUE),
    EVI_fitted_amp = EVI_fitted_max - EVI_fitted_min,
    IRG_peak_doy = if (sum(IRG_pos, na.rm = TRUE) > 0) {
      DayOfYear[which.max(IRG_pos)]
    } else {
      NA_integer_
    },
    IRG_peak_value = if (sum(IRG_pos, na.rm = TRUE) > 0) {
      max(IRG_pos, na.rm = TRUE)
    } else {
      NA_real_
    },
    IRG_centroid_doy = if (sum(IRG_pos, na.rm = TRUE) > 0) {
      sum(DayOfYear * IRG_pos, na.rm = TRUE) / sum(IRG_pos, na.rm = TRUE)
    } else {
      NA_real_
    },
    .groups = "drop"
  )

# 9.4 Final annual resource table
resource_year <- irg_year %>%
  left_join(evi_fit_year, by = c("id", "yr")) %>%
  left_join(
    model_qc %>%
      select(id, yr, n_good_EVI, prop_IRG_NA, fit_ok, nls_error_text),
    by = c("id", "yr")
  ) %>%
  arrange(id, yr)

write_csv(
  resource_year,
  file.path(out_dir, "CTS_resource_annual_metrics_v4_1_EVI_based_fitOK.csv")
)

# 9.5 Quick checks
print(
  resource_year %>%
    summarise(
      n_station_year = n(),
      n_station = n_distinct(id),
      min_year = min(yr),
      max_year = max(yr),
      mean_IRG_total = mean(IRG_total, na.rm = TRUE),
      mean_D_IRG = mean(D_IRG, na.rm = TRUE),
      mean_S_IRG = mean(S_IRG, na.rm = TRUE)
    )
)

print(
  resource_year %>%
    count(ALT_zone, yr)
)

cat("\nDONE. Main outputs:\n")
cat(file.path(out_dir, "CTS_IRG_daily_fit_v4_1_EVI_based.csv"), "\n")
cat(file.path(out_dir, "CTS_IRG_monthly_v4_1_EVI_based_fitOK.csv"), "\n")
cat(file.path(out_dir, "CTS_resource_annual_metrics_v4_1_EVI_based_fitOK.csv"), "\n")

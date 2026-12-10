# =============================================================================
# CTS_EVI_v4_1_calculate_IRG_v2_metric_names.R
# Purpose:
#   Calculate EVI-based IRG from CTS_MOD13Q1_MYD13Q1_EVI_NDVI_2015_2024_500m_v4_1_QA1_noGeometry.csv
#   using the irg package double-logistic workflow, with v2 standardized metric names.
#
# Major v2 naming updates:
#   EVI_observed       -> EVI_obs
#   EVI_fitted         -> EVI_fit
#   EVI_fitted_mean    -> EVI_mean
#   EVI_fitted_max     -> EVI_max
#   EVI_fitted_min     -> EVI_min
#   EVI_fitted_amp     -> EVI_amp
#   dpos_month         -> IRG_pos_month
#   IRG_total          -> IRG_sum
#   R_month            -> IRG_amp_month
#   D_IRG              -> IRG_concentration
#   S_IRG              -> IRG_seasonality_strength
#   peak_month         -> IRG_peak_month
#   peak_month_IRG     -> IRG_peak_month_value
#   centroid_month     -> IRG_centroid_month
#   fit_ok             -> IRG_fit_ok
#
# New v2 period3 metrics:
#   period3 = P1/P2/P3/P4, each covering a fixed 3-month period.
#   P1 = Jan-Mar, P2 = Apr-Jun, P3 = Jul-Sep, P4 = Oct-Dec.
#   These are intentionally called "period3" rather than "season" because
#   Taiwan's phenological structure may not align with conventional four seasons.
#
# Key decisions:
#   1) Use EVI as the vegetation index for fitting.
#   2) EVI/NDVI in v4.1 are already scaled to 0-1 by GEE; DO NOT divide by 10000.
#   3) SummaryQA <= 1 was already applied at pixel level in GEE.
#   4) Terra and Aqua are kept as a joint 8-day-like time series.
#   5) IRG is calculated from smoothed fitted EVI.
#   6) Annual green-up activity is summarized as IRG_sum = sum(IRG_pos).
# =============================================================================

options(error = NULL)
options(warn = 1)

# ---- 0) Packages ----
pkgs <- c(
  "readr", "dplyr", "tidyr", "lubridate", "stringr",
  "data.table", "ggplot2", "scales", "broom", "irg", "tibble"
)

to_install <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(to_install) > 0) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))


# ---- 1) Paths ----
raw_path <- "R_2023-thesis/IRG2015-2024/CTS_MOD13Q1_MYD13Q1_EVI_NDVI_2015_2024_500m_v4_1_QA1_noGeometry.csv"
out_dir  <- "IRG2015-2024/CTS_IRG_v4_1_outputs"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# v2 output paths
out_input_path    <- file.path(out_dir, "CTS_EVI_v4_1_input_for_irg_package_v2.csv")
out_daily_path    <- file.path(out_dir, "CTS_IRG_daily_fit_v4_1_EVI_based_v2.csv")
out_monthly_path  <- file.path(out_dir, "CTS_IRG_monthly_v4_1_EVI_based_fitOK_v2.csv")
out_period3_path  <- file.path(out_dir, "CTS_IRG_period3_v4_1_EVI_based_fitOK_v2.csv")
out_annual_path   <- file.path(out_dir, "CTS_resource_annual_metrics_v4_1_EVI_based_fitOK_v2.csv")

out_sensor_qc_path <- file.path(out_dir, "QC_sensor_year_EVI_summary_v2.csv")
out_station_qc_path <- file.path(out_dir, "QC_station_year_EVI_coverage_v2.csv")
out_zone_qc_path <- file.path(out_dir, "QC_zone_year_EVI_coverage_v2.csv")
out_model_qc_path <- file.path(out_dir, "QC_model_fit_IRG_status_v2.csv")


# ---- 2) Helper functions ----

# Convert condition/list columns from irg model outputs into character columns
# before converting to tibble.
safe_as_tibble_dt <- function(DT) {
  DT2 <- data.table::copy(DT)

  bad_cols <- names(DT2)[vapply(DT2, function(x) {
    is.list(x) || inherits(x, "condition")
  }, logical(1))]

  if (length(bad_cols) > 0) {
    for (cc in bad_cols) {
      new_cc <- paste0(cc, "_text")
      DT2[[new_cc]] <- vapply(DT2[[cc]], function(z) {
        if (inherits(z, "condition")) {
          return(conditionMessage(z))
        }
        if (is.null(z) || length(z) == 0) {
          return(NA_character_)
        }
        paste(as.character(z), collapse = "; ")
      }, character(1))
      DT2[[cc]] <- NULL
    }
  }

  tibble::as_tibble(DT2)
}

shannon_entropy <- function(p) {
  p <- p[is.finite(p) & !is.na(p) & p > 0]
  if (length(p) == 0) return(NA_real_)
  -sum(p * log(p))
}

add_period3 <- function(df) {
  df %>%
    mutate(
      period3_num = dplyr::case_when(
        month %in% 1:3   ~ 1L,
        month %in% 4:6   ~ 2L,
        month %in% 7:9   ~ 3L,
        month %in% 10:12 ~ 4L,
        TRUE             ~ NA_integer_
      ),
      period3 = factor(
        paste0("P", period3_num),
        levels = c("P1", "P2", "P3", "P4")
      ),
      period3_label = factor(
        dplyr::case_when(
          period3_num == 1L ~ "P1 Jan-Mar",
          period3_num == 2L ~ "P2 Apr-Jun",
          period3_num == 3L ~ "P3 Jul-Sep",
          period3_num == 4L ~ "P4 Oct-Dec",
          TRUE              ~ NA_character_
        ),
        levels = c("P1 Jan-Mar", "P2 Apr-Jun", "P3 Jul-Sep", "P4 Oct-Dec")
      )
    )
}


# ---- 3) Read raw EVI table ----
evi_raw <- readr::read_csv(raw_path, show_col_types = FALSE)

# Accept either alt_zone or ALT_zone.
alt_zone_col <- dplyr::case_when(
  "alt_zone" %in% names(evi_raw) ~ "alt_zone",
  "ALT_zone" %in% names(evi_raw) ~ "ALT_zone",
  TRUE ~ NA_character_
)

need <- c(
  "plot_id", "date", "year", "dayofyear", "month", "sensor",
  "EVI", "NDVI", "valid_pixel_count", "good_QA_fraction", "altitude"
)

miss <- setdiff(need, names(evi_raw))
if (length(miss) > 0) {
  stop("Missing required columns: ", paste(miss, collapse = ", "))
}
if (is.na(alt_zone_col)) {
  stop("Missing elevation-zone column: expected either 'alt_zone' or 'ALT_zone'.")
}


# ---- 4) Basic preprocessing and EVI coverage QC ----
# v4.1 EVI is already QA-aware and scaled. Do not divide by 10000.
# EVI_obs means QA-filtered observed EVI after basic validity screening.
# It is not raw MODIS pixel-level EVI.
EVI_min_allowed <- 0
EVI_max_allowed <- 1

evi_clean <- evi_raw %>%
  transmute(
    station_id = as.character(plot_id),
    date = as.Date(date),
    year = as.integer(year),
    DayOfYear = as.integer(dayofyear),     # keep this exact name for irg compatibility
    doy = as.integer(dayofyear),           # clearer alias for output
    month = as.integer(month),
    sensor = as.character(sensor),
    EVI_input = as.numeric(EVI),
    NDVI_input = as.numeric(NDVI),
    valid_pixel_count = as.integer(valid_pixel_count),
    good_QA_fraction = as.numeric(good_QA_fraction),
    altitude = as.numeric(altitude),
    ALT_zone_raw = as.character(.data[[alt_zone_col]])
  ) %>%
  mutate(
    EVI_obs = if_else(
      is.finite(EVI_input) &
        EVI_input >= EVI_min_allowed &
        EVI_input <= EVI_max_allowed &
        !is.na(valid_pixel_count) &
        valid_pixel_count > 0,
      EVI_input,
      NA_real_
    ),
    NDVI_obs = if_else(
      is.finite(NDVI_input) &
        NDVI_input >= 0 &
        NDVI_input <= 1 &
        !is.na(valid_pixel_count) &
        valid_pixel_count > 0,
      NDVI_input,
      NA_real_
    ),
    ALT_zone = case_when(
      altitude < 300  ~ "E1_<300",
      altitude < 800  ~ "E2_300_800",
      altitude < 1200 ~ "E3_800_1200",
      altitude < 2000 ~ "E4_1200_2000",
      TRUE            ~ "E5_>=2000"
    ),
    ALT_zone = factor(
      ALT_zone,
      levels = c("E1_<300", "E2_300_800", "E3_800_1200", "E4_1200_2000", "E5_>=2000")
    )
  )

# Sensor-level check: only QC, not correction.
sensor_qc <- evi_clean %>%
  group_by(sensor, year) %>%
  summarise(
    n_rows = n(),
    n_EVI_obs = sum(!is.na(EVI_obs)),
    mean_EVI_obs = mean(EVI_obs, na.rm = TRUE),
    median_EVI_obs = median(EVI_obs, na.rm = TRUE),
    mean_good_QA_fraction = mean(good_QA_fraction, na.rm = TRUE),
    .groups = "drop"
  )

readr::write_csv(sensor_qc, out_sensor_qc_path)

# Station-year coverage check.
coverage <- evi_clean %>%
  group_by(station_id, year, ALT_zone) %>%
  summarise(
    n_total = n(),                         # expected 46
    n_good_EVI = sum(!is.na(EVI_obs)),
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

readr::write_csv(coverage, out_station_qc_path)

coverage_zone_year <- coverage %>%
  group_by(ALT_zone, year) %>%
  summarise(
    n_station_year = n(),
    mean_n_good_EVI = mean(n_good_EVI, na.rm = TRUE),
    median_n_good_EVI = median(n_good_EVI, na.rm = TRUE),
    min_n_good_EVI = min(n_good_EVI, na.rm = TRUE),
    pct_ge24 = mean(eligible_ge24, na.rm = TRUE) * 100,
    pct_ge30 = mean(eligible_ge30, na.rm = TRUE) * 100,
    pct_ge35 = mean(eligible_ge35, na.rm = TRUE) * 100,
    .groups = "drop"
  )

readr::write_csv(coverage_zone_year, out_zone_qc_path)


# ---- 5) Build input for irg package ----
# The irg package expects a column named NDVI.
# Here NDVI = EVI_obs only for package compatibility.
# This is EVI-based IRG, not NDVI-based IRG.
min_obs_for_fit <- 24  # preliminary threshold; consider sensitivity with 30 later.

eligible_station_year <- coverage %>%
  filter(n_good_EVI >= min_obs_for_fit) %>%
  select(station_id, year)

irg_input <- evi_clean %>%
  semi_join(eligible_station_year, by = c("station_id", "year")) %>%
  filter(!is.na(EVI_obs)) %>%
  group_by(station_id, year, DayOfYear) %>%
  summarise(
    date = min(date),
    doy = first(DayOfYear),
    NDVI = mean(EVI_obs, na.rm = TRUE),      # required by irg package; actually EVI
    EVI_obs = mean(EVI_obs, na.rm = TRUE),
    n_sensor_phase = n(),
    sensor_list = paste(sort(unique(sensor)), collapse = ";"),
    valid_pixel_count = sum(valid_pixel_count, na.rm = TRUE),
    good_QA_fraction = mean(good_QA_fraction, na.rm = TRUE),
    altitude = first(altitude),
    ALT_zone = first(ALT_zone),
    .groups = "drop"
  ) %>%
  arrange(station_id, year, DayOfYear)

readr::write_csv(irg_input, out_input_path)

# Convert to data.table because irg package functions modify by reference.
ndvi <- data.table::as.data.table(irg_input)

# v4.1 has already been QA-filtered and scaled.
# Do NOT call irg::filter_ndvi() or irg::scale_ndvi().
ndvi[, filtered := NDVI]
ndvi[, scaled := NDVI]

irg::scale_doy(ndvi)

required_for_fit <- c("station_id", "year", "DayOfYear", "t", "NDVI", "filtered", "scaled")
miss_fit <- setdiff(required_for_fit, names(ndvi))
if (length(miss_fit) > 0) {
  stop("Missing columns before fitting: ", paste(miss_fit, collapse = ", "))
}


# ---- 6) Fit double logistic and calculate IRG ----
irg::model_start(ndvi, id = "station_id", year = "year")

mods <- irg::model_params(
  ndvi,
  returns = "models",
  id = "station_id",
  year = "year",
  xmidS = "xmidS_start",
  xmidA = "xmidA_start",
  scalS = 0.05,
  scalA = 0.01
)

fit <- irg::model_ndvi(mods, observed = FALSE)
irg::calc_irg(fit)

fit_dt <- data.table::as.data.table(fit)

# Standardize possible id/year names.
if (!"station_id" %in% names(fit_dt) && "id" %in% names(fit_dt)) {
  data.table::setnames(fit_dt, "id", "station_id")
}
if (!"year" %in% names(fit_dt) && "yr" %in% names(fit_dt)) {
  data.table::setnames(fit_dt, "yr", "year")
}

# If DayOfYear is missing, reconstruct it from t.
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

# Standardize fitted EVI and IRG names.
if ("fitted" %in% names(fit_dt)) {
  fit_dt[, EVI_fit := fitted]
} else if ("EVI_fit" %in% names(fit_dt)) {
  # already exists
} else {
  stop("No fitted or EVI_fit column found in fitted output.")
}

if ("irg" %in% names(fit_dt)) {
  fit_dt[, IRG := irg]
} else if ("IRG" %in% names(fit_dt)) {
  # already exists
} else {
  stop("No irg or IRG column found after calc_irg().")
}

fit_dt[, IRG_pos := pmax(IRG, 0)]

# Convert to tibble safely and attach date/month/metadata.
fit_tbl <- safe_as_tibble_dt(fit_dt)

meta_tbl <- evi_clean %>%
  distinct(station_id, altitude, ALT_zone)

fit_out <- fit_tbl %>%
  mutate(
    station_id = as.character(station_id),
    year = as.integer(year),
    DayOfYear = as.integer(DayOfYear),
    doy = DayOfYear,
    date = as.Date(paste0(year, "-01-01")) + lubridate::days(DayOfYear - 1L),
    month = lubridate::month(date),
    IRG_pos = pmax(IRG, 0)
  ) %>%
  left_join(meta_tbl, by = "station_id") %>%
  left_join(
    coverage %>%
      select(station_id, year, n_good_EVI, eligible_ge24, eligible_ge30, eligible_ge35),
    by = c("station_id", "year")
  )

readr::write_csv(fit_out, out_daily_path)


# ---- 7) Model / IRG QC ----
model_qc <- fit_out %>%
  group_by(station_id, year) %>%
  summarise(
    n_fit_rows = n(),
    n_EVI_fit_NA = sum(is.na(EVI_fit)),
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
    IRG_fit_ok = n_IRG_NA == 0 | prop_IRG_NA < 0.10
  )

readr::write_csv(model_qc, out_model_qc_path)

print(
  model_qc %>%
    summarise(
      n_station_year = n(),
      n_IRG_fit_ok = sum(IRG_fit_ok, na.rm = TRUE),
      prop_IRG_fit_ok = mean(IRG_fit_ok, na.rm = TRUE),
      mean_prop_IRG_NA = mean(prop_IRG_NA, na.rm = TRUE)
    )
)

print(
  model_qc %>%
    count(ALT_zone, IRG_fit_ok)
)


# ---- 8) Monthly and period3 IRG metrics, using fitOK station-years only ----
fit_ok_keys <- model_qc %>%
  filter(IRG_fit_ok) %>%
  select(station_id, year)

fit_out_ok <- fit_out %>%
  semi_join(fit_ok_keys, by = c("station_id", "year"))

# Monthly metrics
irg_month <- fit_out_ok %>%
  group_by(station_id, year, month) %>%
  summarise(
    IRG_pos_month = sum(IRG_pos, na.rm = TRUE),
    IRG_mean_month = mean(IRG, na.rm = TRUE),
    EVI_mean_month = mean(EVI_fit, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(station_id, year) %>%
  tidyr::complete(
    month = 1:12,
    fill = list(
      IRG_pos_month = 0,
      IRG_mean_month = NA_real_,
      EVI_mean_month = NA_real_
    )
  ) %>%
  ungroup() %>%
  add_period3() %>%
  left_join(meta_tbl, by = "station_id")

readr::write_csv(irg_month, out_monthly_path)

# Period3 metrics
irg_period3 <- irg_month %>%
  group_by(station_id, year, period3_num, period3, period3_label) %>%
  summarise(
    IRG_pos_period3 = sum(IRG_pos_month, na.rm = TRUE),
    IRG_mean_period3 = mean(IRG_mean_month, na.rm = TRUE),
    EVI_mean_period3 = mean(EVI_mean_month, na.rm = TRUE),
    n_months = n(),
    altitude = first(altitude),
    ALT_zone = first(ALT_zone),
    .groups = "drop"
  ) %>%
  arrange(station_id, year, period3_num)

readr::write_csv(irg_period3, out_period3_path)


# ---- 9) Annual resource metrics ----

# 9.1 Monthly-scale Rmax for IRG seasonality strength.
IRG_amp_month_Rmax95 <- irg_month %>%
  group_by(station_id, year) %>%
  summarise(
    IRG_amp_month = max(IRG_pos_month, na.rm = TRUE) - min(IRG_pos_month, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  summarise(Rmax = quantile(IRG_amp_month, 0.95, na.rm = TRUE)) %>%
  pull(Rmax)

# 9.2 Period3-scale Rmax for optional period3 seasonality strength.
IRG_amp_period3_Rmax95 <- irg_period3 %>%
  group_by(station_id, year) %>%
  summarise(
    IRG_amp_period3 = max(IRG_pos_period3, na.rm = TRUE) - min(IRG_pos_period3, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  summarise(Rmax = quantile(IRG_amp_period3, 0.95, na.rm = TRUE)) %>%
  pull(Rmax)

# 9.3 Annual metrics from monthly positive IRG.
irg_year_month <- irg_month %>%
  group_by(station_id, year) %>%
  mutate(
    IRG_sum_tmp = sum(IRG_pos_month, na.rm = TRUE),
    p_month = if_else(IRG_sum_tmp > 0, IRG_pos_month / IRG_sum_tmp, NA_real_)
  ) %>%
  summarise(
    IRG_sum = sum(IRG_pos_month, na.rm = TRUE),
    H_IRG = shannon_entropy(p_month),
    H_norm_IRG = H_IRG / log(12),
    IRG_concentration = 1 - H_norm_IRG,
    IRG_Meff_month = exp(H_IRG),
    IRG_amp_month = max(IRG_pos_month, na.rm = TRUE) - min(IRG_pos_month, na.rm = TRUE),
    IRG_seasonality_strength = IRG_concentration * pmin(IRG_amp_month / IRG_amp_month_Rmax95, 1),
    IRG_peak_month = if (sum(IRG_pos_month, na.rm = TRUE) > 0) {
      month[which.max(IRG_pos_month)]
    } else {
      NA_integer_
    },
    IRG_peak_month_value = if (sum(IRG_pos_month, na.rm = TRUE) > 0) {
      max(IRG_pos_month, na.rm = TRUE)
    } else {
      NA_real_
    },
    IRG_centroid_month = if (sum(IRG_pos_month, na.rm = TRUE) > 0) {
      sum(month * p_month, na.rm = TRUE)
    } else {
      NA_real_
    },
    altitude = first(altitude),
    ALT_zone = first(ALT_zone),
    .groups = "drop"
  )

# 9.4 Annual period3 metrics.
irg_year_period3 <- irg_period3 %>%
  group_by(station_id, year) %>%
  mutate(
    IRG_sum_period3_tmp = sum(IRG_pos_period3, na.rm = TRUE),
    p_period3 = if_else(IRG_sum_period3_tmp > 0, IRG_pos_period3 / IRG_sum_period3_tmp, NA_real_)
  ) %>%
  summarise(
    IRG_peak_period3 = if (sum(IRG_pos_period3, na.rm = TRUE) > 0) {
      as.character(period3[which.max(IRG_pos_period3)])
    } else {
      NA_character_
    },
    IRG_peak_period3_label = if (sum(IRG_pos_period3, na.rm = TRUE) > 0) {
      as.character(period3_label[which.max(IRG_pos_period3)])
    } else {
      NA_character_
    },
    IRG_peak_period3_value = if (sum(IRG_pos_period3, na.rm = TRUE) > 0) {
      max(IRG_pos_period3, na.rm = TRUE)
    } else {
      NA_real_
    },
    IRG_centroid_period3 = if (sum(IRG_pos_period3, na.rm = TRUE) > 0) {
      sum(period3_num * p_period3, na.rm = TRUE)
    } else {
      NA_real_
    },
    H_period3_IRG = shannon_entropy(p_period3),
    H_norm_period3_IRG = H_period3_IRG / log(4),
    IRG_concentration_period3 = 1 - H_norm_period3_IRG,
    IRG_Meff_period3 = exp(H_period3_IRG),
    IRG_amp_period3 = max(IRG_pos_period3, na.rm = TRUE) - min(IRG_pos_period3, na.rm = TRUE),
    IRG_seasonality_strength_period3 =
      IRG_concentration_period3 * pmin(IRG_amp_period3 / IRG_amp_period3_Rmax95, 1),
    EVI_mean_period3_mean = mean(EVI_mean_period3, na.rm = TRUE),
    .groups = "drop"
  )

# 9.5 Annual metrics from daily fitted EVI and daily IRG.
evi_fit_year <- fit_out_ok %>%
  group_by(station_id, year) %>%
  summarise(
    EVI_mean = mean(EVI_fit, na.rm = TRUE),
    EVI_max = max(EVI_fit, na.rm = TRUE),
    EVI_min = min(EVI_fit, na.rm = TRUE),
    EVI_amp = EVI_max - EVI_min,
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
  ) %>%
  mutate(
    IRG_peak_doy_boundary = IRG_peak_doy <= 5 | IRG_peak_doy >= 350
  )

# 9.6 Final annual resource table.
resource_year <- irg_year_month %>%
  left_join(irg_year_period3, by = c("station_id", "year")) %>%
  left_join(evi_fit_year, by = c("station_id", "year")) %>%
  left_join(
    model_qc %>%
      select(station_id, year, n_good_EVI, prop_IRG_NA, IRG_fit_ok, nls_error_text),
    by = c("station_id", "year")
  ) %>%
  arrange(station_id, year) %>%
  select(
    station_id, year, altitude, ALT_zone,
    EVI_mean, EVI_max, EVI_min, EVI_amp,
    IRG_sum,
    IRG_peak_month, IRG_peak_month_value, IRG_centroid_month,
    IRG_peak_period3, IRG_peak_period3_label, IRG_peak_period3_value, IRG_centroid_period3,
    IRG_peak_doy, IRG_peak_value, IRG_centroid_doy, IRG_peak_doy_boundary,
    IRG_amp_month, IRG_concentration, IRG_seasonality_strength,
    H_IRG, H_norm_IRG, IRG_Meff_month,
    IRG_amp_period3, IRG_concentration_period3, IRG_seasonality_strength_period3,
    H_period3_IRG, H_norm_period3_IRG, IRG_Meff_period3,
    EVI_mean_period3_mean,
    n_good_EVI, prop_IRG_NA, IRG_fit_ok, nls_error_text,
    everything()
  )

readr::write_csv(resource_year, out_annual_path)


# ---- 10) Quick checks ----
print(
  resource_year %>%
    summarise(
      n_station_year = n(),
      n_station = n_distinct(station_id),
      min_year = min(year),
      max_year = max(year),
      mean_IRG_sum = mean(IRG_sum, na.rm = TRUE),
      mean_IRG_concentration = mean(IRG_concentration, na.rm = TRUE),
      mean_IRG_seasonality_strength = mean(IRG_seasonality_strength, na.rm = TRUE)
    )
)

print(
  resource_year %>%
    count(ALT_zone, year)
)

cat("\nDONE. v2 metric-name outputs written to:\n")
cat(out_input_path, "\n")
cat(out_daily_path, "\n")
cat(out_monthly_path, "\n")
cat(out_period3_path, "\n")
cat(out_annual_path, "\n")
cat(out_model_qc_path, "\n")


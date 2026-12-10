# ============================================================
# Resource_Animal_Analysis_v2.R
# Chapter 2 preliminary analysis
# Resource phenology × herbivore activity
#
# This script is the v2 version of Resource_Animal_Analysis_v1.R.
#
# Main updates:
# 1) Use stable, version-free input filenames in the analysis-input folder.
# 2) Use v2 metric names throughout the analysis.
# 3) Include period3 summaries and figures.
#
# Recommended folder practice:
# - Keep versioned raw outputs archived separately.
# - Copy the currently approved analysis-ready files into resource_input_dir
#   using stable filenames, for example:
#     CTS_resource_annual_metrics_EVI_based_fitOK.csv
#     CTS_IRG_monthly_EVI_based_fitOK.csv
#     CTS_IRG_period3_EVI_based_fitOK.csv
#     QC_model_fit_IRG_status.csv
# - Then this script does not need file-name edits each time preprocessing changes.
#
# v2 resource metric names:
#   IRG_total  -> IRG_sum
#   D_IRG      -> IRG_concentration
#   S_IRG      -> IRG_seasonality_strength
#   R_month    -> IRG_amp_month
#   centroid_month -> IRG_centroid_month
#   EVI_fitted_mean -> EVI_mean
#   EVI_fitted_amp  -> EVI_amp
#   dpos_month -> IRG_pos_month
#   EVI_fitted_month_mean -> EVI_mean_month
#
# Author note:
# - Resource side is based on EVI-based IRG fitOK outputs.
# - IRG_peak_value is NOT used as a main metric because it is standardized to 1.
# - Resource timing/phase uses IRG_centroid_month / IRG_centroid_doy as safer main metrics.
# - IRG_peak_doy is retained only as diagnostic because of boundary peak issues.
# ============================================================


# ============================================================
# 0) Packages and paths
# ============================================================

pkgs <- c(
  "readr", "dplyr", "tidyr", "stringr", "forcats",
  "ggplot2", "scales", "purrr", "broom",
  "lme4", "broom.mixed", "patchwork"
)

to_install <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(to_install) > 0) install.packages(to_install)

invisible(lapply(pkgs, library, character.only = TRUE))

# ---- User paths ----
animal_dir <- "R_2023-thesis/herbOI2015-2024"

# Put the approved v2 analysis-ready resource files here.
# If you prefer, this can simply be "R_2023-thesis/IRG2015-2024".
resource_input_dir <- "R_2023-thesis/IRG2015-2024"

animal_annual_path <- file.path(
  animal_dir,
  "animal_OI_2015_2024_annual_station_year_provisional.csv"
)

resource_annual_path <- file.path(
  resource_input_dir,
  "CTS_resource_annual_metrics_EVI_based_fitOK.csv"
)

resource_monthly_path <- file.path(
  resource_input_dir,
  "CTS_IRG_monthly_EVI_based_fitOK.csv"
)

resource_period3_path <- file.path(
  resource_input_dir,
  "CTS_IRG_period3_EVI_based_fitOK.csv"
)

qc_model_path <- file.path(
  resource_input_dir,
  "QC_model_fit_IRG_status.csv"
)

# ---- Output folders ----
out_dir <- file.path(resource_input_dir, "resource_animal_analysis_v2_outputs")
fig_dir <- file.path(out_dir, "figures")
tab_dir <- file.path(out_dir, "tables")
model_dir <- file.path(out_dir, "models")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Check files ----
needed <- c(animal_annual_path, resource_annual_path, resource_monthly_path)
missing_files <- needed[!file.exists(needed)]

if (length(missing_files) > 0) {
  stop(
    "These required files are missing:\n",
    paste(missing_files, collapse = "\n"),
    "\nPlease check resource_input_dir and file names."
  )
}


# ============================================================
# 1) Helper functions
# ============================================================

col_first <- function(df, candidates, required = TRUE) {
  hits <- candidates[candidates %in% names(df)]
  if (length(hits) == 0) {
    if (isTRUE(required)) {
      stop("None of these columns were found: ", paste(candidates, collapse = ", "))
    } else {
      return(NA_character_)
    }
  }
  hits[[1]]
}

zone_levels <- c(
  "E1_<300",
  "E2_300_800",
  "E3_800_1200",
  "E4_1200_2000",
  "E5_>=2000"
)

zone_labels <- c(
  "E1 <300 m",
  "E2 300–800 m",
  "E3 800–1200 m",
  "E4 1200–2000 m",
  "E5 ≥2000 m"
)

format_alt_zone <- function(x) {
  xx <- as.character(x)

  xx <- dplyr::case_when(
    xx %in% zone_levels ~ xx,
    xx %in% zone_labels ~ zone_levels[match(xx, zone_labels)],
    xx == "E1 <300" ~ "E1_<300",
    xx == "E2 300-800" ~ "E2_300_800",
    xx == "E2 300–800" ~ "E2_300_800",
    xx == "E3 800-1200" ~ "E3_800_1200",
    xx == "E3 800–1200" ~ "E3_800_1200",
    xx == "E4 1200-2000" ~ "E4_1200_2000",
    xx == "E4 1200–2000" ~ "E4_1200_2000",
    xx == "E5 >=2000" ~ "E5_>=2000",
    xx == "E5 ≥2000" ~ "E5_>=2000",
    TRUE ~ xx
  )

  factor(xx, levels = zone_levels, labels = zone_labels)
}

calc_lm_slope <- function(df, y, log1p_transform = FALSE) {
  if (!y %in% names(df)) {
    stop("Column not found: ", y)
  }

  if (isTRUE(log1p_transform)) {
    df <- df %>%
      mutate(.y = log1p(.data[[y]]))
  } else {
    df <- df %>%
      mutate(.y = .data[[y]])
  }

  df <- df %>%
    filter(is.finite(.y), is.finite(year))

  if (nrow(df) < 4 || length(unique(df$year)) < 4) {
    return(tibble(
      slope = NA_real_,
      se = NA_real_,
      p_value = NA_real_,
      n = nrow(df),
      pct_year = NA_real_
    ))
  }

  fit <- lm(.y ~ year, data = df)
  tid <- broom::tidy(fit)

  beta <- tid$estimate[tid$term == "year"]
  se <- tid$std.error[tid$term == "year"]
  p <- tid$p.value[tid$term == "year"]

  tibble(
    slope = beta,
    se = se,
    p_value = p,
    n = nrow(df),
    pct_year = if (isTRUE(log1p_transform)) {
      (exp(beta) - 1) * 100
    } else {
      NA_real_
    }
  )
}


# ============================================================
# 2) Read and standardize files
# ============================================================

resource_year_raw <- readr::read_csv(resource_annual_path, show_col_types = FALSE)
resource_month_raw <- readr::read_csv(resource_monthly_path, show_col_types = FALSE)
animal_year_raw <- readr::read_csv(animal_annual_path, show_col_types = FALSE)

resource_period3_raw <- if (file.exists(resource_period3_path)) {
  readr::read_csv(resource_period3_path, show_col_types = FALSE)
} else {
  NULL
}

qc_model <- if (file.exists(qc_model_path)) {
  readr::read_csv(qc_model_path, show_col_types = FALSE)
} else {
  NULL
}

# ---- Resource annual table ----
# The script expects v2 names. Limited fallback is retained to help catch older files.

if (!"station_id" %in% names(resource_year_raw)) {
  resource_year_raw$station_id <- as.character(resource_year_raw[[col_first(resource_year_raw, c("id"))]])
}

if (!"year" %in% names(resource_year_raw)) {
  resource_year_raw$year <- as.integer(resource_year_raw[[col_first(resource_year_raw, c("yr"))]])
}

if (!"IRG_fit_ok" %in% names(resource_year_raw)) {
  if ("fit_ok" %in% names(resource_year_raw)) {
    resource_year_raw$IRG_fit_ok <- as.logical(resource_year_raw$fit_ok)
  } else {
    resource_year_raw$IRG_fit_ok <- TRUE
  }
}

fallback_map <- list(
  EVI_mean = "EVI_fitted_mean",
  EVI_amp = "EVI_fitted_amp",
  IRG_sum = "IRG_total",
  IRG_concentration = "D_IRG",
  IRG_seasonality_strength = "S_IRG",
  IRG_amp_month = "R_month",
  IRG_centroid_month = "centroid_month",
  IRG_peak_month = "peak_month",
  IRG_peak_month_value = "peak_month_IRG"
)

for (new_nm in names(fallback_map)) {
  old_nm <- fallback_map[[new_nm]]
  if (!new_nm %in% names(resource_year_raw) && old_nm %in% names(resource_year_raw)) {
    resource_year_raw[[new_nm]] <- resource_year_raw[[old_nm]]
  }
}

resource_required <- c(
  "station_id", "year", "ALT_zone",
  "EVI_mean", "EVI_amp",
  "IRG_sum", "IRG_concentration", "IRG_seasonality_strength",
  "IRG_amp_month", "IRG_centroid_month", "IRG_centroid_doy",
  "n_good_EVI", "prop_IRG_NA"
)

resource_missing <- setdiff(resource_required, names(resource_year_raw))
if (length(resource_missing) > 0) {
  stop("Missing required resource annual columns: ", paste(resource_missing, collapse = ", "))
}

resource_year <- resource_year_raw %>%
  mutate(
    station_id = as.character(station_id),
    year = as.integer(year),
    ALT_zone = format_alt_zone(ALT_zone),
    IRG_fit_ok = as.logical(IRG_fit_ok),

    # Main conceptual aliases
    resource_amount = EVI_mean,
    greenup_intensity = IRG_sum,
    resource_phase_month = IRG_centroid_month,
    resource_phase_doy = IRG_centroid_doy,
    seasonal_concentration = IRG_concentration,
    seasonal_strength = IRG_seasonality_strength,
    temporal_amplitude_EVI = EVI_amp,
    temporal_amplitude_IRG = IRG_amp_month,

    # Diagnostic flag
    IRG_peak_doy_boundary = if ("IRG_peak_doy_boundary" %in% names(.)) {
      as.logical(IRG_peak_doy_boundary)
    } else if ("IRG_peak_doy" %in% names(.)) {
      IRG_peak_doy <= 5 | IRG_peak_doy >= 350
    } else {
      NA
    }
  ) %>%
  filter(IRG_fit_ok) %>%
  select(
    station_id, year, altitude, ALT_zone,
    resource_amount, greenup_intensity,
    resource_phase_month, resource_phase_doy,
    seasonal_concentration, seasonal_strength,
    temporal_amplitude_EVI, temporal_amplitude_IRG,
    EVI_mean, EVI_amp,
    IRG_sum, IRG_concentration, IRG_seasonality_strength,
    IRG_amp_month,
    IRG_peak_month, IRG_peak_month_value,
    IRG_centroid_month, IRG_centroid_doy,
    IRG_peak_doy, IRG_peak_doy_boundary,
    n_good_EVI, prop_IRG_NA,
    everything()
  )

# ---- Resource monthly table ----

if (!"station_id" %in% names(resource_month_raw)) {
  resource_month_raw$station_id <- as.character(resource_month_raw[[col_first(resource_month_raw, c("id"))]])
}

if (!"year" %in% names(resource_month_raw)) {
  resource_month_raw$year <- as.integer(resource_month_raw[[col_first(resource_month_raw, c("yr"))]])
}

monthly_fallback_map <- list(
  IRG_pos_month = "dpos_month",
  IRG_mean_month = "IRG_month_mean",
  EVI_mean_month = "EVI_fitted_month_mean"
)

for (new_nm in names(monthly_fallback_map)) {
  old_nm <- monthly_fallback_map[[new_nm]]
  if (!new_nm %in% names(resource_month_raw) && old_nm %in% names(resource_month_raw)) {
    resource_month_raw[[new_nm]] <- resource_month_raw[[old_nm]]
  }
}

monthly_required <- c(
  "station_id", "year", "month", "ALT_zone",
  "IRG_pos_month", "IRG_mean_month", "EVI_mean_month"
)

monthly_missing <- setdiff(monthly_required, names(resource_month_raw))
if (length(monthly_missing) > 0) {
  stop("Missing required resource monthly columns: ", paste(monthly_missing, collapse = ", "))
}

resource_month <- resource_month_raw %>%
  mutate(
    station_id = as.character(station_id),
    year = as.integer(year),
    month = as.integer(month),
    ALT_zone = format_alt_zone(ALT_zone)
  ) %>%
  select(
    station_id, year, month, altitude, ALT_zone,
    IRG_pos_month, IRG_mean_month, EVI_mean_month,
    everything()
  )

# ---- Resource period3 table, optional ----

resource_period3 <- NULL

if (!is.null(resource_period3_raw)) {
  if (!"station_id" %in% names(resource_period3_raw)) {
    resource_period3_raw$station_id <- as.character(resource_period3_raw[[col_first(resource_period3_raw, c("id"))]])
  }

  if (!"year" %in% names(resource_period3_raw)) {
    resource_period3_raw$year <- as.integer(resource_period3_raw[[col_first(resource_period3_raw, c("yr"))]])
  }

  resource_period3 <- resource_period3_raw %>%
    mutate(
      station_id = as.character(station_id),
      year = as.integer(year),
      period3 = factor(as.character(period3), levels = c("P1", "P2", "P3", "P4")),
      period3_label = factor(
        as.character(period3_label),
        levels = c("P1 Jan-Mar", "P2 Apr-Jun", "P3 Jul-Sep", "P4 Oct-Dec")
      ),
      ALT_zone = format_alt_zone(ALT_zone)
    )
}

# ---- Animal annual table ----

if (!"station_id" %in% names(animal_year_raw)) {
  animal_year_raw$station_id <- as.character(animal_year_raw[[col_first(animal_year_raw, c("CID_norm", "id"))]])
}

if (!"OI_mean" %in% names(animal_year_raw)) {
  animal_year_raw$OI_mean <- animal_year_raw[[col_first(animal_year_raw, c("annual_mean_OI", "activity"))]]
}

if (!"OI_sum" %in% names(animal_year_raw)) {
  animal_year_raw$OI_sum <- animal_year_raw[[col_first(animal_year_raw, c("annual_sum_OI", "activity_sum"))]]
}

if (!"eligible_ge6" %in% names(animal_year_raw)) {
  animal_year_raw$eligible_ge6 <- TRUE
}

if (!"valid_months" %in% names(animal_year_raw)) {
  animal_year_raw$valid_months <- NA_real_
}

animal_zone_col <- col_first(animal_year_raw, c("alt_zone", "ALT_zone"), required = FALSE)

animal_year <- animal_year_raw %>%
  mutate(
    station_id = as.character(station_id),
    year = as.integer(year),
    ALT_zone = if (!is.na(animal_zone_col)) {
      format_alt_zone(.data[[animal_zone_col]])
    } else {
      NA
    },
    species = as.character(species),
    OI_mean = as.numeric(OI_mean),
    OI_sum = as.numeric(OI_sum),

    # Aliases retained for readability in this script
    activity = OI_mean,
    activity_sum = OI_sum
  )

#target_species <- c("Sambar", "Muntjac", "WildBoar", "Macaque")
target_species <- c("Sambar", "Muntjac", "Serow", "WildBoar", "Macaque")

animal_year <- animal_year %>%
  filter(species %in% target_species)

# Basic standardized tables
readr::write_csv(resource_year, file.path(tab_dir, "01_resource_metric_table_station_year.csv"))
readr::write_csv(resource_month, file.path(tab_dir, "01_resource_metric_table_monthly.csv"))
readr::write_csv(animal_year, file.path(tab_dir, "01_animal_annual_standardized.csv"))

if (!is.null(resource_period3)) {
  readr::write_csv(resource_period3, file.path(tab_dir, "01_resource_metric_table_period3.csv"))
}


# ============================================================
# 3) Resource metric summary tables
# ============================================================

resource_zone_year_summary <- resource_year %>%
  group_by(ALT_zone, year) %>%
  summarise(
    n_station = n_distinct(station_id),

    mean_EVI_mean = mean(EVI_mean, na.rm = TRUE),
    se_EVI_mean = sd(EVI_mean, na.rm = TRUE) / sqrt(n()),

    mean_EVI_amp = mean(EVI_amp, na.rm = TRUE),
    se_EVI_amp = sd(EVI_amp, na.rm = TRUE) / sqrt(n()),

    mean_IRG_sum = mean(IRG_sum, na.rm = TRUE),
    se_IRG_sum = sd(IRG_sum, na.rm = TRUE) / sqrt(n()),

    mean_IRG_centroid_month = mean(IRG_centroid_month, na.rm = TRUE),
    se_IRG_centroid_month = sd(IRG_centroid_month, na.rm = TRUE) / sqrt(n()),

    mean_IRG_centroid_doy = mean(IRG_centroid_doy, na.rm = TRUE),
    se_IRG_centroid_doy = sd(IRG_centroid_doy, na.rm = TRUE) / sqrt(n()),

    mean_IRG_concentration = mean(IRG_concentration, na.rm = TRUE),
    se_IRG_concentration = sd(IRG_concentration, na.rm = TRUE) / sqrt(n()),

    mean_IRG_seasonality_strength = mean(IRG_seasonality_strength, na.rm = TRUE),
    se_IRG_seasonality_strength = sd(IRG_seasonality_strength, na.rm = TRUE) / sqrt(n()),

    mean_IRG_amp_month = mean(IRG_amp_month, na.rm = TRUE),
    se_IRG_amp_month = sd(IRG_amp_month, na.rm = TRUE) / sqrt(n()),

    prop_boundary_peak = mean(IRG_peak_doy_boundary, na.rm = TRUE),
    .groups = "drop"
  )

resource_zone_summary <- resource_year %>%
  group_by(ALT_zone) %>%
  summarise(
    n_station_year = n(),
    n_station = n_distinct(station_id),
    mean_EVI_mean = mean(EVI_mean, na.rm = TRUE),
    mean_EVI_amp = mean(EVI_amp, na.rm = TRUE),
    mean_IRG_sum = mean(IRG_sum, na.rm = TRUE),
    mean_IRG_centroid_month = mean(IRG_centroid_month, na.rm = TRUE),
    mean_IRG_centroid_doy = mean(IRG_centroid_doy, na.rm = TRUE),
    mean_IRG_concentration = mean(IRG_concentration, na.rm = TRUE),
    mean_IRG_seasonality_strength = mean(IRG_seasonality_strength, na.rm = TRUE),
    mean_IRG_amp_month = mean(IRG_amp_month, na.rm = TRUE),
    prop_boundary_peak = mean(IRG_peak_doy_boundary, na.rm = TRUE),
    .groups = "drop"
  )

readr::write_csv(resource_zone_year_summary, file.path(tab_dir, "02_resource_zone_year_summary.csv"))
readr::write_csv(resource_zone_summary, file.path(tab_dir, "02_resource_zone_overall_summary.csv"))


# ============================================================
# 4) EVI / IRG elevation × month figures
# ============================================================

resource_month_clim <- resource_month %>%
  group_by(ALT_zone, month) %>%
  summarise(
    n_station_year = n(),
    mean_EVI = mean(EVI_mean_month, na.rm = TRUE),
    se_EVI = sd(EVI_mean_month, na.rm = TRUE) / sqrt(n()),
    mean_IRG_pos = mean(IRG_pos_month, na.rm = TRUE),
    se_IRG_pos = sd(IRG_pos_month, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

readr::write_csv(resource_month_clim, file.path(tab_dir, "03_resource_monthly_climatology_by_zone.csv"))

p_evi_heat <- ggplot(resource_month_clim, aes(x = month, y = ALT_zone, fill = mean_EVI)) +
  geom_tile() +
  scale_x_continuous(breaks = 1:12) +
  labs(
    title = "Monthly fitted EVI by elevation zone",
    subtitle = "Mean across fitOK station-years, 2015–2024",
    x = "Month",
    y = "Elevation zone",
    fill = "EVI_mean_month"
  ) +
  theme_bw() +
  theme(panel.grid = element_blank())

p_irg_heat <- ggplot(resource_month_clim, aes(x = month, y = ALT_zone, fill = mean_IRG_pos)) +
  geom_tile() +
  scale_x_continuous(breaks = 1:12) +
  labs(
    title = "Monthly positive IRG by elevation zone",
    subtitle = "Mean monthly sum of positive EVI-based IRG, 2015–2024",
    x = "Month",
    y = "Elevation zone",
    fill = "IRG_pos_month"
  ) +
  theme_bw() +
  theme(panel.grid = element_blank())

p_evi_line <- ggplot(resource_month_clim, aes(x = month, y = mean_EVI, group = ALT_zone)) +
  geom_ribbon(aes(ymin = mean_EVI - se_EVI, ymax = mean_EVI + se_EVI), alpha = 0.15) +
  geom_line() +
  geom_point(size = 1.5) +
  facet_wrap(~ ALT_zone, ncol = 1) +
  scale_x_continuous(breaks = 1:12) +
  labs(
    title = "Seasonal fitted EVI by elevation zone",
    subtitle = "Mean ± SE across fitOK station-years, 2015–2024",
    x = "Month",
    y = "EVI_mean_month"
  ) +
  theme_bw()

p_irg_line <- ggplot(resource_month_clim, aes(x = month, y = mean_IRG_pos, group = ALT_zone)) +
  geom_ribbon(aes(ymin = mean_IRG_pos - se_IRG_pos, ymax = mean_IRG_pos + se_IRG_pos), alpha = 0.15) +
  geom_line() +
  geom_point(size = 1.5) +
  facet_wrap(~ ALT_zone, ncol = 1, scales = "free_y") +
  scale_x_continuous(breaks = 1:12) +
  labs(
    title = "Seasonal positive IRG by elevation zone",
    subtitle = "Mean ± SE monthly positive EVI-based IRG, 2015–2024",
    x = "Month",
    y = "IRG_pos_month"
  ) +
  theme_bw()

ggsave(file.path(fig_dir, "Fig02a_EVI_elevation_month_heatmap.png"), p_evi_heat, width = 8, height = 4.8, dpi = 300)
ggsave(file.path(fig_dir, "Fig02b_IRG_elevation_month_heatmap.png"), p_irg_heat, width = 8, height = 4.8, dpi = 300)
ggsave(file.path(fig_dir, "Fig02c_EVI_monthly_climatology_by_zone.png"), p_evi_line, width = 7, height = 9, dpi = 300)
ggsave(file.path(fig_dir, "Fig02d_IRG_monthly_climatology_by_zone.png"), p_irg_line, width = 7, height = 9, dpi = 300)

# ---- Optional period3 figures ----
if (!is.null(resource_period3)) {
  resource_period3_clim <- resource_period3 %>%
    group_by(ALT_zone, period3, period3_label) %>%
    summarise(
      n_station_year = n_distinct(paste(station_id, year)),
      mean_EVI_period3 = mean(EVI_mean_period3, na.rm = TRUE),
      se_EVI_period3 = sd(EVI_mean_period3, na.rm = TRUE) / sqrt(n()),
      mean_IRG_pos_period3 = mean(IRG_pos_period3, na.rm = TRUE),
      se_IRG_pos_period3 = sd(IRG_pos_period3, na.rm = TRUE) / sqrt(n()),
      .groups = "drop"
    )

  readr::write_csv(
    resource_period3_clim,
    file.path(tab_dir, "03_resource_period3_climatology_by_zone.csv")
  )

  p_period3_IRG <- ggplot(
    resource_period3_clim,
    aes(x = period3_label, y = mean_IRG_pos_period3, group = ALT_zone)
  ) +
    geom_ribbon(
      aes(
        ymin = mean_IRG_pos_period3 - se_IRG_pos_period3,
        ymax = mean_IRG_pos_period3 + se_IRG_pos_period3
      ),
      alpha = 0.15
    ) +
    geom_line() +
    geom_point(size = 1.5) +
    facet_wrap(~ ALT_zone, ncol = 1, scales = "free_y") +
    labs(
      title = "Three-month positive IRG by elevation zone",
      subtitle = "Fixed period3 windows; mean ± SE across fitOK station-years, 2015–2024",
      x = "period3",
      y = "IRG_pos_period3"
    ) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  p_period3_EVI <- ggplot(
    resource_period3_clim,
    aes(x = period3_label, y = mean_EVI_period3, group = ALT_zone)
  ) +
    geom_ribbon(
      aes(
        ymin = mean_EVI_period3 - se_EVI_period3,
        ymax = mean_EVI_period3 + se_EVI_period3
      ),
      alpha = 0.15
    ) +
    geom_line() +
    geom_point(size = 1.5) +
    facet_wrap(~ ALT_zone, ncol = 1) +
    labs(
      title = "Three-month fitted EVI by elevation zone",
      subtitle = "Fixed period3 windows; mean ± SE across fitOK station-years, 2015–2024",
      x = "period3",
      y = "EVI_mean_period3"
    ) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  ggsave(file.path(fig_dir, "Fig02e_IRG_period3_climatology_by_zone.png"),
         p_period3_IRG, width = 7, height = 9, dpi = 300)

  ggsave(file.path(fig_dir, "Fig02f_EVI_period3_climatology_by_zone.png"),
         p_period3_EVI, width = 7, height = 9, dpi = 300)
}


# ============================================================
# 5) 2015–2024 elevation trends:
#    IRG_sum, phase, concentration, seasonality strength
# ============================================================

p_trend_IRG_sum <- ggplot(resource_zone_year_summary,
                          aes(x = year, y = mean_IRG_sum, group = ALT_zone)) +
  geom_ribbon(aes(ymin = mean_IRG_sum - se_IRG_sum,
                  ymax = mean_IRG_sum + se_IRG_sum),
              alpha = 0.15) +
  geom_line() +
  geom_point(size = 1.5) +
  facet_wrap(~ ALT_zone, ncol = 1, scales = "free_y") +
  labs(
    title = "Annual green-up activity by elevation zone",
    subtitle = "IRG_sum, mean ± SE across fitOK stations",
    x = "Year",
    y = "Mean IRG_sum"
  ) +
  theme_bw()

p_trend_phase <- ggplot(resource_zone_year_summary,
                        aes(x = year, y = mean_IRG_centroid_month, group = ALT_zone)) +
  geom_ribbon(aes(ymin = mean_IRG_centroid_month - se_IRG_centroid_month,
                  ymax = mean_IRG_centroid_month + se_IRG_centroid_month),
              alpha = 0.15) +
  geom_line() +
  geom_point(size = 1.5) +
  facet_wrap(~ ALT_zone, ncol = 1) +
  scale_y_continuous(breaks = 1:12, limits = c(1, 12)) +
  labs(
    title = "Annual green-up phase by elevation zone",
    subtitle = "IRG_centroid_month, mean ± SE",
    x = "Year",
    y = "Mean IRG_centroid_month"
  ) +
  theme_bw()

p_trend_conc <- ggplot(resource_zone_year_summary,
                       aes(x = year, y = mean_IRG_concentration, group = ALT_zone)) +
  geom_ribbon(aes(ymin = mean_IRG_concentration - se_IRG_concentration,
                  ymax = mean_IRG_concentration + se_IRG_concentration),
              alpha = 0.15) +
  geom_line() +
  geom_point(size = 1.5) +
  facet_wrap(~ ALT_zone, ncol = 1, scales = "free_y") +
  labs(
    title = "Annual temporal concentration of green-up",
    subtitle = "IRG_concentration = 1 - normalized entropy, mean ± SE",
    x = "Year",
    y = "Mean IRG_concentration"
  ) +
  theme_bw()

p_trend_strength <- ggplot(resource_zone_year_summary,
                           aes(x = year, y = mean_IRG_seasonality_strength, group = ALT_zone)) +
  geom_ribbon(aes(ymin = mean_IRG_seasonality_strength - se_IRG_seasonality_strength,
                  ymax = mean_IRG_seasonality_strength + se_IRG_seasonality_strength),
              alpha = 0.15) +
  geom_line() +
  geom_point(size = 1.5) +
  facet_wrap(~ ALT_zone, ncol = 1, scales = "free_y") +
  labs(
    title = "Annual seasonality strength of green-up",
    subtitle = "IRG_seasonality_strength combines concentration and monthly amplitude, mean ± SE",
    x = "Year",
    y = "Mean IRG_seasonality_strength"
  ) +
  theme_bw()

ggsave(file.path(fig_dir, "Fig03a_IRG_sum_2015_2024_by_zone.png"),
       p_trend_IRG_sum, width = 7, height = 9, dpi = 300)

ggsave(file.path(fig_dir, "Fig03b_IRG_phase_centroid_month_2015_2024_by_zone.png"),
       p_trend_phase, width = 7, height = 9, dpi = 300)

ggsave(file.path(fig_dir, "Fig03c_IRG_concentration_2015_2024_by_zone.png"),
       p_trend_conc, width = 7, height = 9, dpi = 300)

ggsave(file.path(fig_dir, "Fig03d_IRG_seasonality_strength_2015_2024_by_zone.png"),
       p_trend_strength, width = 7, height = 9, dpi = 300)

p_resource_trends_combined <- (p_trend_IRG_sum | p_trend_phase) / (p_trend_conc | p_trend_strength)

ggsave(file.path(fig_dir, "Fig03_resource_trends_combined.png"),
       p_resource_trends_combined, width = 14, height = 12, dpi = 300)

# ============================================================
# 5b) Overlay annual resource trends:
#     five elevation-zone lines in the same panel
# ============================================================

# This version is useful for directly comparing elevation zones.
# The original faceted version is retained above because it is better for
# reading within-zone temporal patterns.

zone_cols <- c(
  "E1 <300 m" = "#1b9e77",
  "E2 300–800 m" = "#d95f02",
  "E3 800–1200 m" = "#7570b3",
  "E4 1200–2000 m" = "#e7298a",
  "E5 ≥2000 m" = "#66a61e"
)

# ---- IRG_sum overlay ----

p_trend_IRG_sum_overlay <- ggplot(
  resource_zone_year_summary,
  aes(x = year, y = mean_IRG_sum, color = ALT_zone, fill = ALT_zone, group = ALT_zone)
) +
  geom_ribbon(
    aes(ymin = mean_IRG_sum - se_IRG_sum,
        ymax = mean_IRG_sum + se_IRG_sum),
    alpha = 0.12,
    color = NA
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_color_manual(values = zone_cols, drop = FALSE) +
  scale_fill_manual(values = zone_cols, drop = FALSE) +
  scale_x_continuous(breaks = sort(unique(resource_zone_year_summary$year))) +
  labs(
    title = "Annual green-up activity by elevation zone",
    subtitle = "IRG_sum, mean ± SE across fitOK stations",
    x = "Year",
    y = "Mean IRG_sum",
    color = "Elevation zone",
    fill = "Elevation zone"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

# ---- IRG_centroid_month overlay ----

p_trend_phase_overlay <- ggplot(
  resource_zone_year_summary,
  aes(x = year, y = mean_IRG_centroid_month, color = ALT_zone, fill = ALT_zone, group = ALT_zone)
) +
  geom_ribbon(
    aes(ymin = mean_IRG_centroid_month - se_IRG_centroid_month,
        ymax = mean_IRG_centroid_month + se_IRG_centroid_month),
    alpha = 0.12,
    color = NA
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_color_manual(values = zone_cols, drop = FALSE) +
  scale_fill_manual(values = zone_cols, drop = FALSE) +
  scale_x_continuous(breaks = sort(unique(resource_zone_year_summary$year))) +
  scale_y_continuous(breaks = 1:12, limits = c(1, 12)) +
  labs(
    title = "Annual green-up phase by elevation zone",
    subtitle = "IRG_centroid_month, mean ± SE across fitOK stations",
    x = "Year",
    y = "Mean IRG_centroid_month",
    color = "Elevation zone",
    fill = "Elevation zone"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

# ---- IRG_concentration overlay ----

p_trend_conc_overlay <- ggplot(
  resource_zone_year_summary,
  aes(x = year, y = mean_IRG_concentration, color = ALT_zone, fill = ALT_zone, group = ALT_zone)
) +
  geom_ribbon(
    aes(ymin = mean_IRG_concentration - se_IRG_concentration,
        ymax = mean_IRG_concentration + se_IRG_concentration),
    alpha = 0.12,
    color = NA
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_color_manual(values = zone_cols, drop = FALSE) +
  scale_fill_manual(values = zone_cols, drop = FALSE) +
  scale_x_continuous(breaks = sort(unique(resource_zone_year_summary$year))) +
  labs(
    title = "Annual temporal concentration of green-up",
    subtitle = "IRG_concentration = 1 - normalized entropy, mean ± SE",
    x = "Year",
    y = "Mean IRG_concentration",
    color = "Elevation zone",
    fill = "Elevation zone"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

# ---- IRG_seasonality_strength overlay ----

p_trend_strength_overlay <- ggplot(
  resource_zone_year_summary,
  aes(x = year, y = mean_IRG_seasonality_strength, color = ALT_zone, fill = ALT_zone, group = ALT_zone)
) +
  geom_ribbon(
    aes(ymin = mean_IRG_seasonality_strength - se_IRG_seasonality_strength,
        ymax = mean_IRG_seasonality_strength + se_IRG_seasonality_strength),
    alpha = 0.12,
    color = NA
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_color_manual(values = zone_cols, drop = FALSE) +
  scale_fill_manual(values = zone_cols, drop = FALSE) +
  scale_x_continuous(breaks = sort(unique(resource_zone_year_summary$year))) +
  labs(
    title = "Annual seasonality strength of green-up",
    subtitle = "IRG_seasonality_strength combines concentration and monthly amplitude, mean ± SE",
    x = "Year",
    y = "Mean IRG_seasonality_strength",
    color = "Elevation zone",
    fill = "Elevation zone"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

# ---- Save individual overlay figures ----

ggsave(
  file.path(fig_dir, "Fig03a2_IRG_sum_2015_2024_by_zone_overlay.png"),
  p_trend_IRG_sum_overlay,
  width = 9,
  height = 5.5,
  dpi = 300
)

ggsave(
  file.path(fig_dir, "Fig03b2_IRG_phase_centroid_month_2015_2024_by_zone_overlay.png"),
  p_trend_phase_overlay,
  width = 9,
  height = 5.5,
  dpi = 300
)

ggsave(
  file.path(fig_dir, "Fig03c2_IRG_concentration_2015_2024_by_zone_overlay.png"),
  p_trend_conc_overlay,
  width = 9,
  height = 5.5,
  dpi = 300
)

ggsave(
  file.path(fig_dir, "Fig03d2_IRG_seasonality_strength_2015_2024_by_zone_overlay.png"),
  p_trend_strength_overlay,
  width = 9,
  height = 5.5,
  dpi = 300
)

# ---- Combined overlay figure ----

p_resource_trends_overlay_combined <-
  (p_trend_IRG_sum_overlay | p_trend_phase_overlay) /
  (p_trend_conc_overlay | p_trend_strength_overlay) +
  patchwork::plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(
  file.path(fig_dir, "Fig03_resource_trends_overlay_combined.png"),
  p_resource_trends_overlay_combined,
  width = 15,
  height = 10,
  dpi = 300
)


# ============================================================
# 6) Animal activity slope vs resource slope
# ============================================================

animal_zone_year <- animal_year %>%
  filter(eligible_ge6, !is.na(activity)) %>%
  group_by(species, ALT_zone, year) %>%
  summarise(
    n_station = n_distinct(station_id),
    OI_mean = mean(activity, na.rm = TRUE),
    OI_sum = sum(activity_sum, na.rm = TRUE),
    OI_positive_station = sum(activity > 0, na.rm = TRUE),
    .groups = "drop"
  )

readr::write_csv(
  animal_zone_year,
  file.path(tab_dir, "04_animal_zone_year_activity_summary.csv")
)

animal_slopes <- animal_zone_year %>%
  group_by(species, ALT_zone) %>%
  group_modify(~ calc_lm_slope(.x, y = "OI_mean", log1p_transform = TRUE)) %>%
  ungroup() %>%
  rename(
    animal_slope = slope,
    animal_se = se,
    animal_p = p_value,
    animal_n = n,
    animal_pct_year = pct_year
  )

resource_slope_input <- resource_zone_year_summary %>%
  select(
    ALT_zone, year,
    mean_EVI_mean,
    mean_IRG_sum,
    mean_IRG_centroid_month,
    mean_IRG_concentration,
    mean_IRG_seasonality_strength
  ) %>%
  pivot_longer(
    cols = starts_with("mean_"),
    names_to = "resource_metric",
    values_to = "resource_value"
  ) %>%
  mutate(
    resource_metric = recode(
      resource_metric,
      mean_EVI_mean = "EVI_mean",
      mean_IRG_sum = "IRG_sum",
      mean_IRG_centroid_month = "IRG_centroid_month",
      mean_IRG_concentration = "IRG_concentration",
      mean_IRG_seasonality_strength = "IRG_seasonality_strength"
    )
  )

resource_slopes <- resource_slope_input %>%
  group_by(ALT_zone, resource_metric) %>%
  group_modify(~ {
    metric <- .y$resource_metric[[1]]

    use_log <- metric %in% c(
      "IRG_sum",
      "EVI_mean"
    )

    calc_lm_slope(
      .x,
      y = "resource_value",
      log1p_transform = use_log
    )
  }) %>%
  ungroup() %>%
  rename(
    resource_slope = slope,
    resource_se = se,
    resource_p = p_value,
    resource_n = n,
    resource_pct_year = pct_year
  )

readr::write_csv(
  animal_slopes,
  file.path(tab_dir, "04_animal_activity_slopes_by_species_zone.csv")
)

readr::write_csv(
  resource_slopes,
  file.path(tab_dir, "04_resource_slopes_by_zone_metric.csv")
)

slope_compare_IRG <- animal_slopes %>%
  left_join(
    resource_slopes %>%
      filter(resource_metric == "IRG_sum") %>%
      select(
        ALT_zone,
        resource_metric,
        resource_slope,
        resource_se,
        resource_p,
        resource_pct_year
      ),
    by = "ALT_zone"
  )

readr::write_csv(
  slope_compare_IRG,
  file.path(tab_dir, "04_animal_vs_IRG_sum_slope_comparison.csv")
)

p_slope_compare_IRG <- ggplot(
  slope_compare_IRG,
  aes(x = resource_pct_year, y = animal_pct_year)
) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(size = 2) +
  geom_text(
    aes(label = as.character(ALT_zone)),
    size = 2.8,
    vjust = -0.7,
    check_overlap = TRUE
  ) +
  facet_wrap(~ species) +
  labs(
    title = "Animal activity slope vs annual green-up activity slope",
    subtitle = "Each point is one elevation zone; slopes are percent change per year from log-linear models",
    x = "Resource slope: IRG_sum (% year⁻¹)",
    y = "Animal activity slope: mean annual OI (% year⁻¹)"
  ) +
  theme_bw()

ggsave(
  file.path(fig_dir, "Fig04_animal_activity_slope_vs_IRG_sum_slope.png"),
  p_slope_compare_IRG,
  width = 10,
  height = 7,
  dpi = 300
)


# ============================================================
# 7) Preliminary station-year animal-resource mixed models
# ============================================================

animal_resource_year <- animal_year %>%
  filter(eligible_ge6, !is.na(activity)) %>%
  inner_join(
    resource_year %>%
      select(
        station_id, year,
        EVI_mean, IRG_sum, IRG_centroid_month,
        IRG_concentration, IRG_seasonality_strength,
        IRG_amp_month, EVI_amp,
        n_good_EVI, prop_IRG_NA
      ),
    by = c("station_id", "year")
  ) %>%
  mutate(
    log_activity = log1p(activity),
    z_EVI_mean = as.numeric(scale(EVI_mean)),
    z_IRG_sum = as.numeric(scale(IRG_sum)),
    z_IRG_centroid_month = as.numeric(scale(IRG_centroid_month)),
    z_IRG_concentration = as.numeric(scale(IRG_concentration)),
    z_IRG_seasonality_strength = as.numeric(scale(IRG_seasonality_strength)),
    z_IRG_amp_month = as.numeric(scale(IRG_amp_month)),
    z_EVI_amp = as.numeric(scale(EVI_amp)),
    z_valid_months = as.numeric(scale(valid_months)),
    station_id = factor(station_id),
    year_f = factor(year),
    species = factor(species)
  )

readr::write_csv(
  animal_resource_year,
  file.path(model_dir, "05_animal_resource_station_year_model_data.csv")
)

fit_species_model <- function(sp, dat) {
  dat_sp <- dat %>%
    filter(species == sp) %>%
    filter(
      is.finite(log_activity),
      is.finite(z_EVI_mean),
      is.finite(z_IRG_sum),
      is.finite(z_IRG_centroid_month),
      is.finite(z_IRG_concentration),
      is.finite(z_valid_months)
    )

  if (nrow(dat_sp) < 50 ||
      n_distinct(dat_sp$station_id) < 10 ||
      n_distinct(dat_sp$year_f) < 5) {
    return(list(
      species = sp,
      model = NULL,
      error = paste("Insufficient data:", nrow(dat_sp), "rows")
    ))
  }

  mod <- tryCatch(
    {
      lme4::lmer(
        log_activity ~
          z_EVI_mean +
          z_IRG_sum +
          z_IRG_centroid_month +
          z_IRG_concentration +
          z_valid_months +
          (1 | station_id) +
          (1 | year_f),
        data = dat_sp,
        REML = FALSE,
        control = lme4::lmerControl(
          optimizer = "bobyqa",
          optCtrl = list(maxfun = 2e5)
        )
      )
    },
    error = function(e) e
  )

  if (inherits(mod, "error")) {
    return(list(
      species = sp,
      model = NULL,
      error = conditionMessage(mod)
    ))
  }

  list(species = sp, model = mod, error = NA_character_)
}

model_list <- target_species %>%
  purrr::map(~ fit_species_model(.x, animal_resource_year))

model_errors <- purrr::map_dfr(model_list, function(x) {
  tibble(species = x$species, error = x$error)
})

readr::write_csv(model_errors, file.path(model_dir, "05_preliminary_model_errors.csv"))

model_coef <- purrr::map_dfr(model_list, function(x) {
  if (is.null(x$model)) {
    return(tibble())
  }

  broom.mixed::tidy(x$model, effects = "fixed", conf.int = TRUE) %>%
    mutate(species = x$species)
}) %>%
  filter(term != "(Intercept)") %>%
  mutate(
    term_label = recode(
      term,
      z_EVI_mean = "Resource amount\n(EVI_mean)",
      z_IRG_sum = "Green-up activity\n(IRG_sum)",
      z_IRG_centroid_month = "Green-up phase\n(IRG_centroid_month)",
      z_IRG_concentration = "Temporal concentration\n(IRG_concentration)",
      z_valid_months = "Sampling effort\n(valid months)"
    ),
    term_label = factor(
      term_label,
      levels = c(
        "Resource amount\n(EVI_mean)",
        "Green-up activity\n(IRG_sum)",
        "Green-up phase\n(IRG_centroid_month)",
        "Temporal concentration\n(IRG_concentration)",
        "Sampling effort\n(valid months)"
      )
    )
  )

readr::write_csv(
  model_coef,
  file.path(model_dir, "05_preliminary_mixed_model_coefficients.csv")
)

p_model_coef <- ggplot(
  model_coef,
  aes(x = estimate, y = term_label)
) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.15) +
  geom_point(size = 2) +
  facet_wrap(~ species) +
  labs(
    title = "Preliminary station-year mixed models",
    subtitle = "Response: log1p(mean annual OI); predictors are standardized",
    x = "Coefficient estimate",
    y = NULL
  ) +
  theme_bw()

ggsave(
  file.path(fig_dir, "Fig05_preliminary_mixed_model_coefficients.png"),
  p_model_coef,
  width = 11,
  height = 7,
  dpi = 300
)

model_summary <- purrr::map_dfr(model_list, function(x) {
  if (is.null(x$model)) {
    return(tibble(
      species = x$species,
      n_obs = NA_integer_,
      n_station = NA_integer_,
      n_year = NA_integer_,
      singular = NA,
      AIC = NA_real_
    ))
  }

  dat_used <- model.frame(x$model)

  tibble(
    species = x$species,
    n_obs = nrow(dat_used),
    n_station = length(unique(dat_used$station_id)),
    n_year = length(unique(dat_used$year_f)),
    singular = lme4::isSingular(x$model),
    AIC = AIC(x$model)
  )
})

readr::write_csv(
  model_summary,
  file.path(model_dir, "05_preliminary_mixed_model_summary.csv")
)


# ============================================================
# 8) End-of-script report
# ============================================================

cat("\nDONE: Resource × animal preliminary analysis v2 completed.\n")
cat("\nInput resource folder:\n")
cat(resource_input_dir, "\n")
cat("\nMain tables written to:\n")
cat(tab_dir, "\n")
cat("\nMain figures written to:\n")
cat(fig_dir, "\n")
cat("\nModel outputs written to:\n")
cat(model_dir, "\n")

cat("\nQuick resource table check:\n")
print(
  resource_year %>%
    summarise(
      n_station_year = n(),
      n_station = n_distinct(station_id),
      min_year = min(year),
      max_year = max(year),
      mean_IRG_sum = mean(IRG_sum, na.rm = TRUE),
      mean_IRG_concentration = mean(IRG_concentration, na.rm = TRUE)
    )
)

cat("\nQuick monthly table check:\n")
print(
  resource_month %>%
    summarise(
      n_rows = n(),
      n_station_year = n_distinct(paste(station_id, year)),
      n_month = n_distinct(month)
    )
)

if (!is.null(resource_period3)) {
  cat("\nQuick period3 table check:\n")
  print(
    resource_period3 %>%
      summarise(
        n_rows = n(),
        n_station_year = n_distinct(paste(station_id, year)),
        n_period3 = n_distinct(period3)
      )
  )
}

cat("\nQuick animal-resource merged model-data check:\n")
print(
  animal_resource_year %>%
    count(species)
)

cat("\nModel errors, if any:\n")
print(model_errors)

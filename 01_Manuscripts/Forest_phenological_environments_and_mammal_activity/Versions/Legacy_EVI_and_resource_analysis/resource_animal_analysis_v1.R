# ============================================================
# Minimum completion targets for thesis Chapter 2 preliminary analysis
# Resource phenology × herbivore activity
#
# Targets:
# 1) Complete resource metric table
# 2) EVI / IRG elevation × month figures
# 3) 2015–2024 elevation trends for IRG_total, phase, and concentration
# 4) Animal activity slope vs resource slope comparison
# 5) Preliminary station-year mixed models
#
# Author note:
# - Resource side is based on EVI-based IRG v4.1 fitOK outputs.
# - IRG_peak_value is NOT used as a main metric because it is standardized to 1.
# - Resource timing/phase uses centroid_month / IRG_centroid_doy as the safer main metric.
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
animal_dir   <- "R_2023-thesis/herbOI2015-2024"
resource_dir <- "R_2023-thesis/IRG2015-2024"

animal_annual_path <- file.path(
  animal_dir,
  "animal_OI_2015_2024_annual_station_year_provisional.csv"
)

resource_annual_path <- file.path(
  resource_dir,
  "CTS_resource_annual_metrics_v4_1_EVI_based_fitOK.csv"
)

resource_monthly_path <- file.path(
  resource_dir,
  "CTS_IRG_monthly_v4_1_EVI_based_fitOK.csv"
)

qc_model_path <- file.path(
  resource_dir,
  "QC_model_fit_IRG_status.csv"
)

# ---- Output folders ----
out_dir <- file.path(resource_dir, "minimum_targets_outputs")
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
    "\nPlease check folder names and file names."
  )
}


# ============================================================
# 1) Read and standardize files
# ============================================================

resource_year_raw <- readr::read_csv(resource_annual_path, show_col_types = FALSE)
resource_month_raw <- readr::read_csv(resource_monthly_path, show_col_types = FALSE)
animal_year_raw <- readr::read_csv(animal_annual_path, show_col_types = FALSE)

# Optional QC file
qc_model <- if (file.exists(qc_model_path)) {
  readr::read_csv(qc_model_path, show_col_types = FALSE)
} else {
  NULL
}

# ---- Elevation-zone order ----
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

# ---- Resource annual table ----
resource_year <- resource_year_raw %>%
  mutate(
    station_id = as.character(id),
    year = as.integer(yr),
    ALT_zone = factor(as.character(ALT_zone), levels = zone_levels, labels = zone_labels),
    fit_ok = if ("fit_ok" %in% names(.)) as.logical(fit_ok) else TRUE,
    # Main conceptual fields
    resource_amount = EVI_fitted_mean,
    greenup_intensity = IRG_total,
    resource_phase_month = centroid_month,
    resource_phase_doy = IRG_centroid_doy,
    seasonal_concentration = D_IRG,
    seasonal_strength = S_IRG,
    temporal_amplitude_EVI = EVI_fitted_amp,
    temporal_amplitude_IRG = R_month,
    # Diagnostic flags
    peak_doy_boundary = if ("IRG_peak_doy" %in% names(.)) {
      IRG_peak_doy <= 5 | IRG_peak_doy >= 350
    } else {
      NA
    }
  ) %>%
  filter(fit_ok) %>%
  select(
    station_id, year, altitude, ALT_zone,
    resource_amount, greenup_intensity,
    resource_phase_month, resource_phase_doy,
    seasonal_concentration, seasonal_strength,
    temporal_amplitude_EVI, temporal_amplitude_IRG,
    IRG_total, EVI_fitted_mean, EVI_fitted_amp,
    D_IRG, S_IRG, R_month,
    peak_month, centroid_month,
    IRG_peak_doy, IRG_centroid_doy,
    n_good_EVI, prop_IRG_NA, peak_doy_boundary,
    everything()
  )

# ---- Resource monthly table ----
resource_month <- resource_month_raw %>%
  mutate(
    station_id = as.character(id),
    year = as.integer(yr),
    month = as.integer(month),
    ALT_zone = factor(as.character(ALT_zone), levels = zone_levels, labels = zone_labels)
  ) %>%
  select(
    station_id, year, month, altitude, ALT_zone,
    dpos_month, IRG_month_mean, EVI_fitted_month_mean,
    everything()
  )

# ---- Animal annual table ----
animal_year <- animal_year_raw %>%
  mutate(
    station_id = as.character(CID_norm),
    year = as.integer(year),
    ALT_zone = factor(as.character(alt_zone), levels = zone_levels, labels = zone_labels),
    species = as.character(species),
    activity = annual_mean_OI,
    activity_sum = annual_sum_OI
  )

# Species to keep for the thesis herbivore/resource analysis.
# Adjust this vector if you want to include Goat or BlackBear later.
target_species <- c("Sambar", "Muntjac", "WildBoar", "Macaque")

animal_year <- animal_year %>%
  filter(species %in% target_species)

# Basic QC tables
readr::write_csv(resource_year, file.path(tab_dir, "01_resource_metric_table_station_year.csv"))
readr::write_csv(resource_month, file.path(tab_dir, "01_resource_metric_table_monthly.csv"))
readr::write_csv(animal_year, file.path(tab_dir, "01_animal_annual_standardized.csv"))


# ============================================================
# 2) Resource metric summary tables
# ============================================================

resource_zone_year_summary <- resource_year %>%
  group_by(ALT_zone, year) %>%
  summarise(
    n_station = n_distinct(station_id),
    mean_EVI_fitted = mean(EVI_fitted_mean, na.rm = TRUE),
    se_EVI_fitted = sd(EVI_fitted_mean, na.rm = TRUE) / sqrt(n()),
    mean_EVI_amp = mean(EVI_fitted_amp, na.rm = TRUE),
    se_EVI_amp = sd(EVI_fitted_amp, na.rm = TRUE) / sqrt(n()),
    mean_IRG_total = mean(IRG_total, na.rm = TRUE),
    se_IRG_total = sd(IRG_total, na.rm = TRUE) / sqrt(n()),
    mean_centroid_month = mean(centroid_month, na.rm = TRUE),
    se_centroid_month = sd(centroid_month, na.rm = TRUE) / sqrt(n()),
    mean_IRG_centroid_doy = mean(IRG_centroid_doy, na.rm = TRUE),
    se_IRG_centroid_doy = sd(IRG_centroid_doy, na.rm = TRUE) / sqrt(n()),
    mean_D_IRG = mean(D_IRG, na.rm = TRUE),
    se_D_IRG = sd(D_IRG, na.rm = TRUE) / sqrt(n()),
    mean_S_IRG = mean(S_IRG, na.rm = TRUE),
    se_S_IRG = sd(S_IRG, na.rm = TRUE) / sqrt(n()),
    mean_R_month = mean(R_month, na.rm = TRUE),
    se_R_month = sd(R_month, na.rm = TRUE) / sqrt(n()),
    prop_boundary_peak = mean(peak_doy_boundary, na.rm = TRUE),
    .groups = "drop"
  )

resource_zone_summary <- resource_year %>%
  group_by(ALT_zone) %>%
  summarise(
    n_station_year = n(),
    n_station = n_distinct(station_id),
    mean_EVI_fitted = mean(EVI_fitted_mean, na.rm = TRUE),
    mean_EVI_amp = mean(EVI_fitted_amp, na.rm = TRUE),
    mean_IRG_total = mean(IRG_total, na.rm = TRUE),
    mean_centroid_month = mean(centroid_month, na.rm = TRUE),
    mean_IRG_centroid_doy = mean(IRG_centroid_doy, na.rm = TRUE),
    mean_D_IRG = mean(D_IRG, na.rm = TRUE),
    mean_S_IRG = mean(S_IRG, na.rm = TRUE),
    mean_R_month = mean(R_month, na.rm = TRUE),
    prop_boundary_peak = mean(peak_doy_boundary, na.rm = TRUE),
    .groups = "drop"
  )

readr::write_csv(resource_zone_year_summary, file.path(tab_dir, "02_resource_zone_year_summary.csv"))
readr::write_csv(resource_zone_summary, file.path(tab_dir, "02_resource_zone_overall_summary.csv"))


# ============================================================
# 3) EVI / IRG elevation × month figures
# ============================================================

# Monthly climatology across all years and stations
resource_month_clim <- resource_month %>%
  group_by(ALT_zone, month) %>%
  summarise(
    n_station_year = n(),
    mean_EVI = mean(EVI_fitted_month_mean, na.rm = TRUE),
    se_EVI = sd(EVI_fitted_month_mean, na.rm = TRUE) / sqrt(n()),
    mean_IRG_pos = mean(dpos_month, na.rm = TRUE),
    se_IRG_pos = sd(dpos_month, na.rm = TRUE) / sqrt(n()),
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
    fill = "Fitted EVI"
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
    fill = "Positive IRG"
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
    y = "Fitted EVI"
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
    y = "Monthly positive IRG"
  ) +
  theme_bw()

ggsave(file.path(fig_dir, "Fig02a_EVI_elevation_month_heatmap.png"), p_evi_heat, width = 8, height = 4.8, dpi = 300)
ggsave(file.path(fig_dir, "Fig02b_IRG_elevation_month_heatmap.png"), p_irg_heat, width = 8, height = 4.8, dpi = 300)
ggsave(file.path(fig_dir, "Fig02c_EVI_monthly_climatology_by_zone.png"), p_evi_line, width = 7, height = 9, dpi = 300)
ggsave(file.path(fig_dir, "Fig02d_IRG_monthly_climatology_by_zone.png"), p_irg_line, width = 7, height = 9, dpi = 300)


# ============================================================
# 4) 2015–2024 elevation trends:
#    IRG_total, phase, seasonal concentration
# ============================================================

p_trend_IRG_total <- ggplot(resource_zone_year_summary,
                            aes(x = year, y = mean_IRG_total, group = ALT_zone)) +
  geom_ribbon(aes(ymin = mean_IRG_total - se_IRG_total,
                  ymax = mean_IRG_total + se_IRG_total),
              alpha = 0.15) +
  geom_line() +
  geom_point(size = 1.5) +
  facet_wrap(~ ALT_zone, ncol = 1, scales = "free_y") +
  labs(
    title = "Annual green-up intensity by elevation zone",
    subtitle = "IRG_total, mean ± SE across fitOK stations",
    x = "Year",
    y = "Mean IRG_total"
  ) +
  theme_bw()

# Main phase metric: centroid month, not peak DOY
p_trend_phase <- ggplot(resource_zone_year_summary,
                        aes(x = year, y = mean_centroid_month, group = ALT_zone)) +
  geom_ribbon(aes(ymin = mean_centroid_month - se_centroid_month,
                  ymax = mean_centroid_month + se_centroid_month),
              alpha = 0.15) +
  geom_line() +
  geom_point(size = 1.5) +
  facet_wrap(~ ALT_zone, ncol = 1) +
  scale_y_continuous(breaks = 1:12, limits = c(1, 12)) +
  labs(
    title = "Annual green-up phase by elevation zone",
    subtitle = "Centroid month of positive IRG, mean ± SE",
    x = "Year",
    y = "Centroid month"
  ) +
  theme_bw()

p_trend_D <- ggplot(resource_zone_year_summary,
                    aes(x = year, y = mean_D_IRG, group = ALT_zone)) +
  geom_ribbon(aes(ymin = mean_D_IRG - se_D_IRG,
                  ymax = mean_D_IRG + se_D_IRG),
              alpha = 0.15) +
  geom_line() +
  geom_point(size = 1.5) +
  facet_wrap(~ ALT_zone, ncol = 1, scales = "free_y") +
  labs(
    title = "Annual temporal concentration of green-up",
    subtitle = "D_IRG = 1 - normalized entropy, mean ± SE",
    x = "Year",
    y = "Mean D_IRG"
  ) +
  theme_bw()

p_trend_S <- ggplot(resource_zone_year_summary,
                    aes(x = year, y = mean_S_IRG, group = ALT_zone)) +
  geom_ribbon(aes(ymin = mean_S_IRG - se_S_IRG,
                  ymax = mean_S_IRG + se_S_IRG),
              alpha = 0.15) +
  geom_line() +
  geom_point(size = 1.5) +
  facet_wrap(~ ALT_zone, ncol = 1, scales = "free_y") +
  labs(
    title = "Annual seasonality strength of green-up",
    subtitle = "S_IRG combines concentration and monthly amplitude, mean ± SE",
    x = "Year",
    y = "Mean S_IRG"
  ) +
  theme_bw()

ggsave(file.path(fig_dir, "Fig03a_IRG_total_2015_2024_by_zone.png"),
       p_trend_IRG_total, width = 7, height = 9, dpi = 300)

ggsave(file.path(fig_dir, "Fig03b_IRG_phase_centroid_month_2015_2024_by_zone.png"),
       p_trend_phase, width = 7, height = 9, dpi = 300)

ggsave(file.path(fig_dir, "Fig03c_D_IRG_2015_2024_by_zone.png"),
       p_trend_D, width = 7, height = 9, dpi = 300)

ggsave(file.path(fig_dir, "Fig03d_S_IRG_2015_2024_by_zone.png"),
       p_trend_S, width = 7, height = 9, dpi = 300)

# Combined figure for quick presentation
p_resource_trends_combined <- (p_trend_IRG_total | p_trend_phase) / (p_trend_D | p_trend_S)

ggsave(file.path(fig_dir, "Fig03_resource_trends_combined.png"),
       p_resource_trends_combined, width = 14, height = 12, dpi = 300)


# ============================================================
# 5) Animal activity slope vs resource slope
# FIXED VERSION
# ============================================================

# ---- Animal zone-year activity summary ----
# Use eligible_ge6 for preliminary analysis. You can switch to eligible_ge9 later.

animal_zone_year <- animal_year %>%
  filter(eligible_ge6, !is.na(activity)) %>%
  group_by(species, ALT_zone, year) %>%
  summarise(
    n_station = n_distinct(station_id),
    activity_mean = mean(activity, na.rm = TRUE),
    activity_sum = sum(activity_sum, na.rm = TRUE),
    activity_positive_station = sum(activity > 0, na.rm = TRUE),
    .groups = "drop"
  )

readr::write_csv(
  animal_zone_year,
  file.path(tab_dir, "04_animal_zone_year_activity_summary.csv")
)

# ---- Slope helper ----
# Slope is calculated against calendar year.
# For log-transformed positive metrics, pct_year = (exp(beta) - 1) * 100.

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

# ---- Animal slopes by species × elevation zone ----

animal_slopes <- animal_zone_year %>%
  group_by(species, ALT_zone) %>%
  group_modify(~ calc_lm_slope(.x, y = "activity_mean", log1p_transform = TRUE)) %>%
  ungroup() %>%
  rename(
    animal_slope = slope,
    animal_se = se,
    animal_p = p_value,
    animal_n = n,
    animal_pct_year = pct_year
  )

# ---- Resource slopes by elevation zone × resource metric ----

resource_slope_input <- resource_zone_year_summary %>%
  select(
    ALT_zone, year,
    mean_EVI_fitted,
    mean_IRG_total,
    mean_centroid_month,
    mean_D_IRG,
    mean_S_IRG
  ) %>%
  pivot_longer(
    cols = starts_with("mean_"),
    names_to = "resource_metric",
    values_to = "resource_value"
  ) %>%
  mutate(
    resource_metric = recode(
      resource_metric,
      mean_EVI_fitted = "EVI_fitted_mean",
      mean_IRG_total = "IRG_total",
      mean_centroid_month = "centroid_month",
      mean_D_IRG = "D_IRG",
      mean_S_IRG = "S_IRG"
    )
  )

# IMPORTANT FIX:
# In group_modify(), grouping variables are stored in .y, not .x.
# Therefore use .y$resource_metric, not .x$resource_metric.

resource_slopes <- resource_slope_input %>%
  group_by(ALT_zone, resource_metric) %>%
  group_modify(~ {
    metric <- .y$resource_metric[[1]]
    
    use_log <- metric %in% c(
      "IRG_total",
      "EVI_fitted_mean"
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

# ---- Animal slope vs IRG_total slope figure ----

slope_compare_IRG <- animal_slopes %>%
  left_join(
    resource_slopes %>%
      filter(resource_metric == "IRG_total") %>%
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
  file.path(tab_dir, "04_animal_vs_IRG_total_slope_comparison.csv")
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
    title = "Animal activity slope vs annual green-up intensity slope",
    subtitle = "Each point is one elevation zone; slopes are percent change per year from log-linear models",
    x = "Resource slope: IRG_total (% year⁻¹)",
    y = "Animal activity slope: mean annual OI (% year⁻¹)"
  ) +
  theme_bw()

ggsave(
  file.path(fig_dir, "Fig04_animal_activity_slope_vs_IRG_total_slope.png"),
  p_slope_compare_IRG,
  width = 10,
  height = 7,
  dpi = 300
)


# ============================================================
# 6) Preliminary station-year animal-resource mixed models
# ============================================================

# ---- Merge animal annual and resource annual ----
animal_resource_year <- animal_year %>%
  filter(eligible_ge6, !is.na(activity)) %>%
  inner_join(
    resource_year %>%
      select(
        station_id, year,
        EVI_fitted_mean, IRG_total, centroid_month,
        D_IRG, S_IRG, R_month, EVI_fitted_amp,
        n_good_EVI, prop_IRG_NA
      ),
    by = c("station_id", "year")
  ) %>%
  mutate(
    log_activity = log1p(activity),
    z_EVI_fitted_mean = as.numeric(scale(EVI_fitted_mean)),
    z_IRG_total = as.numeric(scale(IRG_total)),
    z_centroid_month = as.numeric(scale(centroid_month)),
    z_D_IRG = as.numeric(scale(D_IRG)),
    z_S_IRG = as.numeric(scale(S_IRG)),
    z_R_month = as.numeric(scale(R_month)),
    z_EVI_fitted_amp = as.numeric(scale(EVI_fitted_amp)),
    z_valid_months = as.numeric(scale(valid_months)),
    station_id = factor(station_id),
    year_f = factor(year),
    species = factor(species)
  )

readr::write_csv(animal_resource_year, file.path(model_dir, "05_animal_resource_station_year_model_data.csv"))

# ---- Simple preliminary model per species ----
# Main model:
# log1p(annual_mean_OI) ~ resource amount + green-up intensity + phase + concentration + effort + random station/year
#
# This is intentionally simple and preliminary.
fit_species_model <- function(sp, dat) {
  dat_sp <- dat %>%
    filter(species == sp) %>%
    filter(
      is.finite(log_activity),
      is.finite(z_EVI_fitted_mean),
      is.finite(z_IRG_total),
      is.finite(z_centroid_month),
      is.finite(z_D_IRG),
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
          z_EVI_fitted_mean +
          z_IRG_total +
          z_centroid_month +
          z_D_IRG +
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

# Save model summaries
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
      z_EVI_fitted_mean = "Resource amount\n(EVI mean)",
      z_IRG_total = "Green-up intensity\n(IRG_total)",
      z_centroid_month = "Green-up phase\n(centroid month)",
      z_D_IRG = "Temporal concentration\n(D_IRG)",
      z_valid_months = "Sampling effort\n(valid months)"
    ),
    term_label = factor(
      term_label,
      levels = c(
        "Resource amount\n(EVI mean)",
        "Green-up intensity\n(IRG_total)",
        "Green-up phase\n(centroid month)",
        "Temporal concentration\n(D_IRG)",
        "Sampling effort\n(valid months)"
      )
    )
  )

readr::write_csv(model_coef, file.path(model_dir, "05_preliminary_mixed_model_coefficients.csv"))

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

ggsave(file.path(fig_dir, "Fig05_preliminary_mixed_model_coefficients.png"),
       p_model_coef, width = 11, height = 7, dpi = 300)

# Optional compact model summary table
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

readr::write_csv(model_summary, file.path(model_dir, "05_preliminary_mixed_model_summary.csv"))


# ============================================================
# 7) End-of-script report
# ============================================================

cat("\nDONE: Minimum target preliminary analysis completed.\n")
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
      max_year = max(year)
    )
)

cat("\nQuick animal-resource merged model-data check:\n")
print(
  animal_resource_year %>%
    count(species)
)

cat("\nModel errors, if any:\n")
print(model_errors)

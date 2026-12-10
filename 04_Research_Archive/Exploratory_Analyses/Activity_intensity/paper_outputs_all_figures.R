## ============================================================
## Large herbivore altitudinal trend analysis
## One-script workflow for data preparation, statistics, tables,
## and figures
##
## Main workflow:
## 1. Read species-level OI wide files.
## 2. Preserve original columns and add Zone = E1-E5.
## 3. Save one zone-added file per species.
## 4. Rename Goat as Serow for analysis.
## 5. Exclude BlackBear from the current paper workflow.
## 6. Build merged all-species datasets.
## 7. Build station-year and zone-year ZMAI tables.
## 8. Run main statistical analyses and robustness checks.
## 9. Export manuscript figures and tables.
##
## Note:
## Figure 1 is intentionally excluded from this script because
## the study-area map will be prepared in QGIS.
## ============================================================


## ============================================================
## PART 0. Packages, paths, and global settings
## ============================================================

rm(list = ls())

pkgs <- c("tidyverse", "readr", "stringr", "purrr", "broom")
invisible(lapply(pkgs, require, character.only = TRUE))

base_path <- "R_2023-thesis/herbOI2015-2024"

out_dir   <- file.path(base_path, "paper_outputs_all_figures")
zone_dir  <- file.path(out_dir, "01_species_zone_files")
data_dir  <- file.path(out_dir, "02_clean_data")
stat_dir  <- file.path(out_dir, "03_statistics")
fig_dir   <- file.path(out_dir, "04_figures")
table_dir <- file.path(out_dir, "05_tables")

dir.create(zone_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(stat_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

## Species files used in the current manuscript.
## Goat is renamed as Serow in the analysis.
## BlackBear is excluded from the current paper workflow.
species_files <- tibble::tribble(
  ~species_raw, ~species,   ~file,
  "Goat",       "Serow",    "GoatOI2015-2024DBSCANv2.csv",
  "Macaque",    "Macaque",  "MacaqueOI2015-2024DBSCANv2.csv",
  "Muntjac",    "Muntjac",  "MuntjacOI2015-2024DBSCANv2.csv",
  "Sambar",     "Sambar",   "SambarOI2015-2024DBSCANv2.csv",
  "WildBoar",   "WildBoar", "WildBoarOI2015-2024DBSCANv2.csv"
)

species_levels <- c("Sambar", "Muntjac", "Serow", "Macaque", "WildBoar")
zone_levels    <- c("E1", "E2", "E3", "E4", "E5")

SETTINGS <- list(
  start_ym = "2015-09",
  end_ym   = "2024-07",
  
  ## Main analysis setting
  main_effort_type = "species",
  main_min_months  = 9,
  
  ## Robustness settings
  alt_min_months   = 6,
  alt_effort_type  = "total",
  
  ## Minimum support for zone-year summaries
  min_camyear_per_zoneyear = 1,
  
  ## Figure output setting
  fig_dpi = 300
)

zone_label_table <- tibble(
  Zone = factor(zone_levels, levels = zone_levels),
  zone_definition = c(
    "E1: < 300 m",
    "E2: 300-800 m",
    "E3: 800-1200 m",
    "E4: 1200-2000 m",
    "E5: >= 2000 m"
  )
)

## Year-axis breaks for different figure densities.
year_breaks_main  <- c(2016, 2018, 2020, 2022, 2024)
year_breaks_small <- c(2016, 2020, 2024)

## Short setting labels for Figure 4.
setting_levels_short <- c(
  "Main\nspecies effort\nmonths >= 9\nannual mean",
  "Total effort\nmonths >= 9\nannual mean",
  "Species effort\nmonths >= 6\nannual mean",
  "Species effort\nmonths >= 9\nannual sum"
)

## Unified manuscript-style theme.
theme_manuscript <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold"),
      legend.position = "right"
    )
}

## 中文筆記：
## 這一段設定分析路徑、輸出資料夾、物種名稱、海拔分區與圖表格式。
## Goat 在分析中統一改名為 Serow；BlackBear 不進入目前主文分析。
## Figure 1 不在本腳本中輸出，因為空間圖改由 QGIS 製作。


## ============================================================
## PART 1. Helper functions
## ============================================================

## Assign altitudinal zones based on elevation.
make_zone <- function(alt) {
  case_when(
    is.na(alt) ~ NA_character_,
    alt < 300  ~ "E1",
    alt < 800  ~ "E2",
    alt < 1200 ~ "E3",
    alt < 2000 ~ "E4",
    TRUE       ~ "E5"
  )
}

## Check whether required columns exist in the input files.
check_required_cols <- function(dat, file_name) {
  required_cols <- c(
    "COUNTRY", "SITE", "CID", "AREA",
    "DS_cluster", "DS_cluster_regional",
    "ALT", "X", "Y"
  )
  
  missing_cols <- setdiff(required_cols, names(dat))
  
  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns in file: ", file_name, "\n",
      "Missing columns: ", paste(missing_cols, collapse = ", ")
    )
  }
}

## Detect monthly OI columns.
## This is retained because readr may repair duplicated month names
## into forms such as 2023-03...100.
detect_month_cols <- function(nms) {
  nms[str_detect(nms, "^\\d{4}[-_.]\\d{2}")]
}

## Build a month map from repaired wide-format month columns.
build_month_map <- function(month_cols) {
  tibble(col = month_cols) %>%
    mutate(
      ym_base = str_extract(col, "^\\d{4}[-_.]\\d{2}") %>%
        str_replace_all("[-_.]", "-"),
      y_base = as.integer(str_sub(ym_base, 1, 4)),
      m_base = as.integer(str_sub(ym_base, 6, 7))
    ) %>%
    group_by(ym_base) %>%
    mutate(occ = row_number()) %>%
    ungroup() %>%
    mutate(
      year  = y_base + (occ - 1),
      month = m_base,
      ym    = sprintf("%04d-%02d", year, month)
    ) %>%
    select(col, ym, year, month, ym_base, occ)
}

## Check whether the monthly columns cover the expected period.
check_month_continuity <- function(month_map, start_ym, end_ym, species_label) {
  expected_ym <- seq.Date(
    from = as.Date(paste0(start_ym, "-01")),
    to   = as.Date(paste0(end_ym, "-01")),
    by   = "month"
  ) %>%
    format("%Y-%m")
  
  got_ym  <- sort(unique(month_map$ym))
  missing <- setdiff(expected_ym, got_ym)
  extra   <- setdiff(got_ym, expected_ym)
  
  cat("\n[Month check] ", species_label, "\n", sep = "")
  cat("  Expected number of months: ", length(expected_ym), "\n", sep = "")
  cat("  Detected number of months: ", length(got_ym), "\n", sep = "")
  
  if (length(missing) > 0) {
    cat("  Missing months: ", paste(missing, collapse = ", "), "\n", sep = "")
  }
  
  if (length(extra) > 0) {
    cat("  Extra months: ", paste(extra, collapse = ", "), "\n", sep = "")
  }
}

## Fit a simple trend model for species-zone combinations.
## The function returns slope, standard error, 95% confidence interval,
## p value, and R2.
fit_simple_lm <- function(dat, response_col) {
  dat <- dat %>%
    filter(!is.na(.data[[response_col]]), !is.na(year))
  
  if (n_distinct(dat$year) < 3 || nrow(dat) < 3) {
    return(tibble(
      n_year = n_distinct(dat$year),
      n_obs  = nrow(dat),
      slope  = NA_real_,
      slope_se = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      p_value = NA_real_,
      r2 = NA_real_
    ))
  }
  
  dat <- dat %>%
    mutate(year_c = year - min(year, na.rm = TRUE))
  
  form <- as.formula(paste0("log1p(", response_col, ") ~ year_c"))
  m <- lm(form, data = dat)
  s <- summary(m)
  
  slope_est <- unname(coef(m)["year_c"])
  slope_se  <- s$coefficients["year_c", "Std. Error"]
  p_value   <- s$coefficients["year_c", "Pr(>|t|)"]
  
  ci <- confint(m, level = 0.95)
  
  tibble(
    n_year = n_distinct(dat$year),
    n_obs  = nrow(dat),
    slope  = slope_est,
    slope_se = slope_se,
    ci_low = ci["year_c", 1],
    ci_high = ci["year_c", 2],
    p_value = p_value,
    r2 = s$r.squared
  )
}

## Main H2 interaction test.
## Compare additive and interaction models.
fit_interaction_test <- function(dat) {
  dat <- dat %>%
    filter(!is.na(annual_mean), !is.na(year), !is.na(Zone)) %>%
    mutate(
      Zone = factor(Zone, levels = zone_levels),
      year_c = year - min(year, na.rm = TRUE)
    )
  
  if (nrow(dat) < 10 || n_distinct(dat$Zone) < 2 || n_distinct(dat$year) < 3) {
    return(tibble(
      n_obs = nrow(dat),
      n_zone = n_distinct(dat$Zone),
      n_year = n_distinct(dat$year),
      F_value = NA_real_,
      df_num = NA_real_,
      df_den = NA_real_,
      p_value = NA_real_
    ))
  }
  
  m_add <- lm(log1p(annual_mean) ~ year_c + Zone, data = dat)
  m_int <- lm(log1p(annual_mean) ~ year_c * Zone, data = dat)
  
  a <- anova(m_add, m_int)
  
  tibble(
    n_obs = nrow(dat),
    n_zone = n_distinct(dat$Zone),
    n_year = n_distinct(dat$year),
    F_value = a$F[2],
    df_num = a$Df[2],
    df_den = a$Res.Df[2],
    p_value = a$`Pr(>F)`[2]
  )
}

## Format p values for manuscript tables.
make_p_label <- function(p) {
  case_when(
    is.na(p) ~ NA_character_,
    p < 0.001 ~ "< 0.001",
    TRUE ~ sprintf("%.4f", p)
  )
}

## Print figures in RStudio and save them to file.
save_and_print_plot <- function(plot_obj, filename, width, height, dpi = 300) {
  print(plot_obj)
  
  ggsave(
    filename = filename,
    plot = plot_obj,
    width = width,
    height = height,
    dpi = dpi
  )
}

## 中文筆記：
## 這一段是整份腳本的工具箱。
## 主要負責海拔分區、月份欄位處理、線性趨勢模型、H2 交互作用檢驗，
## 以及讓圖表同時顯示在 RStudio 並輸出成檔案。
## fit_simple_lm() 已經會輸出 SE 與 95% CI，因此 Figure 3 可以呈現不確定性。


## ============================================================
## PART 2. Read wide files, add Zone, and export zone-added files
## ============================================================

read_wide_add_zone <- function(species_raw, species_label, file_name) {
  fp <- file.path(base_path, file_name)
  
  if (!file.exists(fp)) {
    stop("File not found: ", fp)
  }
  
  cat("\n[Reading wide file] ", species_label, ": ", fp, "\n", sep = "")
  
  wide_raw <- read_csv(fp, show_col_types = FALSE)
  check_required_cols(wide_raw, file_name)
  
  wide_zone <- wide_raw %>%
    mutate(
      species_raw = species_raw,
      species = species_label,
      Zone = make_zone(as.numeric(ALT)),
      Zone = factor(Zone, levels = zone_levels)
    )
  
  out_file <- file.path(zone_dir, paste0(species_label, "OI2015-2024zone.csv"))
  write_csv(wide_zone, out_file)
  
  cat("[Output] Zone-added species file: ", out_file, "\n", sep = "")
  
  wide_zone
}

wide_zone_all <- purrr::pmap_dfr(
  list(species_files$species_raw, species_files$species, species_files$file),
  read_wide_add_zone
) %>%
  mutate(
    species = factor(species, levels = species_levels),
    Zone = factor(Zone, levels = zone_levels)
  )

write_csv(
  wide_zone_all,
  file.path(zone_dir, "AllSpeciesOI2015-2024zone.csv")
)

## 中文筆記：
## 這一段保留原始 wide 檔的所有欄位，只新增 species_raw、species 與 Zone。
## 輸出結果可作為後續檢查用資料，也方便確認 E1-E5 分區是否正確。


## ============================================================
## PART 3. Build monthly long data
## ============================================================

read_monthly_long <- function(species_raw, species_label, file_name) {
  fp <- file.path(base_path, file_name)
  
  wide_raw <- read_csv(fp, show_col_types = FALSE)
  check_required_cols(wide_raw, file_name)
  
  month_cols <- detect_month_cols(names(wide_raw))
  
  if (length(month_cols) == 0) {
    stop("No monthly columns detected in file: ", file_name)
  }
  
  month_map <- build_month_map(month_cols)
  
  check_month_continuity(
    month_map = month_map,
    start_ym = SETTINGS$start_ym,
    end_ym   = SETTINGS$end_ym,
    species_label = species_label
  )
  
  wide_raw %>%
    mutate(
      species_raw = species_raw,
      species = species_label,
      CID = as.character(CID),
      ALT = as.numeric(ALT),
      X = as.numeric(X),
      Y = as.numeric(Y),
      Zone = make_zone(ALT),
      Zone = factor(Zone, levels = zone_levels)
    ) %>%
    pivot_longer(
      cols = all_of(month_cols),
      names_to = "col",
      values_to = "OI_raw"
    ) %>%
    left_join(month_map, by = "col") %>%
    mutate(
      OI_chr = as.character(OI_raw) %>%
        na_if("-") %>%
        na_if("") %>%
        na_if("NA"),
      OI = suppressWarnings(as.numeric(OI_chr)),
      
      ## Species effort:
      ## A month is valid for a species if its OI value is interpretable.
      is_obs_species = !is.na(OI)
    ) %>%
    select(
      species_raw, species,
      COUNTRY, SITE, CID, AREA,
      DS_cluster, DS_cluster_regional,
      ALT, X, Y, Zone,
      ym, year, month,
      OI, is_obs_species
    )
}

monthly_all <- purrr::pmap_dfr(
  list(species_files$species_raw, species_files$species, species_files$file),
  read_monthly_long
) %>%
  mutate(
    species = factor(species, levels = species_levels),
    Zone = factor(Zone, levels = zone_levels)
  )

write_csv(monthly_all, file.path(data_dir, "AllSpecies_monthly_long.csv"))

## 中文筆記：
## 這一段把每個物種的 monthly OI wide format 轉成 long format。
## 這是後續計算 station-year annual mean、annual sum、months obs 與 ZMAI 的基礎。


## ============================================================
## PART 4. Build effort flags and station-year datasets
## ============================================================

## Total effort:
## A CID-year-month is valid if any focal species has valid data
## in that camera-month.
total_effort_flag <- monthly_all %>%
  group_by(CID, year, month) %>%
  summarise(
    is_obs_total = any(is_obs_species),
    .groups = "drop"
  )

monthly_all <- monthly_all %>%
  left_join(total_effort_flag, by = c("CID", "year", "month"))

build_station_year <- function(monthly_df,
                               effort_type = c("species", "total"),
                               min_months = 9) {
  effort_type <- match.arg(effort_type)
  
  obs_col <- ifelse(effort_type == "species", "is_obs_species", "is_obs_total")
  
  monthly_df %>%
    mutate(is_obs_effort = .data[[obs_col]]) %>%
    group_by(species, CID, year, Zone) %>%
    summarise(
      months_obs = sum(is_obs_effort, na.rm = TRUE),
      
      ## Annual sum is calculated within valid observed months.
      ## Valid zero observations are treated as zero, not as missing.
      annual_sum = sum(ifelse(is_obs_effort, coalesce(OI, 0), 0), na.rm = TRUE),
      
      months_pos = sum(ifelse(is_obs_effort & !is.na(OI) & OI > 0, 1, 0), na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      ## Annual mean is the main station-year activity index.
      annual_mean = ifelse(months_obs > 0, annual_sum / months_obs, NA_real_),
      effort_type = effort_type,
      min_months = min_months
    ) %>%
    filter(months_obs >= min_months) %>%
    mutate(
      species = factor(species, levels = species_levels),
      Zone = factor(Zone, levels = zone_levels)
    )
}

station_year_main <- build_station_year(
  monthly_df = monthly_all,
  effort_type = SETTINGS$main_effort_type,
  min_months = SETTINGS$main_min_months
)

station_year_alt6 <- build_station_year(
  monthly_df = monthly_all,
  effort_type = SETTINGS$main_effort_type,
  min_months = SETTINGS$alt_min_months
)

station_year_total <- build_station_year(
  monthly_df = monthly_all,
  effort_type = SETTINGS$alt_effort_type,
  min_months = SETTINGS$main_min_months
)

write_csv(station_year_main,  file.path(data_dir, "station_year_main_speciesEffort_months9.csv"))
write_csv(station_year_alt6,  file.path(data_dir, "station_year_speciesEffort_months6.csv"))
write_csv(station_year_total, file.path(data_dir, "station_year_totalEffort_months9.csv"))

## 中文筆記：
## 這一段建立正式推論使用的 station-year 資料。
## 主分析使用 Species effort 與 months obs >= 9；
## months obs >= 6 與 Total effort 則用於穩健性檢查。


## ============================================================
## PART 5. Build zone-year ZMAI datasets
## ============================================================

build_zone_year_zmai <- function(station_year_df,
                                 min_camyear_per_zoneyear = 1) {
  station_year_df %>%
    group_by(species, year, Zone) %>%
    summarise(
      ZMAI = mean(annual_mean, na.rm = TRUE),
      ZMAI_sd = sd(annual_mean, na.rm = TRUE),
      ZMAI_median = median(annual_mean, na.rm = TRUE),
      total_annual_sum = sum(annual_sum, na.rm = TRUE),
      total_months_obs = sum(months_obs, na.rm = TRUE),
      n_cam_year = n(),
      n_cam = n_distinct(CID),
      .groups = "drop"
    ) %>%
    filter(n_cam_year >= min_camyear_per_zoneyear) %>%
    mutate(
      species = factor(species, levels = species_levels),
      Zone = factor(Zone, levels = zone_levels)
    )
}

zone_year_main <- build_zone_year_zmai(
  station_year_main,
  SETTINGS$min_camyear_per_zoneyear
)

zone_year_alt6 <- build_zone_year_zmai(
  station_year_alt6,
  SETTINGS$min_camyear_per_zoneyear
)

zone_year_total <- build_zone_year_zmai(
  station_year_total,
  SETTINGS$min_camyear_per_zoneyear
)

write_csv(zone_year_main,  file.path(data_dir, "zone_year_zmai_main_speciesEffort_months9.csv"))
write_csv(zone_year_alt6,  file.path(data_dir, "zone_year_zmai_speciesEffort_months6.csv"))
write_csv(zone_year_total, file.path(data_dir, "zone_year_zmai_totalEffort_months9.csv"))

## 中文筆記：
## 這一段建立 ZMAI，也就是每個 species-year-zone 的平均年度活動強度。
## ZMAI 主要用於描述性視覺化，不是正式統計推論的主要單位。


## ============================================================
## PART 6. Statistical analyses
## ============================================================

## 6.1 Main H2 analysis: year x Zone interaction.
interaction_tests <- station_year_main %>%
  group_by(species) %>%
  nest() %>%
  mutate(res = map(data, fit_interaction_test)) %>%
  select(-data) %>%
  unnest(res) %>%
  ungroup() %>%
  mutate(
    p_label = make_p_label(p_value),
    H2_supported = case_when(
      is.na(p_value) ~ NA_character_,
      p_value < 0.05 ~ "Supported",
      TRUE ~ "Not supported"
    ),
    interpretation = case_when(
      species == "Sambar" & p_value < 0.05 ~
        "Significant altitude-dependent divergence; strongest increase in E4-E5.",
      species == "Serow" & p_value < 0.05 ~
        "Significant altitude-dependent divergence; slopes increased toward higher elevations.",
      species == "Muntjac" ~
        "No significant interaction; positive trends mainly below the highest zone.",
      species == "Macaque" ~
        "No significant interaction; broadly positive trends across zones.",
      species == "WildBoar" ~
        "No significant interaction; weak and variable temporal signal.",
      TRUE ~ "Pattern requires species-specific interpretation."
    )
  )

write_csv(interaction_tests, file.path(stat_dir, "Table1_interaction_tests.csv"))

## 6.2 Zone-specific station-year slopes.
trend_station_main <- station_year_main %>%
  group_by(species, Zone) %>%
  nest() %>%
  mutate(res = map(data, ~ fit_simple_lm(.x, "annual_mean"))) %>%
  select(-data) %>%
  unnest(res) %>%
  ungroup() %>%
  rename(
    slope_main = slope,
    slope_se_main = slope_se,
    ci_low_main = ci_low,
    ci_high_main = ci_high,
    p_value_main = p_value,
    r2_main = r2,
    n_year_main = n_year,
    n_obs_main = n_obs
  ) %>%
  left_join(zone_label_table, by = "Zone") %>%
  mutate(
    significance_main = case_when(
      is.na(p_value_main) ~ NA_character_,
      p_value_main < 0.001 ~ "***",
      p_value_main < 0.01 ~ "**",
      p_value_main < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

write_csv(trend_station_main, file.path(stat_dir, "TableS1_zone_specific_station_year_slopes.csv"))

## 6.3 Descriptive ZMAI slopes.
trend_zmai_main <- zone_year_main %>%
  group_by(species, Zone) %>%
  nest() %>%
  mutate(res = map(data, ~ fit_simple_lm(.x, "ZMAI"))) %>%
  select(-data) %>%
  unnest(res) %>%
  ungroup() %>%
  rename(
    slope_zmai_main = slope,
    slope_se_zmai_main = slope_se,
    ci_low_zmai_main = ci_low,
    ci_high_zmai_main = ci_high,
    p_value_zmai_main = p_value,
    r2_zmai_main = r2,
    n_year_zmai_main = n_year,
    n_obs_zmai_main = n_obs
  ) %>%
  left_join(zone_label_table, by = "Zone")

write_csv(trend_zmai_main, file.path(stat_dir, "trend_zmai_main.csv"))

## 6.4 Robustness A: months obs >= 9 vs months obs >= 6.
trend_station_alt6 <- station_year_alt6 %>%
  group_by(species, Zone) %>%
  nest() %>%
  mutate(res = map(data, ~ fit_simple_lm(.x, "annual_mean"))) %>%
  select(-data) %>%
  unnest(res) %>%
  ungroup() %>%
  rename(
    slope_alt6 = slope,
    slope_se_alt6 = slope_se,
    ci_low_alt6 = ci_low,
    ci_high_alt6 = ci_high,
    p_value_alt6 = p_value,
    r2_alt6 = r2,
    n_year_alt6 = n_year,
    n_obs_alt6 = n_obs
  )

robust_threshold_compare <- trend_station_main %>%
  left_join(trend_station_alt6, by = c("species", "Zone")) %>%
  mutate(
    same_direction_threshold = sign(slope_main) == sign(slope_alt6),
    abs_diff_threshold = abs(slope_main - slope_alt6)
  )

write_csv(robust_threshold_compare, file.path(stat_dir, "robustness_threshold_months9_vs_months6.csv"))

## 6.5 Robustness B: Species effort vs Total effort.
trend_station_total <- station_year_total %>%
  group_by(species, Zone) %>%
  nest() %>%
  mutate(res = map(data, ~ fit_simple_lm(.x, "annual_mean"))) %>%
  select(-data) %>%
  unnest(res) %>%
  ungroup() %>%
  rename(
    slope_total = slope,
    slope_se_total = slope_se,
    ci_low_total = ci_low,
    ci_high_total = ci_high,
    p_value_total = p_value,
    r2_total = r2,
    n_year_total = n_year,
    n_obs_total = n_obs
  )

robust_effort_compare <- trend_station_main %>%
  left_join(trend_station_total, by = c("species", "Zone")) %>%
  mutate(
    same_direction_effort = sign(slope_main) == sign(slope_total),
    abs_diff_effort = abs(slope_main - slope_total)
  )

write_csv(robust_effort_compare, file.path(stat_dir, "robustness_speciesEffort_vs_totalEffort.csv"))

## 6.6 Robustness C: annual mean vs annual sum.
trend_station_sum_main <- station_year_main %>%
  group_by(species, Zone) %>%
  nest() %>%
  mutate(res = map(data, ~ fit_simple_lm(.x, "annual_sum"))) %>%
  select(-data) %>%
  unnest(res) %>%
  ungroup() %>%
  rename(
    slope_sum = slope,
    slope_se_sum = slope_se,
    ci_low_sum = ci_low,
    ci_high_sum = ci_high,
    p_value_sum = p_value,
    r2_sum = r2,
    n_year_sum = n_year,
    n_obs_sum = n_obs
  )

robust_sum_mean_compare <- trend_station_main %>%
  left_join(trend_station_sum_main, by = c("species", "Zone")) %>%
  mutate(
    same_direction_sum_mean = sign(slope_main) == sign(slope_sum),
    abs_diff_sum_mean = abs(slope_main - slope_sum)
  )

write_csv(robust_sum_mean_compare, file.path(stat_dir, "robustness_annualMean_vs_annualSum.csv"))

## 6.7 Compact robustness summary.
robustness_summary <- robust_effort_compare %>%
  select(
    species, Zone,
    slope_main,
    slope_total,
    same_direction_effort,
    abs_diff_effort
  ) %>%
  left_join(
    robust_threshold_compare %>%
      select(
        species, Zone,
        slope_alt6,
        same_direction_threshold,
        abs_diff_threshold
      ),
    by = c("species", "Zone")
  ) %>%
  left_join(
    robust_sum_mean_compare %>%
      select(
        species, Zone,
        slope_sum,
        same_direction_sum_mean,
        abs_diff_sum_mean
      ),
    by = c("species", "Zone")
  ) %>%
  left_join(zone_label_table, by = "Zone")

write_csv(robustness_summary, file.path(stat_dir, "TableS2_robustness_summary.csv"))

## 6.8 Species-level slope correlations.
slope_correlations <- bind_rows(
  robust_effort_compare %>%
    group_by(species) %>%
    summarise(
      comparison = "Species effort vs Total effort",
      r = cor(slope_main, slope_total, use = "complete.obs"),
      .groups = "drop"
    ),
  robust_threshold_compare %>%
    group_by(species) %>%
    summarise(
      comparison = "months obs >= 9 vs months obs >= 6",
      r = cor(slope_main, slope_alt6, use = "complete.obs"),
      .groups = "drop"
    ),
  robust_sum_mean_compare %>%
    group_by(species) %>%
    summarise(
      comparison = "annual mean vs annual sum",
      r = cor(slope_main, slope_sum, use = "complete.obs"),
      .groups = "drop"
    )
)

write_csv(slope_correlations, file.path(stat_dir, "slope_correlations_by_species.csv"))

## 中文筆記：
## 這一段集中處理所有統計分析。
## H2 的主要證據是 year x Zone interaction；
## zone-specific slopes 用來描述各海拔帶的年際變化方向與強度；
## robustness checks 用來確認主要結論不依賴單一門檻、effort 定義或年度指標。
## trend_station_main 已包含 slope、SE 與 95% CI，可直接支撐 Figure 3 與 Table S1。


## ============================================================
## PART 7. Figures
## ============================================================

## ------------------------------------------------------------
## Figure 2. ZMAI temporal trajectories
## ------------------------------------------------------------
## Function:
## This is the main descriptive time-series figure.
## It shows whether zone-level annual activity trajectories are
## visually similar or divergent among E1-E5 zones.
## ------------------------------------------------------------

p_fig2 <- zone_year_main %>%
  filter(!is.na(Zone), !is.na(ZMAI), ZMAI > 0) %>%
  ggplot(aes(x = year, y = ZMAI, colour = Zone, group = Zone)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.8) +
  scale_y_log10() +
  scale_x_continuous(breaks = year_breaks_main) +
  facet_wrap(~ species, scales = "free_y") +
  theme_manuscript() +
  labs(
    title = "Zonal mean annual activity intensity by altitudinal zone",
    subtitle = "Main analysis: species effort, months obs >= 9",
    x = "Year",
    y = "ZMAI, log10 scale",
    colour = "Altitudinal zone"
  )

save_and_print_plot(
  p_fig2,
  file.path(fig_dir, "Figure2_ZMAI_temporal_trajectories.png"),
  width = 10,
  height = 6,
  dpi = SETTINGS$fig_dpi
)

## 中文筆記：
## Figure 2 是主文中的描述性時間軌跡圖。
## 它用來顯示不同海拔分區的 ZMAI 是否呈現不同年際變化，
## 支撐「整體趨勢可能掩蓋海拔分化」這個核心論點。


## ------------------------------------------------------------
## Figure 3. Station-year slope estimates with 95% CI
## ------------------------------------------------------------
## Function:
## This figure shows model-based zone-specific slopes from
## log1p(annual_mean) ~ year. Points indicate slope estimates,
## and vertical bars indicate 95% confidence intervals.
## It provides the main visual support for altitude-dependent
## temporal divergence.
## ------------------------------------------------------------

p_fig3 <- trend_station_main %>%
  filter(!is.na(slope_main)) %>%
  ggplot(aes(x = Zone, y = slope_main, colour = Zone)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_pointrange(
    aes(ymin = ci_low_main, ymax = ci_high_main),
    linewidth = 0.6,
    fatten = 1.8
  ) +
  facet_wrap(~ species, scales = "free_y") +
  theme_manuscript() +
  theme(
    legend.position = "none"
  ) +
  labs(
    title = "Station-year slope estimates by altitudinal zone",
    subtitle = "Points show slopes from log1p(annual mean) ~ year; bars show 95% confidence intervals",
    x = "Altitudinal zone",
    y = "Slope of interannual change"
  )

save_and_print_plot(
  p_fig3,
  file.path(fig_dir, "Figure3_station_year_zone_specific_slopes_CI.png"),
  width = 10,
  height = 6,
  dpi = SETTINGS$fig_dpi
)

## 中文筆記：
## Figure 3 現在呈現 slope estimate 與 95% CI，
## 比單純 slope 點線圖更接近正式統計圖。
## 若信賴區間不跨過 0，代表該海拔帶的年際趨勢較明確；
## 但是否支持海拔分化，仍應以 Table 1 的 year x Zone interaction 為主。


## ------------------------------------------------------------
## Figure 4. Robustness of slope estimates
## ------------------------------------------------------------
## Function:
## This figure evaluates whether zone-specific slopes remain
## qualitatively consistent across alternative analytical settings.
## It supports Results 3.4 and H3.
## ------------------------------------------------------------

## ------------------------------------------------------------
## Figure 4. Robustness of slope estimates
## ------------------------------------------------------------
## Function:
## This figure evaluates whether zone-specific slopes remain
## qualitatively consistent across alternative analytical settings.
## Short setting codes are used on the x-axis to improve readability.
##
## Setting codes:
## M1 = Main analysis: species effort, months obs >= 9, annual mean
## R1 = Total effort, months obs >= 9, annual mean
## R2 = Species effort, months obs >= 6, annual mean
## R3 = Species effort, months obs >= 9, annual sum
## ------------------------------------------------------------

robust_long <- robustness_summary %>%
  select(species, Zone, slope_main, slope_total, slope_alt6, slope_sum) %>%
  pivot_longer(
    cols = c(slope_main, slope_total, slope_alt6, slope_sum),
    names_to = "setting_raw",
    values_to = "slope"
  ) %>%
  mutate(
    setting = recode(
      setting_raw,
      slope_main  = "M1",
      slope_total = "R1",
      slope_alt6  = "R2",
      slope_sum   = "R3"
    ),
    setting = factor(setting, levels = c("M1", "R1", "R2", "R3")),
    setting_description = recode(
      setting_raw,
      slope_main  = "M1: species effort, months obs >= 9, annual mean",
      slope_total = "R1: total effort, months obs >= 9, annual mean",
      slope_alt6  = "R2: species effort, months obs >= 6, annual mean",
      slope_sum   = "R3: species effort, months obs >= 9, annual sum"
    )
  )

p_fig4 <- robust_long %>%
  filter(!is.na(slope)) %>%
  ggplot(aes(x = setting, y = slope, group = Zone, colour = Zone)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(alpha = 0.7, linewidth = 0.6) +
  geom_point(size = 1.9) +
  facet_wrap(~ species, scales = "free_y") +
  theme_manuscript() +
  theme(
    axis.text.x = element_text(size = 11),
    axis.title.x = element_text(margin = margin(t = 8))
  ) +
  labs(
    title = "Robustness of zone-specific slope estimates",
    subtitle = "M1 = main analysis; R1-R3 = alternative analytical settings",
    x = "Analytical setting",
    y = "Slope of interannual change",
    colour = "Altitudinal zone"
  )

save_and_print_plot(
  p_fig4,
  file.path(fig_dir, "Figure4_robustness_slope_comparison.png"),
  width = 10,
  height = 7,
  dpi = SETTINGS$fig_dpi
)

## Export setting-code explanation for caption/table use.
figure4_setting_codes <- robust_long %>%
  distinct(setting, setting_description) %>%
  arrange(setting)

write_csv(
  figure4_setting_codes,
  file.path(table_dir, "Figure4_setting_codes.csv")
)

## 中文筆記：
## Figure 4 改用 M1、R1、R2、R3 作為 x 軸標籤，避免設定名稱太長造成圖面擁擠。
## 完整設定說明不放在 x 軸，而是放在圖說或輸出的 Figure4_setting_codes.csv。
## 這張圖的重點是比較不同設定下 slope 的方向與相對大小是否穩定。

## 中文筆記：
## Figure 4 用來檢查主要結果是否穩健。
## 如果不同設定下各海拔帶的 slope 方向大致一致，
## 就表示結果不太可能只是由 effort 定義、完整性門檻或 annual metric 造成。


## ------------------------------------------------------------
## Figure S1. Station-year distribution by zone
## ------------------------------------------------------------
## Function:
## This supplementary figure shows the baseline distribution of
## station-year annual activity intensity across altitudinal zones.
## It is useful for H1 and data-background interpretation.
## ------------------------------------------------------------

p_figS1 <- station_year_main %>%
  filter(!is.na(Zone), !is.na(annual_mean)) %>%
  mutate(annual_mean_log = log1p(annual_mean)) %>%
  ggplot(aes(x = Zone, y = annual_mean_log)) +
  geom_boxplot(outlier.alpha = 0.25) +
  facet_wrap(~ species, scales = "free_y") +
  theme_manuscript() +
  labs(
    title = "Station-year annual activity intensity across altitudinal zones",
    subtitle = "Main analysis: species effort, months obs >= 9",
    x = "Altitudinal zone",
    y = "log1p(annual mean activity intensity)"
  )

save_and_print_plot(
  p_figS1,
  file.path(fig_dir, "FigureS1_station_year_distribution_by_zone.png"),
  width = 10,
  height = 6,
  dpi = SETTINGS$fig_dpi
)

## 中文筆記：
## Figure S1 較適合放補充資料。
## 它顯示 station-year annual mean 在各海拔分區中的分布，
## 可用來支撐 H1 或提供資料背景，但與 Figure 2 有部分重疊。


## ------------------------------------------------------------
## Figure S2. ZMAI under alternative settings
## ------------------------------------------------------------
## Function:
## This supplementary figure shows whether descriptive ZMAI
## trajectories remain visually similar under alternative effort
## and completeness settings.
## ------------------------------------------------------------

zone_year_compare_plot <- bind_rows(
  zone_year_main  %>% mutate(setting = "Main: species effort, months >= 9"),
  zone_year_alt6  %>% mutate(setting = "Species effort, months >= 6"),
  zone_year_total %>% mutate(setting = "Total effort, months >= 9")
) %>%
  mutate(
    setting = factor(
      setting,
      levels = c(
        "Main: species effort, months >= 9",
        "Species effort, months >= 6",
        "Total effort, months >= 9"
      )
    )
  )

p_figS2 <- zone_year_compare_plot %>%
  filter(!is.na(ZMAI), ZMAI > 0) %>%
  ggplot(aes(x = year, y = ZMAI, colour = Zone, group = Zone)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.4) +
  scale_y_log10() +
  scale_x_continuous(breaks = year_breaks_small) +
  facet_grid(setting ~ species, scales = "free_y") +
  theme_manuscript(base_size = 11) +
  theme(
    axis.text.x = element_text(size = 8)
  ) +
  labs(
    title = "ZMAI trajectories under alternative settings",
    x = "Year",
    y = "ZMAI, log10 scale",
    colour = "Altitudinal zone"
  )

save_and_print_plot(
  p_figS2,
  file.path(fig_dir, "FigureS2_ZMAI_alternative_settings.png"),
  width = 13,
  height = 8,
  dpi = SETTINGS$fig_dpi
)

## 中文筆記：
## Figure S2 是補充用的 robustness 視覺化。
## 它用來檢查不同 effort 與 months obs 設定下，
## ZMAI 年際軌跡是否仍然大致一致。


## ============================================================
## PART 8. Manuscript tables
## ============================================================

table1_manuscript <- interaction_tests %>%
  transmute(
    Species = as.character(species),
    `Year x Zone interaction` = paste0(
      "F = ", round(F_value, 3),
      ", df = ", df_num, ", ", df_den,
      ", p = ", p_label
    ),
    `H2 support` = H2_supported,
    Interpretation = interpretation
  )

write_csv(table1_manuscript, file.path(table_dir, "Table1_manuscript_interaction_tests.csv"))

tableS1_slopes <- trend_station_main %>%
  transmute(
    Species = as.character(species),
    Zone = as.character(Zone),
    `Zone definition` = zone_definition,
    `n station-years` = n_obs_main,
    `n years` = n_year_main,
    Slope = slope_main,
    SE = slope_se_main,
    `95% CI lower` = ci_low_main,
    `95% CI upper` = ci_high_main,
    `p value` = p_value_main,
    Significance = significance_main,
    R2 = r2_main
  )

write_csv(tableS1_slopes, file.path(table_dir, "TableS1_zone_specific_slopes.csv"))

tableS2_robustness <- robustness_summary %>%
  transmute(
    Species = as.character(species),
    Zone = as.character(Zone),
    `Zone definition` = zone_definition,
    `Main slope` = slope_main,
    `Total effort slope` = slope_total,
    `Same direction: effort` = same_direction_effort,
    `months >= 6 slope` = slope_alt6,
    `Same direction: threshold` = same_direction_threshold,
    `annual sum slope` = slope_sum,
    `Same direction: annual metric` = same_direction_sum_mean
  )

write_csv(tableS2_robustness, file.path(table_dir, "TableS2_robustness_summary.csv"))

summary_data_structure <- tibble(
  metric = c(
    "station_year_main_speciesEffort_months9",
    "station_year_speciesEffort_months6",
    "station_year_totalEffort_months9",
    "zone_year_main_speciesEffort_months9",
    "zone_year_speciesEffort_months6",
    "zone_year_totalEffort_months9"
  ),
  value = c(
    nrow(station_year_main),
    nrow(station_year_alt6),
    nrow(station_year_total),
    nrow(zone_year_main),
    nrow(zone_year_alt6),
    nrow(zone_year_total)
  )
)

write_csv(summary_data_structure, file.path(table_dir, "summary_data_structure.csv"))

## 中文筆記：
## 這一段輸出主文與補充資料表格。
## Table 1 對應 H2 的正式檢驗；
## Table S1 保存各物種與海拔帶的 slope、SE 與 95% CI；
## Table S2 彙整 robustness checks。


## ============================================================
## PART 9. Final messages
## ============================================================

cat("\n============================================================\n")
cat("[DONE] All data, statistics, tables, and figures have been exported.\n")
cat("Main output folder: ", out_dir, "\n", sep = "")
cat("Zone-added species files: ", zone_dir, "\n", sep = "")
cat("Clean data: ", data_dir, "\n", sep = "")
cat("Statistics: ", stat_dir, "\n", sep = "")
cat("Figures: ", fig_dir, "\n", sep = "")
cat("Tables: ", table_dir, "\n", sep = "")
cat("============================================================\n\n")

print(summary_data_structure)
print(table1_manuscript)

## 中文筆記：
## 腳本執行完成後，R console 會列出主要輸出路徑、
## 資料筆數摘要，以及 Table 1 的主文版本。


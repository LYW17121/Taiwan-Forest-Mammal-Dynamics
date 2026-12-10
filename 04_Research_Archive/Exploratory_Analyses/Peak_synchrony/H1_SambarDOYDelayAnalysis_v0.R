## =========================
## 0. Load packages
## =========================

# Install if needed (you已經裝過的可以略過這一段)
# install.packages(c("readxl", "dplyr", "tidyr", "stringr", "purrr", "broom"))

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(broom)

## =========================
## 1. Paths & basic settings
## =========================

# Base directory for your OI files
base_dir <- "R_2023-thesis/herbOI2015-2024"

# Species and file names (edit if your names differ)
species_files <- c(
  Sambar    = "SambarOI2015-2024.xlsx",
  Muntjac   = "MuntjacOI2015-2024.xlsx",
  WildBoar  = "WildBoarOI2015-2024.xlsx",
  Goat      = "GoatOI2015-2024.xlsx",
  Macaque   = "MacaqueOI2015-2024.xlsx",
  BlackBear = "BlackBearOI2015-2024.xlsx"
)

# Metadata columns (fixed for all species)
meta_cols <- c("COUNTRY", "SITE", "CID", "AREA", "ALT", "X", "Y")

## =========================
## 2. Function: compute slopes for one species
## =========================

compute_slopes_for_species <- function(file_path) {
  # 1) Read data
  df <- read_excel(file_path)
  
  # 2) Identify month columns
  #    - columns whose names start with "YYYY-MM"
  #    - keep only the first column for each year-month in case of duplicates
  raw_month_cols <- names(df)[str_detect(names(df), "^\\d{4}-\\d{2}")]
  
  if (length(raw_month_cols) == 0) {
    warning("No month-like columns found in: ", file_path)
    return(NULL)
  }
  
  ym_prefix <- str_sub(raw_month_cols, 1, 7)         # "YYYY-MM"
  month_cols <- raw_month_cols[!duplicated(ym_prefix)]  # keep first of each
  
  # 3) Long format: one row = one CID × one month
  df_long <- df %>%
    pivot_longer(
      cols      = all_of(month_cols),
      names_to  = "year_month",
      values_to = "OI"
    )
  
  # 4) Coerce OI to numeric (non-numeric -> NA)
  df_long <- df_long %>%
    mutate(
      OI = suppressWarnings(as.numeric(OI))
    ) %>%
    filter(!is.na(OI))
  
  # If everything is NA or empty after filtering, return NULL
  if (nrow(df_long) == 0) {
    warning("All OI values are NA / non-numeric in: ", file_path)
    return(NULL)
  }
  
  # 5) Extract year and month from "YYYY-MM..."
  df_long <- df_long %>%
    mutate(
      year  = as.integer(str_sub(year_month, 1, 4)),
      month = as.integer(str_sub(year_month, 6, 7))
    )
  
  # 6) Annual mean OI per CID
  #    Relaxed criterion: at least 3 months in that year
  df_yearly <- df_long %>%
    group_by(CID, year) %>%
    summarise(
      mean_OI = mean(OI, na.rm = TRUE),
      n_month = n(),
      .groups = "drop"
    ) %>%
    filter(n_month >= 3, !is.na(mean_OI))   # <-- relaxed here (was 6)
  
  # If no annual data survive, return NULL
  if (nrow(df_yearly) == 0) {
    warning("No yearly data with >=3 months in: ", file_path)
    return(NULL)
  }
  
  # 7) Function to get slope for one CID (at least 3 years)
  get_slope <- function(d) {
    # require >= 3 years to fit a trend
    if (nrow(d) < 3) {
      return(tibble(
        slope  = NA_real_,
        p_year = NA_real_,
        r2     = NA_real_,
        n_year = nrow(d)
      ))
    }
    m <- lm(mean_OI ~ year, data = d)
    s <- summary(m)
    tibble(
      slope  = coef(m)[["year"]],
      p_year = s$coefficients["year", "Pr(>|t|)"],
      r2     = s$r.squared,
      n_year = nrow(d)
    )
  }
  
  # 8) Apply to each CID
  slope_df <- df_yearly %>%
    group_by(CID) %>%
    group_modify(~ get_slope(.x)) %>%
    ungroup()
  
  # 9) Attach metadata (COUNTRY, SITE, AREA, ALT, X, Y)
  meta_df <- df %>%
    select(all_of(meta_cols)) %>%
    distinct()
  
  slope_full <- slope_df %>%
    left_join(meta_df, by = "CID") %>%
    relocate(COUNTRY, SITE, CID, AREA, ALT, X, Y,
             .before = slope)
  
  return(slope_full)
}

## =========================
## 3. Run for all species
## =========================

all_slopes_list <- imap(
  species_files,
  ~ {
    species_name <- .y
    file_name    <- .x
    file_path    <- file.path(base_dir, file_name)
    
    message("Processing species: ", species_name,
            " | file: ", file_path)
    
    slopes <- compute_slopes_for_species(file_path)
    
    if (is.null(slopes)) {
      # If no data, return an empty tibble with species column
      return(tibble(
        species = character(),
        COUNTRY = character(),
        SITE    = character(),
        CID     = character(),
        AREA    = character(),
        ALT     = numeric(),
        X       = numeric(),
        Y       = numeric(),
        slope   = numeric(),
        p_year  = numeric(),
        r2      = numeric(),
        n_year  = integer()
      ))
    }
    
    slopes$species <- species_name
    
    slopes %>%
      relocate(species, .before = COUNTRY)
  }
)

# Bind all species together
all_slopes <- bind_rows(all_slopes_list)

## Optional: save slopes table
write.csv(all_slopes,
          file.path(base_dir, "AllSpecies_Slopes2015-2024_relaxed.csv"),
          row.names = FALSE)

## =========================
## 4. Quick checks & H1 summaries
## =========================

# Check how many CID have / don't have slopes by species
slopes_na_table <- all_slopes %>%
  count(species, is_na_slope = is.na(slope))

print(slopes_na_table)

# H1 summary: overall annual trend per species
h1_summary <- all_slopes %>%
  filter(!is.na(slope)) %>%
  group_by(species) %>%
  summarise(
    n_cam         = n(),
    mean_slope    = mean(slope, na.rm = TRUE),
    median_slope  = median(slope, na.rm = TRUE),
    prop_pos      = mean(slope > 0, na.rm = TRUE),
    prop_neg      = mean(slope < 0, na.rm = TRUE),
    .groups       = "drop"
  )

print(h1_summary)

# Formal tests (t-test and Wilcoxon) for slope != 0 (H1)
h1_tests <- all_slopes %>%
  filter(!is.na(slope)) %>%
  group_split(species) %>%
  map_df(
    function(d) {
      sp <- unique(d$species)
      sl <- d$slope[!is.na(d$slope)]
      
      if (length(sl) < 5) {
        # too few cameras with slope
        return(tibble(
          species   = sp,
          n_cam     = length(sl),
          t_p       = NA_real_,
          wilcox_p  = NA_real_
        ))
      }
      
      t_p  <- t.test(sl, mu = 0)$p.value
      w_p  <- wilcox.test(sl, mu = 0)$p.value
      
      tibble(
        species   = sp,
        n_cam     = length(sl),
        t_p       = t_p,
        wilcox_p  = w_p
      )
    }
  )

print(h1_tests)

## =========================
## 5. Example models for H2 (altitude / region)
## =========================

# Simple example: one model per species
# slope ~ ALT + AREA + COUNTRY

fit_models <- all_slopes %>%
  filter(!is.na(slope)) %>%
  group_split(species) %>%
  map(
    function(d) {
      d$AREA    <- factor(d$AREA)
      d$COUNTRY <- factor(d$COUNTRY)
      m <- lm(slope ~ ALT + AREA + COUNTRY, data = d)
      list(
        species = unique(d$species),
        model   = m,
        tidy    = broom::tidy(m)
      )
    }
  )

# Example: see coefficients for Sambar (if exists)
sambar_fit <- fit_models[[which(sapply(fit_models, `[[`, "species") == "Sambar")]]
sambar_fit$tidy

library(ggplot2)

ggplot(all_slopes, aes(x = slope)) +
  geom_histogram(bins = 30) +
  facet_wrap(~ species, scales = "free_x") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_bw()

ggplot(all_slopes, aes(x = ALT, y = slope)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", se = FALSE) +
  facet_wrap(~ species, scales = "free_y") +
  theme_bw()


library(dplyr)
library(broom)

# 針對每個物種：slope ~ ALT
alt_models <- all_slopes %>%
  filter(!is.na(slope), !is.na(ALT)) %>%
  group_by(species) %>%
  group_modify(~ {
    m <- lm(slope ~ ALT, data = .x)
    tidy_m <- tidy(m)        # 係數表
    glance_m <- glance(m)    # R2 等指標
    tibble(
      term        = tidy_m$term,
      estimate    = tidy_m$estimate,
      p_value     = tidy_m$p.value,
      r2          = glance_m$r.squared[1]
    )
  }) %>%
  ungroup()

alt_models

# 示範對某一物種，例如 Muntjac
muntjac_data <- all_slopes %>% filter(species == "Muntjac", !is.na(slope))

m_muntjac <- lm(slope ~ ALT + AREA + COUNTRY, data = muntjac_data)
summary(m_muntjac)

# 檢定 ALT 有沒有貢獻
m0_muntjac <- lm(slope ~ AREA + COUNTRY, data = muntjac_data)
anova(m0_muntjac, m_muntjac)  # 看 ALT 加進來是否顯著改善模型

all_slopes_altband <- all_slopes %>%
  mutate(
    ALT_band = cut(
      ALT,
      breaks = c(0, 500, 1000, 1500, 2000, 4000),
      labels = c("0-500", "500-1000", "1000-1500", "1500-2000", ">2000"),
      include.lowest = TRUE
    )
  )

altband_summary <- all_slopes_altband %>%
  filter(!is.na(slope), !is.na(ALT_band)) %>%
  group_by(species, ALT_band) %>%
  summarise(
    n_cam = n(),
    mean_slope = mean(slope, na.rm = TRUE),
    median_slope = median(slope, na.rm = TRUE),
    .groups = "drop"
  )

altband_summary

library(dplyr)
library(purrr)

# Kruskal-Wallis：每一物種，測試 slope 在不同海拔帶是否有差異
kw_altband <- all_slopes_altband %>%
  filter(!is.na(slope), !is.na(ALT_band)) %>%
  group_split(species) %>%
  map_df(function(d) {
    sp <- unique(d$species)
    if (n_distinct(d$ALT_band) < 2) {
      return(tibble(
        species = sp,
        kw_p    = NA_real_
      ))
    }
    k <- kruskal.test(slope ~ ALT_band, data = d)
    tibble(
      species = sp,
      kw_p    = k$p.value
    )
  })

kw_altband


## ===== 0. Packages & basic settings =====
library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(broom)
library(ggplot2)

# Base directory and species file names
base_dir <- "R_2023-thesis/herbOI2015-2024"

species_files <- c(
  Sambar    = "SambarOI2015-2024.xlsx",
  Muntjac   = "MuntjacOI2015-2024.xlsx",
  WildBoar  = "WildBoarOI2015-2024.xlsx",
  Goat      = "GoatOI2015-2024.xlsx",
  Macaque   = "MacaqueOI2015-2024.xlsx",
  BlackBear = "BlackBearOI2015-2024.xlsx"
)

# Metadata columns
meta_cols <- c("COUNTRY", "SITE", "CID", "AREA", "ALT", "X", "Y")

## Helper: build a yearly dataset (per camera × year)
build_annual_OI <- function(file_path) {
  # Read Excel
  df <- read_excel(file_path)
  
  # Identify month columns, like "2015-09"
  month_cols <- names(df)[str_detect(names(df), "^\\d{4}-\\d{2}$")]
  
  # Long format, one row = one CID x one month
  df_long <- df %>%
    select(all_of(meta_cols), all_of(month_cols)) %>%
    pivot_longer(
      cols      = all_of(month_cols),
      names_to  = "year_month",
      values_to = "OI"
    ) %>%
    mutate(
      # Convert OI to numeric if needed
      OI   = suppressWarnings(as.numeric(OI)),
      year = as.integer(str_sub(year_month, 1, 4))
    ) %>%
    filter(!is.na(OI))
  
  # Collapse to yearly level per CID
  df_yearly <- df_long %>%
    group_by(COUNTRY, SITE, CID, AREA, ALT, X, Y, year) %>%
    summarise(
      mean_OI = mean(OI, na.rm = TRUE),
      any_pos = any(OI > 0, na.rm = TRUE),  # presence in that year
      .groups = "drop"
    )
  
  return(df_yearly)
}
## ===== 1. Weighted quantiles over time =====

# Helper: weighted quantile for a single probability p
wtd_quantile1 <- function(x, w, p) {
  # Remove NA and non-positive weights
  ok <- !is.na(x) & !is.na(w) & w > 0
  x <- x[ok]
  w <- w[ok]
  
  if (length(x) == 0) return(NA_real_)
  
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  cum_w <- cumsum(w) / sum(w)
  
  # First x where cumulative weight >= p
  idx <- which(cum_w >= p)[1]
  x[idx]
}

# Compute weighted quantiles per species, per year (and per AREA)
compute_quantiles_for_species <- function(file_path, species_name) {
  yearly <- build_annual_OI(file_path)
  
  # Overall Taiwan (all AREA combined)
  q_all <- yearly %>%
    group_by(species = species_name, year) %>%
    summarise(
      total_weight = sum(mean_OI, na.rm = TRUE),
      q10 = wtd_quantile1(ALT, mean_OI, 0.10),
      q25 = wtd_quantile1(ALT, mean_OI, 0.25),
      q50 = wtd_quantile1(ALT, mean_OI, 0.50),
      n_cam = n(),
      .groups = "drop"
    )
  
  # By AREA (N/C/S/E)
  q_area <- yearly %>%
    group_by(species = species_name, AREA, year) %>%
    summarise(
      total_weight = sum(mean_OI, na.rm = TRUE),
      q10 = wtd_quantile1(ALT, mean_OI, 0.10),
      q25 = wtd_quantile1(ALT, mean_OI, 0.25),
      q50 = wtd_quantile1(ALT, mean_OI, 0.50),
      n_cam = n(),
      .groups = "drop"
    )
  
  list(all = q_all, area = q_area)
}

# Run for all species
quant_results_list <- imap(
  species_files,
  ~ {
    sp <- .y
    fn <- .x
    fp <- file.path(base_dir, fn)
    message("Computing weighted quantiles for: ", sp)
    compute_quantiles_for_species(fp, sp)
  }
)

quant_all_species  <- bind_rows(lapply(quant_results_list, `[[`, "all"))
quant_area_species <- bind_rows(lapply(quant_results_list, `[[`, "area"))

# (Optional) save
write.csv(quant_all_species,
          file.path(base_dir, "AllSpecies_WeightedQuantiles_byYear.csv"),
          row.names = FALSE)

write.csv(quant_area_species,
          file.path(base_dir, "AllSpecies_WeightedQuantiles_byYear_AREA.csv"),
          row.names = FALSE)
## Trend of quantiles over time (overall, all AREA combined)

quant_trend <- quant_all_species %>%
  pivot_longer(cols = c(q10, q25, q50),
               names_to = "quantile",
               values_to = "alt_q") %>%
  filter(!is.na(alt_q)) %>%
  group_split(species, quantile) %>%
  map_df(function(d) {
    sp  <- unique(d$species)
    q   <- unique(d$quantile)
    if (nrow(d) < 3) {
      return(tibble(
        species  = sp,
        quantile = q,
        slope    = NA_real_,
        p_year   = NA_real_,
        r2       = NA_real_
      ))
    }
    m <- lm(alt_q ~ year, data = d)
    s <- summary(m)
    tibble(
      species  = sp,
      quantile = q,
      slope    = coef(m)[["year"]],
      p_year   = s$coefficients["year", "Pr(>|t|)"],
      r2       = s$r.squared
    )
  })

quant_trend
## Trend of quantiles over time by AREA

quant_trend_area <- quant_area_species %>%
  pivot_longer(cols = c(q10, q25, q50),
               names_to = "quantile",
               values_to = "alt_q") %>%
  filter(!is.na(alt_q)) %>%
  group_split(species, AREA, quantile) %>%
  map_df(function(d) {
    sp  <- unique(d$species)
    ar  <- unique(d$AREA)
    q   <- unique(d$quantile)
    if (nrow(d) < 3) {
      return(tibble(
        species  = sp,
        AREA     = ar,
        quantile = q,
        slope    = NA_real_,
        p_year   = NA_real_,
        r2       = NA_real_
      ))
    }
    m <- lm(alt_q ~ year, data = d)
    s <- summary(m)
    tibble(
      species  = sp,
      AREA     = ar,
      quantile = q,
      slope    = coef(m)[["year"]],
      p_year   = s$coefficients["year", "Pr(>|t|)"],
      r2       = s$r.squared
    )
  })

quant_trend_area
## ===== 2. Presence vs ALT gradient over time (logistic regression) =====

# Build yearly presence dataset for all species
presence_all <- imap_dfr(
  species_files,
  ~ {
    sp <- .y
    fn <- .x
    fp <- file.path(base_dir, fn)
    message("Building annual presence for: ", sp)
    yearly <- build_annual_OI(fp)
    yearly %>%
      mutate(
        species  = sp,
        presence = any_pos,
        year_c   = year - 2019  # center year (2019 as mid-point)
      )
  }
)

# Fit logistic regression per species: presence ~ ALT * year_c + AREA + COUNTRY
logit_results <- presence_all %>%
  filter(!is.na(ALT)) %>%
  group_split(species) %>%
  map_df(function(d) {
    sp <- unique(d$species)
    
    # Ensure factors
    d$AREA    <- factor(d$AREA)
    d$COUNTRY <- factor(d$COUNTRY)
    
    # Need both 0 and 1 for presence
    if (length(unique(d$presence)) < 2) {
      return(tibble(
        species      = sp,
        n_obs        = nrow(d),
        beta_ALT     = NA_real_,
        p_ALT        = NA_real_,
        beta_year    = NA_real_,
        p_year       = NA_real_,
        beta_inter   = NA_real_,
        p_inter      = NA_real_
      ))
    }
    
    m <- glm(presence ~ ALT * year_c + AREA + COUNTRY,
             data = d,
             family = binomial)
    
    coefs <- broom::tidy(m)
    
    get_est <- function(term_name) {
      row <- coefs %>% filter(term == term_name)
      if (nrow(row) == 0) return(c(NA_real_, NA_real_))
      c(row$estimate, row$p.value)
    }
    
    ALT_est       <- get_est("ALT")
    year_est      <- get_est("year_c")
    inter_est     <- get_est("ALT:year_c")
    
    tibble(
      species      = sp,
      n_obs        = nrow(d),
      beta_ALT     = ALT_est[1],
      p_ALT        = ALT_est[2],
      beta_year    = year_est[1],
      p_year       = year_est[2],
      beta_inter   = inter_est[1],   # ALT × year_c
      p_inter      = inter_est[2]
    )
  })

logit_results

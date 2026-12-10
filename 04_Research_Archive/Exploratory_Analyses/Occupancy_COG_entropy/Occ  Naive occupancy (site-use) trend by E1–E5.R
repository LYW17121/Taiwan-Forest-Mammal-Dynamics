## ============================================================
## v3.1-Occ  Naive occupancy (site-use) trend by E1–E5
## - Uses wide monthly files (Sambar/Muntjac) or AllSpecies if you want
## - Defines CID-year "occupied" if any observed month has OI > 0
## - Zone-year occupancy = n_occ / n_site_year (among months_obs>0)
## - Trend models (binomial GLM):
##     OccNaive:  cbind(n_occ, n_total-n_occ) ~ year_c
##     OccAdj   :  ... ~ year_c + log1p(mean_months_obs)
## - NOTE: This is "naive occupancy / annual site-use", not detection-corrected ψ.
## ============================================================

pkgs <- c("readr","dplyr","tidyr","stringr","purrr","tibble","broom","ggplot2")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

## ---- Reuse your helper (already in your script) ----
## detect_month_cols(), wide_to_monthly_long()

make_occ_cid_year <- function(monthly_df){
  # monthly_df: species, CID, year, month, OI, ALT_zone, is_obs, is_pos
  monthly_df %>%
    group_by(species, CID, year) %>%
    summarise(
      months_obs = sum(is_obs),
      occ_any    = as.integer(any(is_pos, na.rm = TRUE)),  # 1 if any OI>0 in observed months
      ALT_zone   = first(ALT_zone),
      .groups = "drop"
    ) %>%
    filter(months_obs > 0, !is.na(ALT_zone))
}

make_occ_zone_year <- function(occ_cy){
  occ_cy %>%
    group_by(species, year, ALT_zone) %>%
    summarise(
      n_total = n(),                 # number of CID-year with any observed month
      n_occ   = sum(occ_any),        # number of CID-year with any positive month
      occ_rate = ifelse(n_total > 0, n_occ / n_total, NA_real_),
      mean_months_obs = mean(months_obs),
      n_cam = n_distinct(CID),
      .groups = "drop"
    )
}

fit_glm_binom_extract <- function(dat, formula, slope_term = "year_c"){
  # Require >= 3 years to estimate a meaningful trend
  if (n_distinct(dat$year) < 3) {
    return(tibble(
      n_year = n_distinct(dat$year),
      intercept = NA_real_,
      slope = NA_real_,
      p_value = NA_real_,
      dev_explained = NA_real_
    ))
  }
  m <- glm(formula, data = dat, family = binomial())
  sm <- summary(m)
  # pseudo deviance explained (rough)
  dev_explained <- 1 - (m$deviance / m$null.deviance)
  
  tibble(
    n_year = n_distinct(dat$year),
    intercept = unname(coef(m)[1]),
    slope = unname(coef(m)[slope_term]),
    p_value = sm$coefficients[slope_term, "Pr(>|z|)"],
    dev_explained = dev_explained
  )
}

## ============================================================
## 1) Build monthly long for each species (Sambar/Muntjac)
## ============================================================
# paths reused from your v3.1 code:
# path_sambar, path_muntjac

occ_zone_year_all <- list()

if (file.exists(path_sambar)) {
  Sambar_raw <- read_csv(path_sambar, show_col_types = FALSE)
  sam_m <- wide_to_monthly_long(Sambar_raw, "Sambar")
  sam_cy <- make_occ_cid_year(sam_m)
  occ_zone_year_all[["Sambar"]] <- make_occ_zone_year(sam_cy)
}
if (file.exists(path_muntjac)) {
  Muntjac_raw <- read_csv(path_muntjac, show_col_types = FALSE)
  mun_m <- wide_to_monthly_long(Muntjac_raw, "Muntjac")
  mun_cy <- make_occ_cid_year(mun_m)
  occ_zone_year_all[["Muntjac"]] <- make_occ_zone_year(mun_cy)
}

occ_zy <- bind_rows(occ_zone_year_all)

stopifnot(nrow(occ_zy) > 0)
occ_zy <- occ_zy %>%
  mutate(
    ALT_zone = factor(ALT_zone, levels = c("E1","E2","E3","E4","E5"))
  )

min_year <- min(occ_zy$year, na.rm = TRUE)
occ_zy <- occ_zy %>% mutate(year_c = year - min_year)

cat("\n[INFO] occ_zy head:\n")
print(head(occ_zy, 10))

## ============================================================
## 2) Trend models per species × ALT_zone
## ============================================================

trend_occ_naive <- occ_zy %>%
  filter(!is.na(n_total), n_total > 0) %>%
  group_by(species, ALT_zone) %>%
  nest() %>%
  mutate(res = map(data, ~fit_glm_binom_extract(
    .x,
    cbind(n_occ, n_total - n_occ) ~ year_c
  ))) %>%
  select(-data) %>%
  unnest(res) %>%
  mutate(model = "OccNaive") %>%
  ungroup()

trend_occ_adj <- occ_zy %>%
  filter(!is.na(n_total), n_total > 0,
         !is.na(mean_months_obs), mean_months_obs > 0) %>%
  group_by(species, ALT_zone) %>%
  nest() %>%
  mutate(res = map(data, ~fit_glm_binom_extract(
    .x,
    cbind(n_occ, n_total - n_occ) ~ year_c + log1p(mean_months_obs)
  ))) %>%
  select(-data) %>%
  unnest(res) %>%
  mutate(model = "OccAdj_meanMonths") %>%
  ungroup()

trend_occ_all <- bind_rows(trend_occ_naive, trend_occ_adj)

cat("\n[INFO] trend_occ_all head:\n")
print(head(trend_occ_all, 12))

## ============================================================
## 3) Export
## ============================================================
out_occ <- file.path(base_path, "SpeciesYearZone_Trend_OccupancyNaive_E1E5.csv")
write_csv(trend_occ_all, out_occ)
cat("\n[INFO] Wrote:", out_occ, "\n")

## ============================================================
## 4) Quick plots (occupancy rate by year)
## ============================================================
p_occ <- occ_zy %>%
  ggplot(aes(x = year, y = occ_rate, colour = ALT_zone, group = ALT_zone)) +
  geom_line() + geom_point() +
  facet_wrap(~ species, scales = "free_y") +
  theme_minimal() +
  labs(
    title  = "Naive occupancy (annual site-use): proportion of CID-year with any detection",
    y      = "Occupancy rate (n_occ / n_total)",
    x      = "Year",
    colour = "Elevation zone"
  )
print(p_occ)

cat("\nDONE (naive occupancy trend).\n")

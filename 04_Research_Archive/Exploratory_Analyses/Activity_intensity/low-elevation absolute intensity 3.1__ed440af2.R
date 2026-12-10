## ============================================================
## v3.1  Species-Year-Zone trend + effort correction (fixed)
## - Fixes ALT_zone missing error from group_modify()
## - Builds effort by zone-year for Muntjac/Sambar from wide monthly files
## - Produces 2 effort definitions:
##     (1) cam_year  = number of CID-year with any observed month
##     (2) months_obs = total observed months summed across CID-year
## - Outputs 3 trend models:
##     AbsI : log1p(I_zone_all) ~ year_c
##     RateI: log1p(I_rate)     ~ year_c
##     AdjI : log1p(I_zone_all) ~ year_c + log1p(effort)
## ============================================================

## =========================
## 0) Install + load packages
## =========================
pkgs <- c("readr","dplyr","tidyr","stringr","ggplot2","tibble","purrr","broom")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

## =========================
## 1) Paths (FIXED)
## =========================
cat("[INFO] getwd(): ", getwd(), "\n")

base_path <- "herbOI2015-2024"  # <- 重點：不要再寫 R_2023-thesis/...
in_file <- file.path(base_path, "SpeciesYearZone_AltZones_AllSpecies_500m_bw5km.csv")

cat("[INFO] in_file: ", in_file, "\n")
cat("[INFO] exists? ", file.exists(in_file), "\n")
stopifnot(file.exists(in_file))


# Raw wide monthly files (used only when effort is not in the zone-year table)
path_sambar  <- file.path(base_path, "SambarOI2015-2024DBSCAN.csv")
path_muntjac <- file.path(base_path, "MuntjacOI2015-2024DBSCAN.csv")

# Fallback for this chat environment (safe to keep)
fallback_sambar  <- "/mnt/data/SambarOI2015-2024DBSCAN.csv"
fallback_muntjac <- "/mnt/data/MuntjacOI2015-2024DBSCAN.csv"
if (!file.exists(path_sambar)  && file.exists(fallback_sambar))  path_sambar  <- fallback_sambar
if (!file.exists(path_muntjac) && file.exists(fallback_muntjac)) path_muntjac <- fallback_muntjac

## =========================
## 2) Read zone-year table + recode ALT_zone to E1–E5
## =========================
syz_raw <- read_csv(in_file, show_col_types = FALSE)

# Identify which column stores elevation zone labels
# (You can extend this list if your table uses other names.)
alt_candidates <- c("ALT_zone","alt_zone","elev_zone","ElevationZone")
alt_col <- alt_candidates[alt_candidates %in% names(syz_raw)][1]
if (is.na(alt_col)) stop("Cannot find an elevation-zone column in the zone-year table.")

syz <- syz_raw %>%
  mutate(
    species     = as.character(species),
    year        = as.integer(year),
    I_zone_all  = suppressWarnings(as.numeric(I_zone_all)),
    I_total_all = suppressWarnings(as.numeric(I_total_all)),
    ALT_zone_raw = as.character(.data[[alt_col]])
  ) %>%
  mutate(
    # Recode to E1–E5, while keeping original labels in ALT_zone_raw
    ALT_zone = case_when(
      ALT_zone_raw %in% c("E1","E2","E3","E4","E5") ~ ALT_zone_raw,
      ALT_zone_raw == "urban_low" ~ "E1",   # < 300 m
      ALT_zone_raw == "foothill"  ~ "E2",   # 300–800 m
      ALT_zone_raw == "shallow"   ~ "E3",   # 800–1200 m
      ALT_zone_raw == "mid_high"  ~ "E4",   # 1200–2000 m
      ALT_zone_raw == "high_core" ~ "E5",   # ≥ 2000 m
      TRUE ~ NA_character_
    ),
    ALT_zone = factor(ALT_zone, levels = c("E1","E2","E3","E4","E5"))
  )

cat("\n[INFO] Zone-year table loaded.\n")
print(table(syz$ALT_zone, useNA = "ifany"))

## =========================
## 3) Detect effort columns inside the zone-year table (if any)
## =========================
effort_candidates <- c(
  "effort","Effort",
  "months_obs","months_obs_total","months_total",
  "n_cam","n_camera","n_cameras",
  "n_cam_year","n_camera_year","camera_year_n",
  "n_cell","n_grid","n_gridcell"
)
effort_in_table <- intersect(effort_candidates, names(syz))
if (length(effort_in_table) > 0) {
  cat("\n[INFO] Effort column(s) found in zone-year table:\n")
  print(effort_in_table)
} else {
  cat("\n[WARNING] No effort-like column found in zone-year table.\n",
      "          Will reconstruct effort for Sambar/Muntjac from wide monthly files.\n", sep = "")
}

## =========================
## 4) Reconstruct effort (Sambar/Muntjac only) from wide monthly files
## =========================
detect_month_cols <- function(nms) {
  nms[stringr::str_detect(nms, "^\\d{4}[-_.]\\d{2}$")]
}

wide_to_monthly_long <- function(dat, species_label) {
  nms <- names(dat)
  month_cols <- detect_month_cols(nms)
  if (length(month_cols) == 0) stop("No YYYY-MM style columns detected in wide raw file.")
  
  required_meta <- c("CID","ALT")
  miss <- setdiff(required_meta, nms)
  if (length(miss) > 0) stop(paste("Missing required meta columns:", paste(miss, collapse = ", ")))
  
  dat %>%
    mutate(
      CID = as.character(CID),
      ALT = suppressWarnings(as.numeric(ALT))
    ) %>%
    pivot_longer(
      cols = all_of(month_cols),
      names_to = "ym",
      values_to = "OI_raw"
    ) %>%
    mutate(
      ym = str_replace_all(ym, "[-_.]", "-"),
      year  = as.integer(str_sub(ym, 1, 4)),
      month = as.integer(str_sub(ym, 6, 7)),
      OI_chr = as.character(OI_raw),
      OI_chr = na_if(OI_chr, "-"),
      OI_chr = na_if(OI_chr, ""),
      OI_chr = na_if(OI_chr, "NA"),
      OI = suppressWarnings(as.numeric(OI_chr)),
      species = species_label,
      is_obs = !is.na(OI),
      is_pos = !is.na(OI) & OI > 0,
      ALT_zone = case_when(
        is.na(ALT) ~ NA_character_,
        ALT < 300  ~ "E1",
        ALT < 800  ~ "E2",
        ALT < 1200 ~ "E3",
        ALT < 2000 ~ "E4",
        TRUE       ~ "E5"
      ),
      ALT_zone = factor(ALT_zone, levels = c("E1","E2","E3","E4","E5"))
    ) %>%
    select(species, CID, year, month, OI, ALT_zone, is_obs, is_pos)
}

make_annual_from_monthly <- function(monthly_df) {
  monthly_df %>%
    group_by(species, CID, year) %>%
    summarise(
      months_obs = sum(is_obs),
      months_pos = sum(is_pos),
      annual_sum = sum(OI, na.rm = TRUE),
      annual_mean = ifelse(months_obs > 0, annual_sum / months_obs, NA_real_),
      ALT_zone = first(ALT_zone),
      .groups = "drop"
    )
}

effort_by_zone_year <- function(annual_df) {
  annual_df %>%
    filter(months_obs > 0) %>%
    group_by(species, year, ALT_zone) %>%
    summarise(
      eff_cam_year   = n(),             # number of CID-year with any observed month
      eff_months_obs = sum(months_obs), # total observed months across CID-year
      n_cam          = n_distinct(CID),
      .groups = "drop"
    )
}

reconstructed_effort <- NULL
if (length(effort_in_table) == 0) {
  can_sambar  <- file.exists(path_sambar)
  can_muntjac <- file.exists(path_muntjac)
  
  if (!can_sambar && !can_muntjac) {
    cat("\n[WARNING] Raw wide monthly files not found; cannot reconstruct effort.\n",
        "          Effort-corrected metrics will be NA.\n", sep = "")
  } else {
    eff_list <- list()
    if (can_sambar) {
      Sambar_raw <- read_csv(path_sambar, show_col_types = FALSE)
      sam_m <- wide_to_monthly_long(Sambar_raw, "Sambar")
      sam_a <- make_annual_from_monthly(sam_m)
      eff_list[["Sambar"]] <- effort_by_zone_year(sam_a)
    }
    if (can_muntjac) {
      Muntjac_raw <- read_csv(path_muntjac, show_col_types = FALSE)
      mun_m <- wide_to_monthly_long(Muntjac_raw, "Muntjac")
      mun_a <- make_annual_from_monthly(mun_m)
      eff_list[["Muntjac"]] <- effort_by_zone_year(mun_a)
    }
    
    reconstructed_effort <- bind_rows(eff_list)
    cat("\n[INFO] Effort reconstructed (head):\n")
    print(head(reconstructed_effort, 10))
  }
}

## =========================
## 5) Build effort variables in syz
##    Priority: effort column in table > reconstructed effort
## =========================
syz2 <- syz

if (length(effort_in_table) > 0) {
  # If your table already has an effort column, pick the first one.
  eff_name <- effort_in_table[1]
  cat("\n[INFO] Using effort column from zone-year table:", eff_name, "\n")
  
  syz2 <- syz2 %>%
    mutate(
      eff_cam_year   = suppressWarnings(as.numeric(.data[[eff_name]])),
      eff_months_obs = suppressWarnings(as.numeric(.data[[eff_name]]))
    )
} else if (!is.null(reconstructed_effort)) {
  cat("\n[INFO] Joining reconstructed effort into zone-year table (Sambar/Muntjac only).\n")
  syz2 <- syz2 %>%
    left_join(
      reconstructed_effort,
      by = c("species","year","ALT_zone")
    )
} else {
  syz2 <- syz2 %>%
    mutate(eff_cam_year = NA_real_, eff_months_obs = NA_real_)
}

# Build two effort-corrected rates
syz2 <- syz2 %>%
  mutate(
    I_rate_camyear = ifelse(!is.na(eff_cam_year) & eff_cam_year > 0,
                            I_zone_all / eff_cam_year, NA_real_),
    I_rate_months  = ifelse(!is.na(eff_months_obs) & eff_months_obs > 0,
                            I_zone_all / eff_months_obs, NA_real_)
  )

cat("\n[INFO] Effort availability (% non-NA):\n")
print(syz2 %>% summarise(
  pct_eff_cam_year   = mean(!is.na(eff_cam_year)) * 100,
  pct_eff_months_obs = mean(!is.na(eff_months_obs)) * 100
))

## =========================
## 6) Trend models using nest + map (robust; no ALT_zone scoping bugs)
## =========================
fit_lm_extract <- function(dat, formula, slope_term = "year_c") {
  # Need >= 3 distinct years
  if (n_distinct(dat$year) < 3) {
    return(tibble(
      n_year = n_distinct(dat$year),
      intercept = NA_real_,
      slope = NA_real_,
      p_value = NA_real_,
      r2 = NA_real_
    ))
  }
  m <- lm(formula, data = dat)
  s <- summary(m)
  coefs <- s$coefficients
  tibble(
    n_year = n_distinct(dat$year),
    intercept = unname(coef(m)[1]),
    slope = unname(coef(m)[slope_term]),
    p_value = coefs[slope_term, "Pr(>|t|)"],
    r2 = s$r.squared
  )
}

# Center year to avoid huge negative intercepts
min_year <- min(syz2$year, na.rm = TRUE)
syz2 <- syz2 %>% mutate(year_c = year - min_year)

trend_absI <- syz2 %>%
  filter(!is.na(ALT_zone), !is.na(I_zone_all), I_zone_all >= 0) %>%
  group_by(species, ALT_zone) %>%
  tidyr::nest() %>%
  mutate(res = purrr::map(data, ~fit_lm_extract(.x, log1p(I_zone_all) ~ year_c))) %>%
  select(-data) %>%
  unnest(res) %>%
  mutate(model = "AbsI") %>%
  ungroup()

# Two RateI versions (cam_year vs months_obs)
trend_rateI_camyear <- syz2 %>%
  filter(!is.na(ALT_zone), !is.na(I_rate_camyear), I_rate_camyear >= 0) %>%
  group_by(species, ALT_zone) %>%
  nest() %>%
  mutate(res = map(data, ~fit_lm_extract(.x, log1p(I_rate_camyear) ~ year_c))) %>%
  select(-data) %>%
  unnest(res) %>%
  mutate(model = "RateI_camyear") %>%
  ungroup()

trend_rateI_months <- syz2 %>%
  filter(!is.na(ALT_zone), !is.na(I_rate_months), I_rate_months >= 0) %>%
  group_by(species, ALT_zone) %>%
  nest() %>%
  mutate(res = map(data, ~fit_lm_extract(.x, log1p(I_rate_months) ~ year_c))) %>%
  select(-data) %>%
  unnest(res) %>%
  mutate(model = "RateI_months") %>%
  ungroup()

# AdjI: control effort as covariate (also two versions)
trend_adjI_camyear <- syz2 %>%
  filter(!is.na(ALT_zone), !is.na(I_zone_all), I_zone_all >= 0,
         !is.na(eff_cam_year), eff_cam_year > 0) %>%
  group_by(species, ALT_zone) %>%
  nest() %>%
  mutate(res = map(data, ~fit_lm_extract(.x, log1p(I_zone_all) ~ year_c + log1p(eff_cam_year)))) %>%
  select(-data) %>%
  unnest(res) %>%
  mutate(model = "AdjI_camyear") %>%
  ungroup()

trend_adjI_months <- syz2 %>%
  filter(!is.na(ALT_zone), !is.na(I_zone_all), I_zone_all >= 0,
         !is.na(eff_months_obs), eff_months_obs > 0) %>%
  group_by(species, ALT_zone) %>%
  nest() %>%
  mutate(res = map(data, ~fit_lm_extract(.x, log1p(I_zone_all) ~ year_c + log1p(eff_months_obs)))) %>%
  select(-data) %>%
  unnest(res) %>%
  mutate(model = "AdjI_months") %>%
  ungroup()

trend_all <- bind_rows(
  trend_absI,
  trend_rateI_camyear,
  trend_rateI_months,
  trend_adjI_camyear,
  trend_adjI_months
)

cat("\n[INFO] Trend tables built.\n")
print(head(trend_all, 12))

## =========================
## 7) Export trend tables
## =========================
write_csv(trend_all, file.path(base_path, "SpeciesYearZone_Trend_AllModels_AllSpecies_500m_bw5km_E1E5_v3_1.csv"))

## =========================
## 8) Plots
## =========================

# (A) Absolute intensity (all species)
p_all_abs <- syz2 %>%
  filter(!is.na(ALT_zone), !is.na(I_zone_all), I_zone_all > 0) %>%
  ggplot(aes(x = year, y = I_zone_all, colour = ALT_zone, group = ALT_zone)) +
  geom_line() + geom_point() +
  scale_y_log10() +
  facet_wrap(~ species, scales = "free_y") +
  theme_minimal() +
  labs(
    title  = "Absolute activity intensity (I_zone_all) by elevation zone (E1–E5)",
    y      = "I_zone_all (log10 scale)",
    x      = "Year",
    colour = "Elevation zone"
  )
print(p_all_abs)

# (B) Effort-corrected intensity (only species with reconstructed effort)
p_all_rate_months <- syz2 %>%
  filter(species %in% c("Muntjac","Sambar"),
         !is.na(ALT_zone), !is.na(I_rate_months), I_rate_months > 0) %>%
  ggplot(aes(x = year, y = I_rate_months, colour = ALT_zone, group = ALT_zone)) +
  geom_line() + geom_point() +
  scale_y_log10() +
  facet_wrap(~ species, scales = "free_y") +
  theme_minimal() +
  labs(
    title  = "Effort-corrected intensity (I_rate = I_zone_all / total observed months) by elevation zone",
    y      = "I_rate_months (log10 scale)",
    x      = "Year",
    colour = "Elevation zone"
  )
print(p_all_rate_months)

# (C) Focus plot: Muntjac & Sambar at low elevation (E1–E3)
p_ms_abs <- syz2 %>%
  filter(species %in% c("Muntjac","Sambar"),
         ALT_zone %in% c("E1","E2","E3"),
         !is.na(I_zone_all), I_zone_all > 0) %>%
  ggplot(aes(x = year, y = I_zone_all, colour = ALT_zone, group = ALT_zone)) +
  geom_line() + geom_point() +
  scale_y_log10() +
  facet_wrap(~ species, scales = "free_y") +
  theme_minimal() +
  labs(
    title  = "Muntjac & Sambar: low-elevation absolute intensity (E1–E3)",
    y      = "I_zone_all (log10 scale)",
    x      = "Year",
    colour = "Elevation zone"
  )
print(p_ms_abs)

p_ms_rate <- syz2 %>%
  filter(species %in% c("Muntjac","Sambar"),
         ALT_zone %in% c("E1","E2","E3"),
         !is.na(I_rate_months), I_rate_months > 0) %>%
  ggplot(aes(x = year, y = I_rate_months, colour = ALT_zone, group = ALT_zone)) +
  geom_line() + geom_point() +
  scale_y_log10() +
  facet_wrap(~ species, scales = "free_y") +
  theme_minimal() +
  labs(
    title  = "Muntjac & Sambar: low-elevation effort-corrected intensity (E1–E3)",
    y      = "I_rate_months (log10 scale)",
    x      = "Year",
    colour = "Elevation zone"
  )
print(p_ms_rate)

cat("\nALL DONE (v3.1).\n")
library(dplyr)
library(tidyr)

# trend_all 是你 v3.1 產生的那張表
m_comp <- trend_all %>%
  filter(species == "Muntjac",
         model %in% c("AbsI", "RateI_months", "AdjI_months")) %>%
  select(ALT_zone, model, slope, p_value, r2) %>%
  arrange(ALT_zone, model) %>%
  pivot_wider(names_from = model,
              values_from = c(slope, p_value, r2))

print(m_comp)

## ============================================================
## TOTAL effort from AllSpeciesOI2015-2024DBSCAN.xlsx
## (species-agnostic effort)
## ============================================================

## 0) Packages
pkgs <- c("readxl","dplyr","tidyr","stringr","tibble","purrr")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

## 1) Paths
base_path <- "R_2023-thesis/herbOI2015-2024"
allsp_xlsx <- file.path(base_path, "AllSpeciesOI2015-2024DBSCAN.xlsx")
stopifnot(file.exists(allsp_xlsx))

## 2) Helpers
pick_col <- function(nms, candidates){
  hit <- candidates[tolower(candidates) %in% tolower(nms)]
  if (length(hit) == 0) return(NA_character_)
  # return the real column name in nms (preserve case)
  real <- nms[tolower(nms) == tolower(hit[1])][1]
  real
}

detect_month_cols <- function(nms){
  # Accept YYYY-MM, YYYY_MM, YYYY.MM
  nms[stringr::str_detect(nms, "^\\d{4}[-_.]\\d{2}$")]
}

## 3) Read the first sheet (most common)
all_raw <- readxl::read_excel(allsp_xlsx, sheet = 1)
all_raw <- as.data.frame(all_raw)  # keep things simple
nms <- names(all_raw)

cid_col <- pick_col(nms, c("CID","cid","CameraID","camera_id"))
alt_col <- pick_col(nms, c("ALT","alt","Elevation","elev","elevation"))
sp_col  <- pick_col(nms, c("species","Species","SP","sp"))

if (is.na(cid_col) || is.na(alt_col)) {
  stop("Cannot find required columns. Need CID and ALT in AllSpecies file.\n",
       "Detected columns: ", paste(nms, collapse = ", "))
}

month_cols <- detect_month_cols(nms)
if (length(month_cols) == 0) stop("No YYYY-MM style month columns detected in AllSpecies file.")

## 4) Wide -> long
all_long <- all_raw %>%
  dplyr::mutate(
    CID = as.character(.data[[cid_col]]),
    ALT = suppressWarnings(as.numeric(.data[[alt_col]])),
    species = if (!is.na(sp_col)) as.character(.data[[sp_col]]) else NA_character_
  ) %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(month_cols),
    names_to = "ym",
    values_to = "OI_raw"
  ) %>%
  dplyr::mutate(
    ym = stringr::str_replace_all(ym, "[-_.]", "-"),
    year  = as.integer(stringr::str_sub(ym, 1, 4)),
    month = as.integer(stringr::str_sub(ym, 6, 7)),
    OI_chr = as.character(OI_raw),
    OI_chr = dplyr::na_if(OI_chr, "-"),
    OI_chr = dplyr::na_if(OI_chr, ""),
    OI_chr = dplyr::na_if(OI_chr, "NA"),
    OI     = suppressWarnings(as.numeric(OI_chr)),
    is_obs = !is.na(OI),
    ALT_zone = dplyr::case_when(
      is.na(ALT) ~ NA_character_,
      ALT < 300  ~ "E1",
      ALT < 800  ~ "E2",
      ALT < 1200 ~ "E3",
      ALT < 2000 ~ "E4",
      TRUE       ~ "E5"
    ),
    ALT_zone = factor(ALT_zone, levels = c("E1","E2","E3","E4","E5"))
  ) %>%
  dplyr::filter(!is.na(CID), !is.na(year), !is.na(month), !is.na(ALT_zone))

## 5) KEY: camera-month observed? (species-agnostic)
## If ANY species has non-NA in that CID-year-month -> obs_any = TRUE
cam_month_obs <- all_long %>%
  dplyr::group_by(CID, year, month, ALT_zone) %>%
  dplyr::summarise(
    obs_any = any(is_obs),
    .groups = "drop"
  )

## 6) Annual effort per CID-year (total months observed)
effort_cam_year <- cam_month_obs %>%
  dplyr::group_by(CID, year, ALT_zone) %>%
  dplyr::summarise(
    months_obs_total = sum(obs_any),
    .groups = "drop"
  ) %>%
  dplyr::filter(months_obs_total > 0)

## 7) Zone-year total effort
total_effort_zy <- effort_cam_year %>%
  dplyr::group_by(year, ALT_zone) %>%
  dplyr::summarise(
    tot_eff_cam_year   = dplyr::n(),                    # number of CID-year with any effort
    tot_eff_months_obs = sum(months_obs_total),         # total observed months
    tot_n_cam          = dplyr::n_distinct(CID),         # distinct cameras
    .groups = "drop"
  )

cat("\n[INFO] total_effort_zy (head):\n")
print(head(total_effort_zy, 10))

## ============================================================
## JOIN total effort back to syz2 and build total-effort rates
## (Assumes syz2 already exists from your v3.1 script)
## ============================================================
stopifnot(exists("syz2"))
stopifnot(all(c("species","year","ALT_zone","I_zone_all") %in% names(syz2)))

syz_total <- syz2 %>%
  dplyr::left_join(total_effort_zy, by = c("year","ALT_zone")) %>%
  dplyr::mutate(
    I_rate_total_months = dplyr::if_else(
      !is.na(tot_eff_months_obs) & tot_eff_months_obs > 0,
      I_zone_all / tot_eff_months_obs,
      NA_real_
    )
  )

cat("\n[INFO] % non-NA total effort in syz_total:\n")
print(syz_total %>% dplyr::summarise(pct_total_eff_nonNA = mean(!is.na(tot_eff_months_obs)) * 100))

## ============================================================
## OPTIONAL: compare Muntjac (species-effort vs total-effort)
## Requires you still have trend_rateI_months / trend_adjI_months
## from your v3.1 run in the environment
## ============================================================

fit_lm_extract <- function(dat, formula, slope_term = "year_c") {
  if (dplyr::n_distinct(dat$year_c) < 3) {
    return(tibble::tibble(
      n_year = dplyr::n_distinct(dat$year_c),
      intercept = NA_real_, slope = NA_real_, p_value = NA_real_, r2 = NA_real_
    ))
  }
  m <- stats::lm(formula, data = dat)
  s <- summary(m)
  tibble::tibble(
    n_year = dplyr::n_distinct(dat$year_c),
    intercept = unname(coef(m)[1]),
    slope = unname(coef(m)[slope_term]),
    p_value = s$coefficients[slope_term, "Pr(>|t|)"],
    r2 = s$r.squared
  )
}

min_year <- min(syz_total$year, na.rm = TRUE)
syz_total <- syz_total %>% dplyr::mutate(year_c = year - min_year)

trend_rate_total_months <- syz_total %>%
  dplyr::filter(!is.na(I_rate_total_months), I_rate_total_months >= 0) %>%
  dplyr::group_by(species, ALT_zone) %>%
  tidyr::nest() %>%
  dplyr::mutate(res = purrr::map(data, ~fit_lm_extract(.x, log1p(I_rate_total_months) ~ year_c))) %>%
  dplyr::select(-data) %>%
  tidyr::unnest(res) %>%
  dplyr::mutate(model = "RateI_total_months") %>%
  dplyr::ungroup()

trend_adj_total_months <- syz_total %>%
  dplyr::filter(!is.na(I_zone_all), I_zone_all >= 0,
                !is.na(tot_eff_months_obs), tot_eff_months_obs > 0) %>%
  dplyr::group_by(species, ALT_zone) %>%
  tidyr::nest() %>%
  dplyr::mutate(res = purrr::map(
    data, ~fit_lm_extract(.x, log1p(I_zone_all) ~ year_c + log1p(tot_eff_months_obs))
  )) %>%
  dplyr::select(-data) %>%
  tidyr::unnest(res) %>%
  dplyr::mutate(model = "AdjI_total_months") %>%
  dplyr::ungroup()

if (exists("trend_rateI_months") && exists("trend_adjI_months")) {
  m_species <- dplyr::bind_rows(trend_rateI_months, trend_adjI_months) %>%
    dplyr::filter(species == "Muntjac") %>%
    dplyr::select(ALT_zone, model, slope, p_value)

  m_total <- dplyr::bind_rows(trend_rate_total_months, trend_adj_total_months) %>%
    dplyr::filter(species == "Muntjac") %>%
    dplyr::select(ALT_zone, model, slope, p_value)

  m_comp_total <- dplyr::bind_rows(m_species, m_total) %>%
    tidyr::pivot_wider(names_from = model, values_from = c(slope, p_value)) %>%
    dplyr::arrange(ALT_zone)

  cat("\n[COMPARE] Muntjac: species-effort vs total-effort\n")
  print(m_comp_total)
} else {
  cat("\n[WARN] trend_rateI_months / trend_adjI_months not found. Only total-effort trends computed.\n")
  cat("\n[INFO] Muntjac total-effort trends:\n")
  print(dplyr::bind_rows(trend_rate_total_months, trend_adj_total_months) %>%
          dplyr::filter(species == "Muntjac") %>%
          dplyr::select(ALT_zone, model, slope, p_value, r2, n_year) %>%
          dplyr::arrange(ALT_zone, model))
}

cat("\nDONE.\n")

# =============================================================================
# 海拔分帶（E1–E5）年度趨勢 + effort（監測量）重建與校正（v3.1 + total-effort）
#
# 這段註解是寫給未來自己看的：以後打開這支 R 檔滑到最下面，就能快速想起
# 研究目的、資料來源、我做了什麼、輸出了什麼、結果要怎麼解讀。
#
# 一、這支腳本在做什麼（目的）
# 我想檢查：各物種在不同海拔帶（E1–E5）的年度活動強度 I_zone_all 是否存在長期趨勢。
# 但 I_zone_all 的變化可能只是監測量（effort）改變造成的假象，所以這裡同時做：
# 1) 未校正趨勢（AbsI）
# 2) 用 effort 做比例校正的趨勢（RateI）
# 3) 在回歸中控制 effort 的趨勢（AdjI）
# 目標是判斷：趨勢在校正後是否仍存在，避免把「相機沒運作」誤認為「動物變少」。
#
# 二、資料與關鍵欄位（你需要記得的）
# (1) 主表（物種×年份×海拔帶彙總）
# 檔案：SpeciesYearZone_AltZones_AllSpecies_500m_bw5km.csv
# 重要欄位：
# - species：物種
# - year：年份
# - I_zone_all：該物種在該年份、該海拔帶的活動強度彙總指標
# - ALT_zone（或同義欄位）：海拔分帶標籤（後面會統一成 E1–E5）
#
# (2) 原始月資料（只有在主表沒有 effort 欄位時，用來重建 effort）
# 檔案：SambarOI2015-2024DBSCAN.csv、MuntjacOI2015-2024DBSCAN.csv
# 形式：CID（相機）× YYYY-MM（月欄位）的 wide 表；OI=NA 代表該月沒有有效資料/缺失。
#
# (3) 全物種月資料（用來做 total-effort，讓大多數物種都有 effort）
# 檔案：AllSpeciesOI2015-2024DBSCAN.xlsx
# 邏輯：只要任一物種在某 CID-year-month 出現非 NA，就視為該相機該月有運作（obs_any=TRUE）。
#
# 三、海拔分帶 E1–E5 的定義（統一用這套）
# - E1：< 300 m
# - E2：300–800 m
# - E3：800–1200 m
# - E4：1200–2000 m
# - E5：≥ 2000 m
# 主表讀入後，E1–E5 各 32 筆，表示主表在分帶上筆數是平衡的（至少表格層級如此）。
#
# 四、effort（監測量）在這裡的定義
# effort 不是「有沒有拍到動物」，而是「相機有沒有在運作、有沒有有效資料」。
# 在月資料中：
# - is_obs = 該月 OI 不是 NA（表示該月有資料/相機有運作）
# - is_pos = 該月 OI > 0（表示該月有正值事件）
# effort 主要用 is_obs 來計算。
#
# 五、effort 的兩種版本（為什麼要兩套）
# (A) species-effort（物種別 effort：只對 Sambar/Muntjac）
# - wide 月表 -> long（CID, year, month）
# - 先在 CID-year 層級算 months_obs（有效月份數）、annual_sum（年度總量）
# - 再彙總到 zone-year：eff_cam_year、eff_months_obs、n_cam
# 本次重建後合併回主表的覆蓋率約 56.9%（因為只涵蓋兩個物種）。
#
# (B) total-effort（全物種合併 effort：用 AllSpeciesOI xlsx）
# - 只要任何物種在某 CID-year-month 有非 NA，就當作相機那個月有運作（obs_any）
# - 先算每個 CID-year 的 months_obs_total
# - 再彙總到 zone-year：tot_eff_cam_year、tot_eff_months_obs、tot_n_cam
# 本次合併回主表的覆蓋率約 92.5%（大多數物種都可用）。
#
# 六、建立的趨勢指標與模型（核心做法）
# (1) AbsI（未校正）
# - 用 I_zone_all 直接看趨勢：log1p(I_zone_all) ~ year_c
#
# (2) RateI（比例校正）
# - I_rate_months = I_zone_all / eff_months_obs（主要用這個）
# - 趨勢：log1p(I_rate_months) ~ year_c
#
# (3) AdjI（回歸控制 effort）
# - log1p(I_zone_all) ~ year_c + log1p(effort)
# effort 可用 eff_months_obs（物種別）或 tot_eff_months_obs（全物種 total）
#
# 其他設定：
# - year_c = year - min(year)：年份中心化，讓截距更好讀
# - 使用 log1p：處理右偏與跨量級資料，也允許 0 值存在
# - 每個「物種×海拔帶」各跑一個 lm；若年份少於 3 年則不估（回 NA）
# 輸出每個模型：n_year、slope、p_value、r2。
#
# 七、主要輸出
# (1) 趨勢總表（最重要）
# 檔案：SpeciesYearZone_Trend_AllModels_AllSpecies_500m_bw5km_E1E5_v3_1.csv
# 內容：各物種×海拔帶×模型版本（AbsI、RateI、AdjI…）的 slope、p_value、r2、n_year。
#
# (2) 圖形（用來快速檢查趨勢形狀）
# - 全物種 AbsI：I_zone_all 年序列（依 ALT_zone 著色，log10 y 軸，facet by species）
# - Sambar/Muntjac 的 RateI（I_rate_months）年序列
# - 低海拔 E1–E3 放大比較（AbsI vs RateI）
#
# 八、這次比對的重點（以 Muntjac 為例）
# 我比較「物種別 effort」與「全物種 total-effort」在 Muntjac 的趨勢是否一致。
# 本次輸出顯示兩套 effort 下的 slope 幾乎相同（例如 E1 的 RateI 與 AdjI 斜率一致），
# 表示 total-effort 作為 effort 代理在這份資料結構下是可用的近似，不會把趨勢方向弄反。
#
# 九、讀 slope 與解讀趨勢時的直覺規則
# - slope > 0：隨年份上升；slope < 0：隨年份下降（都在 log1p 尺度）
# - 如果 AbsI 顯著，但 RateI/AdjI 不顯著：常見情況是 effort 變動造成表面趨勢
# - 如果校正後（RateI 或 AdjI）仍顯著：比較支持強度真的在變
# - n_year 很小（3–4 年）時，r2 可能很高但不代表穩健，要保守看待
#
# 十、限制（保持理性）
# - E1–E5 是海拔硬切的分層，方便比較，但不等同植群帶或氣候帶
# - total-effort 代表「相機整體運作」的 proxy，不是某物種專屬偵測努力量
# - 這裡是逐分組 lm 的線性趨勢檢查，尚未處理自相關、空間相關與階層結構
# =============================================================================

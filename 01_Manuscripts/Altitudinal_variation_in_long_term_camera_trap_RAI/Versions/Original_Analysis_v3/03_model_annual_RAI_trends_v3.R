# ============================================================
# 03_model_annual_RAI_trends_v3.R
#
# Purpose:
# Run main and robustness models for annual RAI trends.
#
# Inputs:
# - animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3.csv
# - animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m6_v3.csv
# - animal_RAI_2015_2024_annual_station_year_main5_totalEffort_m9_v3.csv
#
# Main model:
#   log(annual_RAI + 1) ~ year_c * Zone + (1 | CID)
#
# Robustness:
#   1) Species effort, n_obs >= 6
#   2) Total effort, n_obs >= 9
#   3) Mean monthly RAI as alternative annual summary
#   4) Equal-count elevation quintiles
#
# Outputs:
# - interaction tests
# - zone-specific slopes
# - robustness slope comparison
# - figure-ready data tables
# ============================================================

rm(list = ls())

# ============================================================
# 0) Packages
# ============================================================

pkgs <- c(
  "readr", "dplyr", "tidyr", "stringr", "forcats", "purrr",
  "lme4", "lmerTest", "emmeans", "broom.mixed", "tibble"
)

to_install <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(to_install) > 0) install.packages(to_install)

invisible(lapply(pkgs, library, character.only = TRUE))

# Avoid emmeans df-limit surprises for this dataset size
emmeans::emm_options(
  lmerTest.limit = 10000,
  pbkrtest.limit = 10000
)

# ============================================================
# 1) Paths
# ============================================================

base_dir <- "G:/My Drive/R/R_2023-thesis/herbOI2015-2024"

v3_dir <- file.path(base_dir, "animal_RAI_v3_from_raw_xlsx")
annual_dir <- file.path(v3_dir, "annual_station_year_outputs_v3")

main_path <- file.path(
  annual_dir,
  "animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3.csv"
)

m6_path <- file.path(
  annual_dir,
  "animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m6_v3.csv"
)

total_path <- file.path(
  annual_dir,
  "animal_RAI_2015_2024_annual_station_year_main5_totalEffort_m9_v3.csv"
)

out_dir <- file.path(v3_dir, "model_outputs_v3")
tab_dir <- file.path(out_dir, "tables")
figdata_dir <- file.path(out_dir, "figure_ready_data")
model_dir <- file.path(out_dir, "model_objects")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdata_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 2) Global settings
# ============================================================

species_levels <- c("Sambar", "Muntjac", "Serow", "Macaque", "WildBoar")
zone_levels <- c("E1", "E2", "E3", "E4", "E5")
quintile_levels <- paste0("Q", 1:5)

species_labels <- c(
  Sambar = "Sambar",
  Muntjac = "Muntjac",
  Serow = "Serow",
  Macaque = "Macaque",
  WildBoar = "Wild boar"
)

zone_labels <- c(
  E1 = "E1 <300 m",
  E2 = "E2 300–800 m",
  E3 = "E3 800–1200 m",
  E4 = "E4 1200–2000 m",
  E5 = "E5 ≥2000 m"
)

# ============================================================
# 3) Read annual station-year data
# ============================================================

read_annual <- function(path, setting_name) {
  
  if (!file.exists(path)) {
    stop("Input file not found: ", path)
  }
  
  readr::read_csv(path, show_col_types = FALSE) %>%
    mutate(
      analysis_setting = setting_name,
      
      species = as.character(species),
      species = factor(species, levels = species_levels),
      
      CID = as.character(CID),
      year = as.integer(year),
      
      annual_RAI = suppressWarnings(as.numeric(annual_RAI)),
      mean_monthly_RAI = suppressWarnings(as.numeric(mean_monthly_RAI)),
      
      Zone = as.character(Zone),
      Zone = factor(Zone, levels = zone_levels),
      
      alt_quintile = as.character(alt_quintile),
      alt_quintile = factor(alt_quintile, levels = quintile_levels),
      
      alt = suppressWarnings(as.numeric(alt)),
      months_obs = suppressWarnings(as.numeric(months_obs)),
      H_total = suppressWarnings(as.numeric(H_total)),
      
      X = suppressWarnings(as.numeric(X)),
      Y = suppressWarnings(as.numeric(Y))
    ) %>%
    filter(species %in% species_levels)
}

dat_main <- read_annual(main_path, "main_speciesEffort_m9")
dat_m6 <- read_annual(m6_path, "robust_speciesEffort_m6")
dat_total <- read_annual(total_path, "robust_totalEffort_m9")

# ============================================================
# 4) Descriptive summaries for Results and figures
# ============================================================

main_sample_summary <- dat_main %>%
  group_by(species) %>%
  summarise(
    n_station_year = n(),
    n_CID = n_distinct(CID),
    n_year = n_distinct(year),
    year_min = min(year, na.rm = TRUE),
    year_max = max(year, na.rm = TRUE),
    mean_months_obs = mean(months_obs, na.rm = TRUE),
    mean_H_total = mean(H_total, na.rm = TRUE),
    mean_annual_RAI = mean(annual_RAI, na.rm = TRUE),
    median_annual_RAI = median(annual_RAI, na.rm = TRUE),
    max_annual_RAI = max(annual_RAI, na.rm = TRUE),
    .groups = "drop"
  )

main_zone_summary <- dat_main %>%
  group_by(species, Zone) %>%
  summarise(
    n_station_year = n(),
    n_CID = n_distinct(CID),
    n_year = n_distinct(year),
    year_min = min(year, na.rm = TRUE),
    year_max = max(year, na.rm = TRUE),
    mean_annual_RAI = mean(annual_RAI, na.rm = TRUE),
    median_annual_RAI = median(annual_RAI, na.rm = TRUE),
    max_annual_RAI = max(annual_RAI, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    species_label = species_labels[as.character(species)],
    zone_label = zone_labels[as.character(Zone)]
  )

zone_year_summary <- dat_main %>%
  group_by(species, Zone, year) %>%
  summarise(
    n_station = n_distinct(CID),
    n_station_year = n(),
    mean_annual_RAI = mean(annual_RAI, na.rm = TRUE),
    median_annual_RAI = median(annual_RAI, na.rm = TRUE),
    se_annual_RAI = sd(annual_RAI, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(
    species_label = species_labels[as.character(species)],
    zone_label = zone_labels[as.character(Zone)]
  )

readr::write_csv(
  main_sample_summary,
  file.path(tab_dir, "01_main_sample_summary_by_species_v3.csv")
)

readr::write_csv(
  main_zone_summary,
  file.path(tab_dir, "02_main_zone_summary_by_species_v3.csv")
)

readr::write_csv(
  zone_year_summary,
  file.path(figdata_dir, "Fig2_zone_year_mean_annual_RAI_v3.csv")
)

# ============================================================
# 5) Empty-output helpers
# ============================================================

empty_interaction_row <- function(analysis_setting,
                                  species_name,
                                  response_col,
                                  group_col,
                                  dat = NULL,
                                  reason = NA_character_) {
  
  tibble(
    analysis_setting = analysis_setting,
    species = as.character(species_name),
    response_col = response_col,
    group_col = group_col,
    n_obs = if (!is.null(dat)) nrow(dat) else NA_integer_,
    n_CID = if (!is.null(dat) && "CID" %in% names(dat)) n_distinct(dat$CID) else NA_integer_,
    n_group = if (!is.null(dat) && "group" %in% names(dat)) n_distinct(dat$group) else NA_integer_,
    n_year = if (!is.null(dat) && "year" %in% names(dat)) n_distinct(dat$year) else NA_integer_,
    year_min = if (!is.null(dat) && nrow(dat) > 0 && "year" %in% names(dat)) min(dat$year, na.rm = TRUE) else NA_real_,
    year_max = if (!is.null(dat) && nrow(dat) > 0 && "year" %in% names(dat)) max(dat$year, na.rm = TRUE) else NA_real_,
    F_value = NA_real_,
    df_num = NA_real_,
    df_den = NA_real_,
    p_value = NA_real_,
    LRT_Chisq = NA_real_,
    LRT_df = NA_real_,
    LRT_p_value = NA_real_,
    model_singular = NA,
    model_note = reason
  )
}

empty_slope_table <- function() {
  
  tibble(
    analysis_setting = character(),
    species = character(),
    response_col = character(),
    group_col = character(),
    group = character(),
    n_obs = integer(),
    n_CID = integer(),
    n_year = integer(),
    year_min = numeric(),
    year_max = numeric(),
    slope_log_RAI_per_year = numeric(),
    slope_SE = numeric(),
    slope_df = numeric(),
    slope_ci_low = numeric(),
    slope_ci_high = numeric(),
    slope_p_value = numeric(),
    annual_RAI_plus1_change_pct = numeric(),
    ci_low_change_pct = numeric(),
    ci_high_change_pct = numeric(),
    model_singular = logical(),
    model_note = character()
  )
}

# ============================================================
# 6) Model helper functions
# ============================================================

prepare_model_data <- function(dat,
                               response_col = "annual_RAI",
                               group_col = "Zone") {
  
  if (!response_col %in% names(dat)) {
    stop("Response column not found: ", response_col)
  }
  
  if (!group_col %in% names(dat)) {
    stop("Group column not found: ", group_col)
  }
  
  dat %>%
    mutate(
      response_raw = suppressWarnings(as.numeric(.data[[response_col]])),
      group = as.factor(.data[[group_col]]),
      year_c = year - min(year, na.rm = TRUE),
      y = log1p(response_raw)
    ) %>%
    filter(
      !is.na(y),
      !is.na(year_c),
      !is.na(group),
      !is.na(CID),
      is.finite(y),
      is.finite(year_c)
    ) %>%
    mutate(
      group = droplevels(group),
      CID = factor(CID)
    )
}

extract_interaction_test <- function(m_add,
                                     m_int,
                                     dat_model,
                                     analysis_setting,
                                     species_name,
                                     response_col,
                                     group_col) {
  
  # Type III F test from lmerTest
  an3 <- tryCatch(
    as.data.frame(anova(m_int, type = 3)),
    error = function(e) {
      warning(
        "Type III anova failed for species = ", species_name,
        "; setting = ", analysis_setting,
        "; error: ", conditionMessage(e)
      )
      NULL
    }
  )
  
  out <- empty_interaction_row(
    analysis_setting = analysis_setting,
    species_name = species_name,
    response_col = response_col,
    group_col = group_col,
    dat = dat_model,
    reason = NA_character_
  )
  
  if (!is.null(an3)) {
    
    rn <- rownames(an3)
    interaction_term <- rn[stringr::str_detect(rn, "year_c:group|group:year_c")]
    
    if (length(interaction_term) > 0) {
      
      tmp <- an3[interaction_term[1], , drop = FALSE]
      
      out <- out %>%
        mutate(
          F_value = if ("F value" %in% names(tmp)) tmp$`F value` else NA_real_,
          df_num = if ("NumDF" %in% names(tmp)) tmp$NumDF else NA_real_,
          df_den = if ("DenDF" %in% names(tmp)) tmp$DenDF else NA_real_,
          p_value = if ("Pr(>F)" %in% names(tmp)) tmp$`Pr(>F)` else NA_real_,
          model_note = NA_character_
        )
      
    } else {
      out <- out %>%
        mutate(model_note = "Interaction term not found in Type III anova table")
    }
  }
  
  # Likelihood-ratio comparison as secondary check
  lrt <- tryCatch(
    as.data.frame(anova(m_add, m_int, refit = FALSE)),
    error = function(e) {
      warning(
        "LRT failed for species = ", species_name,
        "; setting = ", analysis_setting,
        "; error: ", conditionMessage(e)
      )
      NULL
    }
  )
  
  if (!is.null(lrt) && nrow(lrt) >= 2) {
    out <- out %>%
      mutate(
        LRT_Chisq = if ("Chisq" %in% names(lrt)) lrt$Chisq[2] else NA_real_,
        LRT_df = if ("Chi Df" %in% names(lrt)) lrt$`Chi Df`[2] else NA_real_,
        LRT_p_value = if ("Pr(>Chisq)" %in% names(lrt)) lrt$`Pr(>Chisq)`[2] else NA_real_
      )
  }
  
  out %>%
    mutate(
      model_singular = isSingular(m_int, tol = 1e-4)
    )
}

extract_group_slopes <- function(m_int,
                                 dat_model,
                                 analysis_setting,
                                 species_name,
                                 response_col,
                                 group_col) {
  
  slope_tbl <- tryCatch({
    
    tr <- emmeans::emtrends(
      m_int,
      specs = "group",
      var = "year_c"
    )
    
    tr_df <- summary(
      tr,
      infer = c(TRUE, TRUE),
      level = 0.95
    ) %>%
      as.data.frame() %>%
      as_tibble()
    
    required_cols <- c(
      "group", "year_c.trend", "SE", "df",
      "lower.CL", "upper.CL", "p.value"
    )
    
    missing_cols <- setdiff(required_cols, names(tr_df))
    
    if (length(missing_cols) > 0) {
      warning(
        "Missing columns in emtrends output for species = ",
        species_name,
        "; setting = ",
        analysis_setting,
        "; missing: ",
        paste(missing_cols, collapse = ", ")
      )
      
      return(empty_slope_table())
    }
    
    tr_df %>%
      rename(
        slope_log_RAI_per_year = year_c.trend,
        slope_SE = SE,
        slope_df = df,
        slope_ci_low = lower.CL,
        slope_ci_high = upper.CL,
        slope_p_value = p.value
      ) %>%
      mutate(
        analysis_setting = analysis_setting,
        species = as.character(species_name),
        response_col = response_col,
        group_col = group_col,
        group = as.character(group),
        n_obs = nrow(dat_model),
        n_CID = n_distinct(dat_model$CID),
        n_year = n_distinct(dat_model$year),
        year_min = min(dat_model$year, na.rm = TRUE),
        year_max = max(dat_model$year, na.rm = TRUE),
        annual_RAI_plus1_change_pct = (exp(slope_log_RAI_per_year) - 1) * 100,
        ci_low_change_pct = (exp(slope_ci_low) - 1) * 100,
        ci_high_change_pct = (exp(slope_ci_high) - 1) * 100,
        model_singular = isSingular(m_int, tol = 1e-4),
        model_note = NA_character_
      ) %>%
      select(
        analysis_setting, species, response_col, group_col, group,
        n_obs, n_CID, n_year, year_min, year_max,
        slope_log_RAI_per_year, slope_SE, slope_df,
        slope_ci_low, slope_ci_high, slope_p_value,
        annual_RAI_plus1_change_pct,
        ci_low_change_pct, ci_high_change_pct,
        model_singular, model_note
      )
    
  }, error = function(e) {
    
    warning(
      "emtrends failed for species = ",
      species_name,
      "; setting = ",
      analysis_setting,
      "; error: ",
      conditionMessage(e)
    )
    
    empty_slope_table()
  })
  
  slope_tbl
}

fit_one_species_model <- function(dat,
                                  species_name,
                                  response_col = "annual_RAI",
                                  group_col = "Zone",
                                  analysis_setting = "main",
                                  save_model = FALSE) {
  
  d <- dat %>%
    filter(as.character(species) == as.character(species_name)) %>%
    prepare_model_data(
      response_col = response_col,
      group_col = group_col
    )
  
  if (
    nrow(d) < 20 ||
    n_distinct(d$group) < 2 ||
    n_distinct(d$year) < 3 ||
    n_distinct(d$CID) < 5
  ) {
    
    note <- paste0(
      "Insufficient data: nrow=", nrow(d),
      "; n_group=", n_distinct(d$group),
      "; n_year=", n_distinct(d$year),
      "; n_CID=", n_distinct(d$CID)
    )
    
    warning(
      "Skipping model for species = ", species_name,
      "; setting = ", analysis_setting,
      "; ", note
    )
    
    return(list(
      interaction = empty_interaction_row(
        analysis_setting = analysis_setting,
        species_name = species_name,
        response_col = response_col,
        group_col = group_col,
        dat = d,
        reason = note
      ),
      slopes = empty_slope_table()
    ))
  }
  
  ctrl <- lmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e5)
  )
  
  form_add <- as.formula("y ~ year_c + group + (1 | CID)")
  form_int <- as.formula("y ~ year_c * group + (1 | CID)")
  
  m_add <- tryCatch(
    lmer(form_add, data = d, REML = FALSE, control = ctrl),
    error = function(e) {
      warning(
        "Additive model failed for species = ", species_name,
        "; setting = ", analysis_setting,
        "; error: ", conditionMessage(e)
      )
      NULL
    }
  )
  
  m_int <- tryCatch(
    lmer(form_int, data = d, REML = FALSE, control = ctrl),
    error = function(e) {
      warning(
        "Interaction model failed for species = ", species_name,
        "; setting = ", analysis_setting,
        "; error: ", conditionMessage(e)
      )
      NULL
    }
  )
  
  if (is.null(m_add) || is.null(m_int)) {
    
    return(list(
      interaction = empty_interaction_row(
        analysis_setting = analysis_setting,
        species_name = species_name,
        response_col = response_col,
        group_col = group_col,
        dat = d,
        reason = "Model fitting failed"
      ),
      slopes = empty_slope_table()
    ))
  }
  
  interaction_row <- extract_interaction_test(
    m_add = m_add,
    m_int = m_int,
    dat_model = d,
    analysis_setting = analysis_setting,
    species_name = species_name,
    response_col = response_col,
    group_col = group_col
  )
  
  slope_tbl <- extract_group_slopes(
    m_int = m_int,
    dat_model = d,
    analysis_setting = analysis_setting,
    species_name = species_name,
    response_col = response_col,
    group_col = group_col
  )
  
  if (save_model) {
    
    safe_species <- str_replace_all(as.character(species_name), "[^A-Za-z0-9]+", "_")
    safe_setting <- str_replace_all(analysis_setting, "[^A-Za-z0-9]+", "_")
    
    saveRDS(
      m_int,
      file.path(model_dir, paste0("model_", safe_setting, "_", safe_species, ".rds"))
    )
  }
  
  list(
    interaction = interaction_row,
    slopes = slope_tbl
  )
}

run_model_set <- function(dat,
                          response_col,
                          group_col,
                          analysis_setting,
                          save_model = FALSE) {
  
  message("\n[Running model set] ", analysis_setting)
  message("  response_col = ", response_col)
  message("  group_col    = ", group_col)
  
  out <- purrr::map(
    species_levels,
    ~ fit_one_species_model(
      dat = dat,
      species_name = .x,
      response_col = response_col,
      group_col = group_col,
      analysis_setting = analysis_setting,
      save_model = save_model
    )
  )
  
  list(
    interaction = purrr::map_dfr(out, "interaction"),
    slopes = purrr::map_dfr(out, "slopes")
  )
}

# ============================================================
# 7) Main model
# ============================================================

main_models <- run_model_set(
  dat = dat_main,
  response_col = "annual_RAI",
  group_col = "Zone",
  analysis_setting = "main_speciesEffort_m9_annualRAI_zone",
  save_model = TRUE
)

main_interaction_tests <- main_models$interaction %>%
  mutate(
    p_label = case_when(
      is.na(p_value) ~ NA_character_,
      p_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.4f", p_value)
    ),
    LRT_p_label = case_when(
      is.na(LRT_p_value) ~ NA_character_,
      LRT_p_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.4f", LRT_p_value)
    )
  )

main_zone_slopes <- main_models$slopes %>%
  mutate(
    Zone = factor(group, levels = zone_levels),
    zone_label = zone_labels[as.character(Zone)],
    species_label = species_labels[as.character(species)],
    group_label = zone_label
  )

readr::write_csv(
  main_interaction_tests,
  file.path(tab_dir, "03_main_interaction_tests_annual_RAI_zone_v3.csv")
)

readr::write_csv(
  main_zone_slopes,
  file.path(tab_dir, "04_main_zone_specific_slopes_annual_RAI_v3.csv")
)

readr::write_csv(
  main_zone_slopes,
  file.path(figdata_dir, "Fig3_main_zone_specific_slopes_annual_RAI_v3.csv")
)

# ============================================================
# 8) Robustness models
# ============================================================

robust_m6 <- run_model_set(
  dat = dat_m6,
  response_col = "annual_RAI",
  group_col = "Zone",
  analysis_setting = "robust_speciesEffort_m6_annualRAI_zone",
  save_model = FALSE
)

robust_total <- run_model_set(
  dat = dat_total,
  response_col = "annual_RAI",
  group_col = "Zone",
  analysis_setting = "robust_totalEffort_m9_annualRAI_zone",
  save_model = FALSE
)

robust_mean_monthly <- run_model_set(
  dat = dat_main,
  response_col = "mean_monthly_RAI",
  group_col = "Zone",
  analysis_setting = "robust_speciesEffort_m9_meanMonthlyRAI_zone",
  save_model = FALSE
)

robust_quintile <- run_model_set(
  dat = dat_main,
  response_col = "annual_RAI",
  group_col = "alt_quintile",
  analysis_setting = "robust_speciesEffort_m9_annualRAI_altQuintile",
  save_model = FALSE
)

robust_interaction_tests <- bind_rows(
  robust_m6$interaction,
  robust_total$interaction,
  robust_mean_monthly$interaction,
  robust_quintile$interaction
) %>%
  mutate(
    p_label = case_when(
      is.na(p_value) ~ NA_character_,
      p_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.4f", p_value)
    ),
    LRT_p_label = case_when(
      is.na(LRT_p_value) ~ NA_character_,
      LRT_p_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.4f", LRT_p_value)
    )
  )

robust_slopes <- bind_rows(
  robust_m6$slopes,
  robust_total$slopes,
  robust_mean_monthly$slopes,
  robust_quintile$slopes
) %>%
  mutate(
    species_label = species_labels[as.character(species)],
    group_label = case_when(
      group_col == "Zone" ~ zone_labels[as.character(group)],
      group_col == "alt_quintile" ~ as.character(group),
      TRUE ~ as.character(group)
    )
  )

all_interaction_tests <- bind_rows(
  main_interaction_tests,
  robust_interaction_tests
)

all_slopes <- bind_rows(
  main_zone_slopes,
  robust_slopes
)

readr::write_csv(
  robust_interaction_tests,
  file.path(tab_dir, "05_robustness_interaction_tests_v3.csv")
)

readr::write_csv(
  robust_slopes,
  file.path(tab_dir, "06_robustness_zone_or_quintile_slopes_v3.csv")
)

readr::write_csv(
  all_interaction_tests,
  file.path(tab_dir, "07_all_interaction_tests_v3.csv")
)

readr::write_csv(
  all_slopes,
  file.path(tab_dir, "08_all_zone_or_quintile_slopes_v3.csv")
)

readr::write_csv(
  all_slopes,
  file.path(figdata_dir, "Fig4_robustness_slope_comparison_v3.csv")
)

# ============================================================
# 9) Compact manuscript-style tables
# ============================================================

table_interaction_main <- main_interaction_tests %>%
  transmute(
    species,
    n_obs,
    n_CID,
    n_group,
    n_year,
    year_range = paste0(year_min, "–", year_max),
    F_value,
    df_num,
    df_den,
    p_value,
    p_label,
    LRT_Chisq,
    LRT_df,
    LRT_p_value,
    LRT_p_label,
    model_singular,
    model_note
  )

table_slopes_main <- main_zone_slopes %>%
  transmute(
    species,
    Zone,
    zone_label,
    n_obs,
    n_CID,
    n_year,
    year_range = paste0(year_min, "–", year_max),
    slope_log_RAI_per_year,
    slope_SE,
    slope_df,
    slope_ci_low,
    slope_ci_high,
    slope_p_value,
    annual_RAI_plus1_change_pct,
    ci_low_change_pct,
    ci_high_change_pct,
    model_singular,
    model_note
  )

table_robustness_compact <- all_slopes %>%
  transmute(
    analysis_setting,
    species,
    response_col,
    group_col,
    group,
    group_label,
    n_obs,
    n_CID,
    n_year,
    year_range = paste0(year_min, "–", year_max),
    slope_log_RAI_per_year,
    slope_ci_low,
    slope_ci_high,
    slope_p_value,
    annual_RAI_plus1_change_pct,
    ci_low_change_pct,
    ci_high_change_pct,
    model_singular,
    model_note
  )

readr::write_csv(
  table_interaction_main,
  file.path(tab_dir, "Table_interaction_main_for_manuscript_v3.csv")
)

readr::write_csv(
  table_slopes_main,
  file.path(tab_dir, "Table_zone_slopes_main_for_manuscript_v3.csv")
)

readr::write_csv(
  table_robustness_compact,
  file.path(tab_dir, "Table_robustness_slopes_compact_v3.csv")
)

# ============================================================
# 10) Extra QC tables
# ============================================================

model_data_summary <- bind_rows(
  dat_main %>% mutate(source_dataset = "main_speciesEffort_m9"),
  dat_m6 %>% mutate(source_dataset = "robust_speciesEffort_m6"),
  dat_total %>% mutate(source_dataset = "robust_totalEffort_m9")
) %>%
  group_by(source_dataset, species) %>%
  summarise(
    n_station_year = n(),
    n_CID = n_distinct(CID),
    n_year = n_distinct(year),
    year_min = min(year, na.rm = TRUE),
    year_max = max(year, na.rm = TRUE),
    mean_months_obs = mean(months_obs, na.rm = TRUE),
    mean_H_total = mean(H_total, na.rm = TRUE),
    mean_annual_RAI = mean(annual_RAI, na.rm = TRUE),
    max_annual_RAI = max(annual_RAI, na.rm = TRUE),
    .groups = "drop"
  )

model_warning_summary <- all_interaction_tests %>%
  select(
    analysis_setting, species, response_col, group_col,
    model_singular, model_note
  ) %>%
  arrange(analysis_setting, species)

readr::write_csv(
  model_data_summary,
  file.path(tab_dir, "QC_model_data_summary_v3.csv")
)

readr::write_csv(
  model_warning_summary,
  file.path(tab_dir, "QC_model_warning_summary_v3.csv")
)

# ============================================================
# 11) Console summary
# ============================================================

message("\nDone: model analyses completed.")
message("Output folder: ", out_dir)

message("\nMain interaction tests:")
print(table_interaction_main)

message("\nMain zone-specific slopes:")
print(table_slopes_main)

message("\nRobustness interaction tests:")
print(robust_interaction_tests)

message("\nModel warning summary:")
print(model_warning_summary)

message("\nFiles for the next figure script:")
message("- ", file.path(figdata_dir, "Fig2_zone_year_mean_annual_RAI_v3.csv"))
message("- ", file.path(figdata_dir, "Fig3_main_zone_specific_slopes_annual_RAI_v3.csv"))
message("- ", file.path(figdata_dir, "Fig4_robustness_slope_comparison_v3.csv"))

# ============================================================
# End of script
# ============================================================

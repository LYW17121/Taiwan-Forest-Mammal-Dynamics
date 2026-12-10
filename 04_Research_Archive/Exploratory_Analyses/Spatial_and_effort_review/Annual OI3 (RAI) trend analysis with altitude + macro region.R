# ============================================================
# Annual OI3 (RAI) trend analysis with altitude + macro region
# - Robust pipeline (NO Browse[1]>)
# - Handles duplicated monthly columns like "2023-01...98"
# - Builds annual CID-year metrics from monthly OI
# - Fits LMM models: m0/m1/m2/m2_eff
# - Exports: model tables, key fixed effects, plots, logs
# ============================================================

# ----------------------------
# 0) Anti-Browse safety
# ----------------------------
# If you ever used options(error=browser), this forces it OFF.
options(error = NULL)
# Optional: print warnings as they occur (not required)
# options(warn = 1)

# ----------------------------
# 1) Packages
# ----------------------------
pkgs <- c(
  "readr","dplyr","tidyr","stringr","ggplot2","scales",
  "lme4","lmerTest","broom.mixed","performance","forcats","tibble"
)
to_install <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if(length(to_install) > 0) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

# ----------------------------
# 2) Paths
# ----------------------------
path_munt <- "R_2023-thesis/herbOI2015-2024/DS_cluster_SM/MuntjacOI2015-2024DBSCANV1.csv"
path_samb <- "R_2023-thesis/herbOI2015-2024/DS_cluster_SM/SambarOI2015-2024DBSCANV1.csv"

out_root  <- "R_2023-thesis/herbOI2015-2024/DS_cluster_SM/OI3_ALT_MACRO_LMM_v2"
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# 3) Helper: safe stop without Browse
# ----------------------------
stop_safely <- function(msg, log_file = NULL){
  message("ERROR: ", msg)
  if(!is.null(log_file)){
    cat(paste0("[", Sys.time(), "] ", msg, "\n"), file = log_file, append = TRUE)
  }
  stop(msg, call. = FALSE)
}

# ----------------------------
# 4) Helper: collapse duplicated month columns
# ----------------------------
# Input columns may include:
#   "YYYY-MM" or "YYYY-MM...98" (readr auto-renames duplicates)
# Output: keep id cols, and one clean "YYYY-MM" per month
collapse_month_columns <- function(df, log_file = NULL){
  
  nm <- names(df)
  
  is_month <- stringr::str_detect(nm, "^\\d{4}-\\d{2}(\\.\\.\\.[0-9]+)?$")
  month_cols <- nm[is_month]
  id_cols <- nm[!is_month]
  
  if(length(month_cols) == 0){
    stop_safely("No monthly columns like 'YYYY-MM' found. Check input file.", log_file)
  }
  
  base <- sub("\\.\\.\\.[0-9]+$", "", month_cols)
  base_uniq <- sort(unique(base))  # keep chronological order
  
  month_df_list <- lapply(base_uniq, function(b){
    cols_b <- month_cols[base == b]
    
    # pull vectors from df and force numeric
    vecs <- lapply(cols_b, function(cc){
      suppressWarnings(as.numeric(df[[cc]]))
    })
    
    # coalesce duplicates left-to-right
    v <- Reduce(dplyr::coalesce, vecs)
    
    tibble::tibble(!!b := v)
  })
  
  month_df <- dplyr::bind_cols(month_df_list)
  df_out <- dplyr::bind_cols(df %>% dplyr::select(all_of(id_cols)), month_df)
  
  return(df_out)
}

# ----------------------------
# 5) Helper: monthly -> annual CID-year table
# ----------------------------
# metric = "mean" or "sum"
monthly_to_annual <- function(df_wide, species_name,
                              metric = c("mean","sum"),
                              eps = 1e-6,
                              log_file = NULL){
  
  metric <- match.arg(metric)
  
  req <- c("CID","ALT","DS_cluster_regional")
  if(!all(req %in% names(df_wide))){
    stop_safely(
      paste0("Missing required columns: need {", paste(req, collapse=", "), "}"),
      log_file
    )
  }
  
  # find monthly cols
  month_cols <- names(df_wide)[stringr::str_detect(names(df_wide), "^\\d{4}-\\d{2}$")]
  if(length(month_cols) == 0){
    stop_safely("After collapsing, still no clean 'YYYY-MM' monthly columns found.", log_file)
  }
  
  df_wide2 <- df_wide %>%
    mutate(
      cid = as.character(CID),
      altitude = suppressWarnings(as.numeric(ALT)),
      region19 = as.character(DS_cluster_regional),
      macro_region = substr(region19, 1, 1),
      macro_region = factor(macro_region, levels = c("N","C","S","E"))
    )
  
  long <- df_wide2 %>%
    pivot_longer(
      cols = all_of(month_cols),
      names_to = "ym",
      values_to = "oi"
    ) %>%
    mutate(
      oi = suppressWarnings(as.numeric(oi)),
      yr = as.integer(substr(ym, 1, 4)),
      mo = as.integer(substr(ym, 6, 7))
    )
  
  annual <- long %>%
    group_by(cid, yr, macro_region, region19, altitude) %>%
    summarise(
      months_obs = sum(!is.na(oi)),
      annual_sum = sum(oi, na.rm = TRUE),
      annual_mean = ifelse(months_obs > 0, annual_sum / months_obs, NA_real_),
      .groups = "drop"
    ) %>%
    filter(months_obs > 0) %>%
    mutate(
      species = species_name,
      annual_value = ifelse(metric == "sum", annual_sum, annual_mean),
      y = log(annual_value + eps)
    )
  
  return(annual)
}

# ----------------------------
# 6) Helper: model + export
# ----------------------------
run_models_and_exports <- function(annual, out_dir, species_name,
                                   metric_label = "mean",
                                   eps = 1e-6,
                                   min_years = 3){
  
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  log_file <- file.path(out_dir, paste0(species_name, "_", metric_label, "_RUN.log"))
  err_file <- file.path(out_dir, paste0(species_name, "_", metric_label, "_ERROR.log"))
  
  # basic checks
  if(nrow(annual) == 0) stop_safely("annual table has 0 rows.", err_file)
  if(dplyr::n_distinct(annual$yr) < min_years){
    stop_safely(paste0("Too few years (<", min_years, ") after filtering."), err_file)
  }
  
  # scale predictors (z-score)
  annual2 <- annual %>%
    mutate(
      yr_c = yr - min(yr, na.rm = TRUE),
      yr_z = as.numeric(scale(yr_c)),
      alt_z = as.numeric(scale(altitude))
    ) %>%
    filter(is.finite(y), is.finite(yr_z), is.finite(alt_z), !is.na(macro_region))
  
  cat(paste0(
    "[", Sys.time(), "] ",
    species_name, " | metric=", metric_label,
    " | rows=", nrow(annual2),
    " | cid=", dplyr::n_distinct(annual2$cid),
    " | years=", paste(range(annual2$yr), collapse="–"),
    "\n"
  ), file = log_file, append = TRUE)
  
  # ----------------------------
  # 6.1 Altitude plots: camera frame vs detected frame
  # ----------------------------
  # Camera frame: CIDs with any annual data in this species table
  cam_frame <- annual2 %>%
    group_by(cid, macro_region) %>%
    summarise(altitude = first(altitude), .groups="drop")
  
  p_alt_cam <- ggplot(cam_frame, aes(x = macro_region, y = altitude)) +
    geom_boxplot(outlier.alpha = 0.25) +
    scale_y_continuous(labels = scales::comma) +
    labs(
      x = "Macro region (N/C/S/E)", y = "Altitude (m)",
      title = paste0("[", species_name, "] Altitude distribution (camera frame: CID with any data)")
    )
  ggsave(file.path(out_dir, paste0(species_name, "_", metric_label, "_Fig_ALT_box_macro_cameraFrame.png")),
         p_alt_cam, width = 7, height = 5, dpi = 300)
  
  # Detected frame: CIDs with 10y cumulative OI > 0 (species-informative subset)
  det_frame <- annual2 %>%
    group_by(cid, macro_region) %>%
    summarise(
      altitude = first(altitude),
      total_sum_10y = sum(annual_sum, na.rm = TRUE),
      .groups="drop"
    ) %>%
    filter(total_sum_10y > 0)
  
  p_alt_det <- ggplot(det_frame, aes(x = macro_region, y = altitude)) +
    geom_boxplot(outlier.alpha = 0.25) +
    scale_y_continuous(labels = scales::comma) +
    labs(
      x = "Macro region (N/C/S/E)", y = "Altitude (m)",
      title = paste0("[", species_name, "] Altitude distribution (detected frame: 10y OI sum > 0)")
    )
  ggsave(file.path(out_dir, paste0(species_name, "_", metric_label, "_Fig_ALT_box_macro_detectedFrame.png")),
         p_alt_det, width = 7, height = 5, dpi = 300)
  
  # altitude overlap summary (save)
  alt_sum_cam <- cam_frame %>%
    group_by(macro_region) %>%
    summarise(
      n_cid = n(),
      alt_min = min(altitude),
      alt_p25 = quantile(altitude, 0.25),
      alt_med = median(altitude),
      alt_p75 = quantile(altitude, 0.75),
      alt_max = max(altitude),
      .groups="drop"
    )
  readr::write_csv(alt_sum_cam, file.path(out_dir, paste0(species_name, "_", metric_label, "_ALT_summary_cameraFrame.csv")))
  
  alt_sum_det <- det_frame %>%
    group_by(macro_region) %>%
    summarise(
      n_cid = n(),
      alt_min = min(altitude),
      alt_p25 = quantile(altitude, 0.25),
      alt_med = median(altitude),
      alt_p75 = quantile(altitude, 0.75),
      alt_max = max(altitude),
      .groups="drop"
    )
  readr::write_csv(alt_sum_det, file.path(out_dir, paste0(species_name, "_", metric_label, "_ALT_summary_detectedFrame.csv")))
  
  # ----------------------------
  # 6.2 Models (with tryCatch to prevent Browse)
  # ----------------------------
  fit_one <- function(expr, label){
    tryCatch(expr, error = function(e){
      stop_safely(paste0("Model fit failed [", label, "]: ", conditionMessage(e)), err_file)
    })
  }
  
  # m0: year + altitude
  m0 <- fit_one(lmer(y ~ yr_z + alt_z + (1|cid), data = annual2, REML = TRUE), "m0")
  
  # m1: year * macro + altitude
  m1 <- fit_one(lmer(y ~ yr_z * macro_region + alt_z + (1|cid), data = annual2, REML = TRUE), "m1")
  
  # m2: m1 + yr:alt
  m2 <- fit_one(lmer(y ~ yr_z * macro_region + alt_z + yr_z:alt_z + (1|cid), data = annual2, REML = TRUE), "m2")
  
  # m2_eff: m2 + effort control
  m2_eff <- fit_one(
    lmer(y ~ yr_z * macro_region + alt_z + yr_z:alt_z + scale(months_obs) + (1|cid),
         data = annual2, REML = TRUE),
    "m2_eff"
  )
  
  # ML comparison
  cmp <- tryCatch(
    anova(
      update(m0, REML=FALSE),
      update(m1, REML=FALSE),
      update(m2, REML=FALSE),
      update(m2_eff, REML=FALSE)
    ),
    error = function(e){
      stop_safely(paste0("Model comparison failed: ", conditionMessage(e)), err_file)
    }
  )
  write.csv(as.data.frame(cmp),
            file.path(out_dir, paste0(species_name, "_", metric_label, "_MODEL_compare_M0_M1_M2_M2eff.csv")))
  
  # key fixed effects
  get_key <- function(mod, name){
    broom.mixed::tidy(mod, effects="fixed", conf.int=TRUE) %>%
      select(term, estimate, std.error, conf.low, conf.high, p.value) %>%
      mutate(model = name)
  }
  key_tab <- bind_rows(
    get_key(m0,"m0"),
    get_key(m1,"m1"),
    get_key(m2,"m2"),
    get_key(m2_eff,"m2_eff")
  ) %>% relocate(model, .before=term)
  
  readr::write_csv(key_tab,
                   file.path(out_dir, paste0(species_name, "_", metric_label, "_MODEL_fixed_effects_keytable.csv")))
  
  # diagnostics (avoid performance R2 crash if singular)
  diag_tab <- tibble(
    species = species_name,
    metric  = metric_label,
    model = c("m0","m1","m2","m2_eff"),
    singular = c(isSingular(m0, 1e-5), isSingular(m1, 1e-5), isSingular(m2, 1e-5), isSingular(m2_eff, 1e-5)),
    r2_marginal = c(performance::r2(m0)$R2_marginal,
                    performance::r2(m1)$R2_marginal,
                    performance::r2(m2)$R2_marginal,
                    performance::r2(m2_eff)$R2_marginal),
    sigma = c(sigma(m0), sigma(m1), sigma(m2), sigma(m2_eff))
  )
  readr::write_csv(diag_tab,
                   file.path(out_dir, paste0(species_name, "_", metric_label, "_MODEL_fit_diagnostics.csv")))
  
  # save summaries
  sum_file <- file.path(out_dir, paste0(species_name, "_", metric_label, "_MODEL_summaries.txt"))
  sink(sum_file)
  cat("===== ", species_name, " | metric=", metric_label, " =====\n\n", sep="")
  cat("----- m0: y ~ yr + alt + (1|cid) -----\n"); print(summary(m0)); cat("\n\n")
  cat("----- m1: y ~ yr*macro + alt + (1|cid) -----\n"); print(summary(m1)); cat("\n\n")
  cat("----- m2: m1 + yr:alt -----\n"); print(summary(m2)); cat("\n\n")
  cat("----- m2_eff: m2 + months_obs -----\n"); print(summary(m2_eff)); cat("\n\n")
  cat("----- ML comparison -----\n"); print(cmp)
  sink()
  
  return(invisible(list(
    data = annual2,
    m0 = m0, m1 = m1, m2 = m2, m2_eff = m2_eff,
    cmp = cmp,
    key = key_tab,
    diag = diag_tab
  )))
}

# ----------------------------
# 7) Main pipeline per species
# ----------------------------
run_species <- function(file_path, species_name,
                        metric = c("mean","sum"),
                        eps = 1e-6){
  
  metric <- match.arg(metric)
  
  out_dir <- file.path(out_root, species_name, paste0("annual_", metric))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  err_file <- file.path(out_dir, paste0(species_name, "_", metric, "_ERROR.log"))
  
  cat(paste0("[", Sys.time(), "] Start: ", species_name, " | metric=", metric, "\n"),
      file = file.path(out_dir, paste0(species_name, "_", metric, "_RUN.log")), append = TRUE)
  
  df_raw <- tryCatch(
    readr::read_csv(file_path, show_col_types = FALSE),
    error = function(e) stop_safely(paste0("Read CSV failed: ", conditionMessage(e)), err_file)
  )
  
  df_wide <- tryCatch(
    collapse_month_columns(df_raw, log_file = err_file),
    error = function(e) stop_safely(paste0("Collapse month columns failed: ", conditionMessage(e)), err_file)
  )
  
  annual <- tryCatch(
    monthly_to_annual(df_wide, species_name = species_name, metric = metric, eps = eps, log_file = err_file),
    error = function(e) stop_safely(paste0("Monthly->annual failed: ", conditionMessage(e)), err_file)
  )
  
  # export annual table
  readr::write_csv(annual, file.path(out_dir, paste0(species_name, "_", metric, "_annual_CIDyear.csv")))
  
  # run models + exports
  res <- run_models_and_exports(annual, out_dir, species_name, metric_label = metric, eps = eps)
  
  message("Done: ", species_name, " | metric=", metric, " | outputs -> ", out_dir)
  return(invisible(res))
}

# ----------------------------
# 8) RUN (choose metric = "mean" first)
# ----------------------------
# NOTE:
# mean = annual_mean (annual_sum / months_obs)
# sum  = annual_sum
res_munt_mean <- run_species(path_munt, "Muntjac", metric = "mean", eps = 1e-6)
res_samb_mean <- run_species(path_samb, "Sambar", metric = "mean", eps = 1e-6)

# If you also want annual_sum models:
# res_munt_sum  <- run_species(path_munt, "Muntjac", metric = "sum", eps = 1e-6)
# res_samb_sum  <- run_species(path_samb, "Sambar", metric = "sum", eps = 1e-6)

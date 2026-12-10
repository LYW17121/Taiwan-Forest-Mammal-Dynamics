# =========================================================
# IRG annual metrics from IRG_LIST_DS_2015-2024.csv
# - IRG_total (annual sum of positive IRG; dpos)
# - Shannon entropy (H) and normalized entropy (H')
# - timing metrics: peak_month, centroid_month
# Outputs:
#   1) IRG_CIDyear_metrics.csv
#   2) IRG_macro_year_summary.csv, IRG_region_year_summary.csv
#   3) IRG_macro_trend_pct_per_year.csv, IRG_region_trend_pct_per_year.csv
#   4) Figures
# =========================================================

# ---- 0) Safety: avoid Browse[1]> trap ----
options(error = NULL)   # IMPORTANT: cancel options(error = browser)
options(warn = 1)

# ---- 1) Packages ----
pkgs <- c(
  "readr","dplyr","tidyr","stringr","lubridate",
  "ggplot2","scales","broom"
)
to_install <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if(length(to_install) > 0) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

# ---- 2) Paths ----
path_irg <- "R_2023-thesis/IRG2015-2024/IRG_LIST_DS_2015-2024.csv"
# 如果你要用你上傳的同名檔案，也可以直接改成：
# path_irg <- "/mnt/data/IRG_LIST_DS_2015-2024.csv"

out_dir <- "R_2023-thesis/IRG2015-2024/IRG_annual_metrics_v1"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 3) Read ----
irg_raw <- read_csv(path_irg, show_col_types = FALSE)

# Required columns check
need <- c("cid","yr","DayOfYear","irg","DS_cluster_regional")
miss <- setdiff(need, names(irg_raw))
if(length(miss) > 0) stop("Missing required columns: ", paste(miss, collapse = ", "))

# ---- 4) Helper: entropy ----
shannon_entropy <- function(p){
  # p: numeric vector, should sum to 1 (but we allow small numeric noise)
  p <- p[is.finite(p) & !is.na(p) & p > 0]
  if(length(p) == 0) return(NA_real_)
  -sum(p * log(p))
}

# ---- 5) Convert DOY -> month, compute monthly dpos ----
irg_m <- irg_raw %>%
  mutate(
    date  = as.Date(paste0(yr, "-01-01")) + (DayOfYear - 1),
    month = lubridate::month(date),
    dpos  = pmax(irg, 0)  # keep green-up only
  ) %>%
  group_by(cid, yr, DS_cluster_regional, month) %>%
  summarise(
    dpos_month = sum(dpos, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  # make sure each cid-year has 12 months (missing -> 0)
  tidyr::complete(cid, yr, DS_cluster_regional, month = 1:12, fill = list(dpos_month = 0)) %>%
  mutate(
    macro_region = substr(DS_cluster_regional, 1, 1),
    macro_region = factor(macro_region, levels = c("N","C","S","E"))
  )

# ---- 6) Annual metrics per cid-year ----
irg_y <- irg_m %>%
  group_by(cid, yr, DS_cluster_regional, macro_region) %>%
  summarise(
    IRG_total = sum(dpos_month, na.rm = TRUE),
    .groups = "drop_last"
  ) %>%
  left_join(
    irg_m %>%
      group_by(cid, yr, DS_cluster_regional, macro_region) %>%
      mutate(p = ifelse(sum(dpos_month, na.rm = TRUE) > 0,
                        dpos_month / sum(dpos_month, na.rm = TRUE),
                        NA_real_)) %>%
      summarise(
        H = shannon_entropy(p),
        H_norm = H / log(12),  # H' in [0,1]
        peak_month = ifelse(all(is.na(p)), NA_integer_, month[which.max(dpos_month)]),
        centroid_month = ifelse(all(is.na(p)), NA_real_, sum(month * p, na.rm = TRUE)),
        .groups = "drop"
      ),
    by = c("cid","yr","DS_cluster_regional","macro_region")
  ) %>%
  ungroup()

write_csv(irg_y, file.path(out_dir, "IRG_CIDyear_metrics.csv"))

# ---- 7) Year summaries by macro & region (mean across cids) ----
macro_year <- irg_y %>%
  group_by(macro_region, yr) %>%
  summarise(
    n_cid = n_distinct(cid),
    IRG_total_mean = mean(IRG_total, na.rm = TRUE),
    H_norm_mean = mean(H_norm, na.rm = TRUE),
    centroid_month_mean = mean(centroid_month, na.rm = TRUE),
    .groups = "drop"
  )

region_year <- irg_y %>%
  group_by(DS_cluster_regional, yr) %>%
  summarise(
    macro_region = first(macro_region),
    n_cid = n_distinct(cid),
    IRG_total_mean = mean(IRG_total, na.rm = TRUE),
    H_norm_mean = mean(H_norm, na.rm = TRUE),
    centroid_month_mean = mean(centroid_month, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(macro_year, file.path(out_dir, "IRG_macro_year_summary.csv"))
write_csv(region_year, file.path(out_dir, "IRG_region_year_summary.csv"))

# ---- 8) Trend (percent per year) on IRG_total_mean: log(IRG) ~ year ----
trend_pct <- function(df, y_col, group_cols){
  df %>%
    group_by(across(all_of(group_cols))) %>%
    do({
      d <- .
      d <- d %>% filter(is.finite(.data[[y_col]]), .data[[y_col]] > 0)
      if(nrow(d) < 3){
        return(tibble(
          slope = NA_real_, slope_lwr = NA_real_, slope_upr = NA_real_,
          pct_per_year = NA_real_, pct_lwr = NA_real_, pct_upr = NA_real_,
          r2 = NA_real_, n_year = nrow(d)
        ))
      }
      fit <- lm(log(d[[y_col]]) ~ d$yr)
      ci  <- confint(fit)
      b1  <- coef(fit)[2]
      b1_l <- ci[2,1]; b1_u <- ci[2,2]
      tibble(
        slope = b1,
        slope_lwr = b1_l,
        slope_upr = b1_u,
        pct_per_year = (exp(b1) - 1) * 100,
        pct_lwr     = (exp(b1_l) - 1) * 100,
        pct_upr     = (exp(b1_u) - 1) * 100,
        r2 = summary(fit)$r.squared,
        n_year = nrow(d)
      )
    }) %>%
    ungroup()
}

macro_trend <- trend_pct(macro_year, "IRG_total_mean", c("macro_region"))
region_trend <- trend_pct(region_year, "IRG_total_mean", c("DS_cluster_regional","macro_region"))

write_csv(macro_trend, file.path(out_dir, "IRG_macro_trend_pct_per_year.csv"))
write_csv(region_trend, file.path(out_dir, "IRG_region_trend_pct_per_year.csv"))

# ---- 9) Figures ----
# (A) Macro time series
p1 <- ggplot(macro_year, aes(x = yr, y = IRG_total_mean, group = macro_region)) +
  geom_line() +
  geom_point(size = 2) +
  scale_y_continuous(labels = scales::comma) +
  labs(x = "Year", y = "Mean IRG_total (dpos sum)", title = "Macro regions: IRG_total mean (2015–2024)")
ggsave(file.path(out_dir, "Fig_macro_IRG_total_timeseries.png"), p1, width = 9, height = 5, dpi = 300)

# (B) Simple correlation check among metrics (cid-year)
cor_df <- irg_y %>% select(IRG_total, H_norm, centroid_month) %>% drop_na()
cors <- cor(cor_df)
write.csv(cors, file.path(out_dir, "IRG_metrics_correlation.csv"), row.names = TRUE)

message("Done. Outputs -> ", out_dir)

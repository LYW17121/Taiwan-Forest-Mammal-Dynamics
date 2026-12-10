# ============================================================
# IRG (CID x year x time) + DBSCAN regions
# - Read IRG_LIST_DS_2015-2024.csv
# - Build CID-year IRG_total (integration)
# - Compare interannual trends across 19 regions and N/C/S/E
# - Stats: trend slopes, interaction model, mixed model (optional),
#          nonparametric tests on slopes / changes, diagnostics
# - Outputs: CSV summaries + PNG plots
# ============================================================

# ----------------------------
# 0) Packages
# ----------------------------
pkgs <- c(
  "readr", "dplyr", "data.table", "stringr",
  "ggplot2", "broom", "lubridate", "scales",
  "lme4", "lmerTest","forcats"
)

to_install <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(to_install) > 0) install.packages(to_install)

library(readr)
library(dplyr)
library(data.table)
library(stringr)
library(ggplot2)
library(broom)
library(lubridate)
library(scales)
library(lme4)
library(lmerTest)
library(forcats)
# ----------------------------
# 1) Read data
# ----------------------------
file_path <-  
irg_raw <- read_csv(file_path, show_col_types = FALSE)

# Quick check
print(names(irg_raw))
print(dplyr::glimpse(irg_raw))

# ----------------------------
# 2) Basic cleaning / fields  (FIXED)
# ----------------------------
irg <- irg_raw %>%
  mutate(
    cid = as.character(cid),
    yr  = as.integer(yr),
    
    # turn "NA" string into real NA, and keep as character
    DS_cluster = na_if(as.character(DS_cluster), "NA"),
    DS_cluster_regional = na_if(as.character(DS_cluster_regional), "NA"),
    
    # macro region = first letter of DS_cluster_regional: N/C/S/E
    macro_region = if_else(
      is.na(DS_cluster_regional),
      NA_character_,
      substr(DS_cluster_regional, 1, 1)
    ),
    
    DayOfYear = as.numeric(DayOfYear),
    t = as.numeric(t),
    irg = as.numeric(irg),
    
    # if you only want green-up (positive)
    irg_pos = pmax(irg, 0)
  )

# Decide which time column to use
use_time <- if (all(!is.na(irg$DayOfYear))) "DayOfYear" else "t"
message("Integration time axis = ", use_time)

# Quick sanity check: how many N/C/S/E?
print(table(irg$macro_region, useNA = "ifany"))


# ----------------------------
# 3) Helper: trapezoid integration
# ----------------------------
trapz <- function(x, y) {
  # English comment: trapezoidal numerical integration for irregular spacing
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 2) return(NA_real_)
  o <- order(x)
  x <- x[o]; y <- y[o]
  sum((x[-1] - x[-length(x)]) * (y[-1] + y[-length(y)]) / 2)
}

# ----------------------------
# 4) CID-year summary (core!)
# ----------------------------
cid_year <- irg %>%
  group_by(cid, yr) %>%
  summarise(
    altitude = dplyr::first(altitude),
    DS_cluster = dplyr::first(DS_cluster),
    DS_cluster_regional = dplyr::first(DS_cluster_regional),
    macro_region = dplyr::first(macro_region),
    n_tp = dplyr::n(),
    IRG_total = trapz(.data[[use_time]], irg_pos),
    IRG_max   = max(irg_pos, na.rm = TRUE),
    IRG_mean  = mean(irg_pos, na.rm = TRUE),
    IRG_p90   = quantile(irg_pos, 0.90, na.rm = TRUE),
    .groups = "drop"
  )

# Diagnostics: mapping missing
diag_missing <- cid_year %>%
  mutate(missing_region = is.na(DS_cluster_regional)) %>%
  count(yr, missing_region)

print(diag_missing)

# ----------------------------
# 5) Region-year summaries
# ----------------------------
# 5A) 19 regions (DS_cluster_regional)
reg_year_19 <- cid_year %>%
  filter(!is.na(DS_cluster_regional)) %>%
  group_by(DS_cluster_regional, macro_region, yr) %>%
  summarise(
    n_cid = n(),
    IRG_total_mean = mean(IRG_total, na.rm = TRUE),
    IRG_total_med  = median(IRG_total, na.rm = TRUE),
    IRG_total_p25  = quantile(IRG_total, 0.25, na.rm = TRUE),
    IRG_total_p75  = quantile(IRG_total, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

# 5B) macro regions N/C/S/E
reg_year_macro <- cid_year %>%
  filter(!is.na(macro_region)) %>%
  group_by(macro_region, yr) %>%
  summarise(
    n_cid = n(),
    IRG_total_mean = mean(IRG_total, na.rm = TRUE),
    IRG_total_med  = median(IRG_total, na.rm = TRUE),
    .groups = "drop"
  )

# ----------------------------
# 6) Trend estimates
# ----------------------------
# Log-linear slope -> %/year
eps <- 1e-6

trend_19 <- reg_year_19 %>%
  group_by(DS_cluster_regional, macro_region) %>%
  do({
    df <- .
    fit <- lm(log(IRG_total_mean + eps) ~ yr, data = df)
    co <- broom::tidy(fit)
    yr_row <- co %>% filter(term == "yr")
    pct <- (exp(yr_row$estimate) - 1) * 100
    pct_lo <- (exp(yr_row$estimate - 1.96 * yr_row$std.error) - 1) * 100
    pct_hi <- (exp(yr_row$estimate + 1.96 * yr_row$std.error) - 1) * 100
    tibble(
      slope_log = yr_row$estimate,
      pct_per_year = pct,
      pct_lo = pct_lo,
      pct_hi = pct_hi,
      r2 = summary(fit)$r.squared,
      n_year = n_distinct(df$yr)
    )
  }) %>%
  ungroup()

trend_macro <- reg_year_macro %>%
  group_by(macro_region) %>%
  do({
    df <- .
    fit <- lm(log(IRG_total_mean + eps) ~ yr, data = df)
    co <- broom::tidy(fit)
    yr_row <- co %>% filter(term == "yr")
    pct <- (exp(yr_row$estimate) - 1) * 100
    tibble(
      slope_log = yr_row$estimate,
      pct_per_year = pct,
      r2 = summary(fit)$r.squared,
      n_year = n_distinct(df$yr)
    )
  }) %>%
  ungroup()

print(trend_macro)

# ----------------------------
# 7) Formal tests (recommended)
# ----------------------------

# 7A) Interaction model at 19-region level:
#     Does trend differ among regions? (yr:region interaction)
fit_int_19 <- lm(log(IRG_total_mean + eps) ~ yr * DS_cluster_regional, data = reg_year_19)
anova_int_19 <- anova(fit_int_19)
print(anova_int_19)

# 7B) Macro region interaction:
fit_int_macro <- lm(log(IRG_total_mean + eps) ~ yr * macro_region, data = reg_year_19)
anova_int_macro <- anova(fit_int_macro)
print(anova_int_macro)

# 7C) Mixed model at CID-year level (more powerful, less "averaging")
#     log(IRG_total+eps) ~ yr * macro_region + (1|cid)
#     (CID random intercept accounts for site baseline differences)
cid_year_m <- cid_year %>%
  filter(!is.na(macro_region)) %>%
  mutate(
    macro_region = factor(macro_region),
    yr_c = yr - min(yr, na.rm = TRUE)
  )

fit_lmm <- lmer(log(IRG_total + eps) ~ yr_c * macro_region + (1 | cid), data = cid_year_m)
print(summary(fit_lmm))
print(anova(fit_lmm))  # tests interaction terms

# 7D) Nonparametric check: are slopes different among macro regions?
#     (Use 19-region slopes as units; robust to distribution shape)
kw_macro <- kruskal.test(pct_per_year ~ macro_region, data = trend_19)
print(kw_macro)

# ----------------------------
# 8) Plots
# ----------------------------
out_dir <- "R_2023-thesis/IRG2015-2024/IRG_outputs_DS"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 8A) 19-region time series (mean with IQR ribbon)
p_19 <- ggplot(reg_year_19, aes(x = yr, y = IRG_total_mean, group = DS_cluster_regional)) +
  geom_line(alpha = 0.35) +
  facet_wrap(~ macro_region, scales = "free_y") +
  labs(
    x = "Year", y = "Mean IRG_total (CID-year integrated)",
    title = "IRG_total trends by 19 DBSCAN regions (faceted by N/C/S/E)"
  )
ggsave(file.path(out_dir, "Fig_IRG_19regions_timeseries.png"), p_19, width = 12, height = 7, dpi = 300)

# 8B) Macro region trends with points + smooth
p_macro <- ggplot(reg_year_macro, aes(x = yr, y = IRG_total_mean)) +
  geom_point() +
  geom_smooth(method = "lm", se = TRUE) +
  facet_wrap(~ macro_region, scales = "free_y") +
  labs(
    x = "Year", y = "Mean IRG_total (CID-year integrated)",
    title = "IRG_total trends by macro region (N/C/S/E)"
  )
ggsave(file.path(out_dir, "Fig_IRG_macro_trends.png"), p_macro, width = 10, height = 6, dpi = 300)

# 8C) Slope (%/year) dot plot for 19 regions
p_slope <- trend_19 %>%
  mutate(DS_cluster_regional = fct_reorder(DS_cluster_regional, pct_per_year)) %>%
  ggplot(aes(x = DS_cluster_regional, y = pct_per_year)) +
  geom_point() +
  geom_errorbar(aes(ymin = pct_lo, ymax = pct_hi), width = 0.2) +
  coord_flip() +
  facet_wrap(~ macro_region, scales = "free_y") +
  labs(
    x = "DS_cluster_regional", y = "% per year (log-linear)",
    title = "Estimated IRG_total change rate by 19 DBSCAN regions"
  )
ggsave(file.path(out_dir, "Fig_IRG_19regions_slope_pct_per_year.png"), p_slope, width = 10, height = 10, dpi = 300)

# 8D) Distribution of CID-year IRG_total by macro region (all years pooled)
p_box <- cid_year %>%
  filter(!is.na(macro_region)) %>%
  ggplot(aes(x = factor(macro_region), y = IRG_total)) +
  geom_boxplot(outlier.alpha = 0.25) +
  scale_y_continuous(labels = scales::scientific) +
  labs(
    x = "Macro region", y = "CID-year IRG_total",
    title = "Distribution of CID-year IRG_total by macro region"
  )
ggsave(file.path(out_dir, "Fig_IRG_CIDyear_box_macro.png"), p_box, width = 8, height = 5, dpi = 300)

# ----------------------------
# 9) Outputs
# ----------------------------
write_csv(cid_year, file.path(out_dir, "IRG_cid_year_summary.csv"))
write_csv(reg_year_19, file.path(out_dir, "IRG_region_year_summary_19.csv"))
write_csv(reg_year_macro, file.path(out_dir, "IRG_region_year_summary_macro.csv"))
write_csv(trend_19, file.path(out_dir, "IRG_trend_19regions_pct_per_year.csv"))
write_csv(trend_macro, file.path(out_dir, "IRG_trend_macro_pct_per_year.csv"))

# Save model summaries
sink(file.path(out_dir, "MODEL_anova_interaction_19regions.txt"))
cat("ANOVA: log(mean IRG_total) ~ yr * DS_cluster_regional\n\n")
print(anova_int_19)
cat("\n\nANOVA: log(mean IRG_total) ~ yr * macro_region\n\n")
print(anova_int_macro)
cat("\n\nLMM: log(IRG_total) ~ yr_c * macro_region + (1|cid)\n\n")
print(summary(fit_lmm))
print(anova(fit_lmm))
cat("\n\nKruskal test on 19-region slopes by macro_region\n\n")
print(kw_macro)
sink()

message("Done. Outputs saved to: ", out_dir)

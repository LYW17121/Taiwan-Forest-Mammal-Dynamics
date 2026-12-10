# Reconstructed Chapter 2 models, diagnostics and figures from the manuscript and reference tables.
# Fits species-specific ML mixed models with lmerTest/lme4 and estimates slopes with emmeans.
# Uses dplyr, tidyr, readr and ggplot2 for tables and plots.

# 01. Inputs and settings ----
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)

input_path <- "data/derived/animal_annual.csv"
table_dir <- "outputs/tables"
figure_dir <- "outputs/figures"
diagnostic_dir <- "outputs/diagnostics"
model_dir <- "outputs/models"
focal <- c("Sambar", "Muntjac", "Serow", "Macaque", "WildBoar")
zones <- paste0("E", 1:5)
settings <- tibble::tribble(
  ~setting,              ~effort,   ~min_months, ~last_year, ~min_years,
  "main_m9_2016_2023",    "species", 9L,          2023L,      1L,
  "m6_matched_2016_2023", "species", 6L,          2023L,      1L,
  "m6_extended_2016_2024","species", 6L,          2024L,      1L,
  "total_m9_2016_2023",   "total",   9L,          2023L,      1L,
  "repeat_ge4_2016_2023", "species", 9L,          2023L,      4L,
  "repeat_ge5_2016_2023", "species", 9L,          2023L,      5L
)
setting_labels <- c("Primary", "6 months (2016–2023)", "6 months (2016–2024)",
                    "Total effort", "≥4 eligible years", "≥5 eligible years")
first_year <- 2016L
primary <- settings$setting[1]
for (path in c(table_dir, figure_dir, diagnostic_dir, model_dir)) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

report_table <- function(x, filename, folder = table_dir) {
  print(tibble::as_tibble(x), n = Inf, width = Inf)
  write_csv(x, file.path(folder, filename))
}

save_plot <- function(p, name, width, height, folder = figure_dir) {
  print(p)
  ggsave(file.path(folder, paste0(name, ".png")), p, width = width, height = height, dpi = 300)
  ggsave(file.path(folder, paste0(name, ".pdf")), p, width = width, height = height)
}

# 02. Station-year eligibility ----
annual <- read_csv(input_path, col_types = cols(
  .default = col_guess(), species = col_character(), CID = col_character(),
  year = col_integer(), Zone = col_character(), months_obs = col_integer(),
  annual_RAI = col_double(), effort_type = col_character()
))
required <- c("species", "CID", "year", "Zone", "months_obs", "annual_RAI", "effort_type")
if (length(setdiff(required, names(annual)))) stop("Missing annual input columns")
stop_for_problems(annual)
key <- c("species", "CID", "year", "effort_type")
if (anyNA(annual[key]) || anyDuplicated(annual[key]) || any(!nzchar(trimws(annual$CID))) ||
    any(!annual$effort_type %in% c("species", "total")) ||
    any(is.na(annual$months_obs) | !annual$months_obs %in% 1:12) ||
    any(!is.finite(annual$annual_RAI) | annual$annual_RAI < 0) ||
    any(!is.na(annual$Zone) & !annual$Zone %in% zones)) {
  stop("Invalid annual keys, observation counts, response or zones")
}

select_setting <- function(setting, effort, min_months, last_year, min_years) {
  eligible <- annual |>
    filter(species %in% focal, effort_type == effort, between(year, first_year, last_year),
           months_obs >= min_months)
  if (anyNA(eligible$Zone)) {
    warning(setting, ": dropping ", sum(is.na(eligible$Zone)), " eligible rows without elevation")
  }
  eligible <- filter(eligible, !is.na(Zone))
  if (min_years > 1) {
    # Count distinct eligible years per station across the focal species.
    stations <- eligible |>
      distinct(CID, year) |>
      count(CID, name = "eligible_years") |>
      filter(eligible_years >= min_years)
    eligible <- semi_join(eligible, stations, by = "CID")
  }
  if (!setequal(eligible$species, focal)) stop("Missing focal species in ", setting)
  mutate(eligible, setting = setting, species = factor(species, levels = focal),
         Zone = factor(Zone, levels = zones), year_c = year - min(year))
}
datasets <- setNames(do.call(Map, c(list(f = select_setting), as.list(settings))),
                     settings$setting)
model_data <- bind_rows(datasets)
counts <- model_data |>
  group_by(setting) |>
  summarise(stations = n_distinct(CID), records = n(), .groups = "drop")
report_table(counts, "analysis_dataset_counts.csv")

# 03. Mixed models, interactions and slopes ----
control <- lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
model_results <- list()
for (setting_name in names(datasets)) {
  for (sp in focal) {
    d <- filter(datasets[[setting_name]], species == sp) |> arrange(CID, year)
    model_name <- paste(setting_name, sp, sep = "_")
    key_row <- tibble::tibble(setting = setting_name, species = sp)
    if (n_distinct(d$Zone) != length(zones) ||
        qr(model.matrix(~ year_c * Zone, d))$rank < 2 * length(zones)) {
      stop("Incomplete zone-by-year fixed-effects design: ", model_name)
    }

    warnings <- character()
    fit <- withCallingHandlers(
      lmerTest::lmer(log1p(annual_RAI) ~ year_c * Zone + (1 | CID),
                    data = d, REML = FALSE, control = control,
                    contrasts = list(Zone = "contr.sum"), na.action = na.fail),
      warning = function(w) warnings <<- c(warnings, conditionMessage(w))
    )
    saveRDS(fit, file.path(model_dir, paste0(model_name, ".rds")))

    tests <- anova(fit, type = 3, ddf = "Satterthwaite")
    term <- tests["year_c:Zone", , drop = FALSE]
    interaction <- bind_cols(key_row, tibble::tibble(
      stations = n_distinct(d$CID), records = nrow(d),
      F_value = term[["F value"]], df_num = term[["NumDF"]],
      df_den = term[["DenDF"]], p_value = term[["Pr(>F)"]]
    ))

    # Specify slope df independently of the Type III setting.
    trends <- emmeans::emtrends(fit, ~ Zone, var = "year_c",
                              lmer.df = "satterthwaite", lmerTest.limit = nrow(d))
    slopes <- summary(trends, infer = c(TRUE, TRUE), level = 0.95,
                      null = 0, side = "two-sided", adjust = "none") |>
      as.data.frame() |>
      transmute(Zone, slope_beta = year_c.trend, SE, df,
                CI_low = lower.CL, CI_high = upper.CL, p_value = p.value)
    slopes <- bind_cols(key_row[rep(1L, nrow(slopes)), ], slopes)

    # Use conditional response residuals and pool exact one-year pairs within each species/model.
    residual_data <- d |>
      transmute(CID, year, fitted_value = fitted(fit), residual = residuals(fit)) |>
      group_by(CID) |>
      mutate(next_year = lead(year), next_residual = lead(residual)) |>
      ungroup()
    adjacent <- filter(residual_data, next_year == year + 1L)
    correlation <- NA_real_
    if (nrow(adjacent) > 1L && sd(adjacent$residual) > 0 && sd(adjacent$next_residual) > 0) {
      correlation <- cor(adjacent$residual, adjacent$next_residual)
    }
    convergence <- fit@optinfo$conv
    messages <- convergence$lme4$messages
    diagnostics <- bind_cols(key_row, tibble::tibble(
      converged = isTRUE(convergence$opt == 0L) && length(messages) == 0L,
      optimizer_code = convergence$opt, singular = lme4::isSingular(fit),
      warning_text = paste(unique(c(warnings, fit@optinfo$warnings)), collapse = " | "),
      convergence_messages = paste(messages, collapse = " | "),
      residual_sd = sd(residual_data$residual),
      adjacent_year_residual_corr = correlation, n_adjacent_pairs = nrow(adjacent)
    ))
    model_results[[model_name]] <- list(interaction = interaction, slopes = slopes,
                                      diagnostics = diagnostics, residuals = residual_data)
  }
}

interactions <- bind_rows(lapply(model_results, `[[`, "interaction"))
slopes <- bind_rows(lapply(model_results, `[[`, "slopes"))
diagnostics <- bind_rows(lapply(model_results, `[[`, "diagnostics"))
report_table(interactions, "interaction_tests.csv")
report_table(slopes, "zone_slopes.csv")
report_table(diagnostics, "model_diagnostics.csv", diagnostic_dir)

# 04. Descriptive and model figures ----
d_primary <- datasets[[primary]]
zonal <- d_primary |>
  group_by(species, Zone, year) |>
  summarise(mean_annual_RAI = mean(annual_RAI), n_stations = n(), .groups = "drop") |>
  complete(species, Zone, year = first_year:2023, fill = list(n_stations = 0L)) |>
  group_by(species, Zone) |>
  arrange(year, .by_group = TRUE) |>
  mutate(segment = cumsum(is.na(mean_annual_RAI))) |>
  ungroup()
coverage <- d_primary |>
  distinct(CID, Zone, year) |>
  count(Zone, year, name = "n_stations") |>
  complete(Zone, year = first_year:2023, fill = list(n_stations = 0L))
report_table(select(zonal, -segment), "zonal_annual_RAI.csv")
report_table(coverage, "sampling_coverage.csv")
theme_set(theme_bw(base_size = 11))

p <- ggplot(filter(zonal, n_stations > 0),
            aes(year, log1p(mean_annual_RAI), color = Zone, group = interaction(Zone, segment))) +
  geom_line() + geom_point() + facet_wrap(~ species, scales = "free_y") +
  labs(x = "Year", y = "log(zonal mean annual RAI + 1)", color = "Elevation zone")
save_plot(p, "Figure_2_zonal_trajectories", 10, 6)

p <- ggplot(coverage, aes(factor(year), Zone, fill = n_stations)) +
  geom_tile(color = "white") + geom_text(aes(label = n_stations)) +
  scale_fill_gradient(low = "white", high = "#6CA9BC") +
  labs(x = "Year", y = "Elevation zone", fill = "Eligible stations")
save_plot(p, "Figure_3_sampling_coverage", 8, 4)

slopes <- mutate(slopes, species = factor(species, levels = focal))
p <- ggplot(filter(slopes, setting == primary), aes(slope_beta, Zone)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.18, orientation = "y") +
  geom_point() + facet_wrap(~ species, scales = "free_x") +
  labs(x = "Annual slope on log(annual RAI + 1) scale", y = "Elevation zone")
save_plot(p, "Figure_4_zone_slopes", 10, 6)

p <- ggplot(slopes, aes(Zone, slope_beta, color = setting, group = setting)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_pointrange(aes(ymin = CI_low, ymax = CI_high), position = position_dodge(width = 0.7)) +
  facet_wrap(~ species, scales = "free_y") +
  labs(x = "Elevation zone", y = "Annual slope on log(annual RAI + 1) scale", color = "Setting") +
  scale_color_discrete(breaks = settings$setting, labels = setting_labels) +
  theme(legend.position = "bottom") + guides(color = guide_legend(nrow = 2))
save_plot(p, "Supplement_robustness", 12, 7)

# 05. Diagnostic figures and session record ----
for (setting_name in names(datasets)) {
  residuals_by_species <- bind_rows(lapply(focal, function(sp) {
    x <- model_results[[paste(setting_name, sp, sep = "_")]]$residuals
    mutate(x, species = factor(sp, levels = focal))
  }))
  p <- ggplot(residuals_by_species, aes(fitted_value, residual)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_point(alpha = 0.3, size = 0.8) + facet_wrap(~ species, scales = "free") +
    labs(x = "Conditional fitted value", y = "Conditional residual")
  save_plot(p, paste0(setting_name, "_residual_vs_fitted"), 10, 6, diagnostic_dir)

  p <- ggplot(residuals_by_species, aes(sample = residual)) +
    stat_qq(size = 0.8) + stat_qq_line() + facet_wrap(~ species, scales = "free") +
    labs(x = "Theoretical normal quantile", y = "Residual quantile")
  save_plot(p, paste0(setting_name, "_normal_qq"), 10, 6, diagnostic_dir)
}
writeLines(capture.output(sessionInfo()), file.path(diagnostic_dir, "sessionInfo_analysis.txt"))

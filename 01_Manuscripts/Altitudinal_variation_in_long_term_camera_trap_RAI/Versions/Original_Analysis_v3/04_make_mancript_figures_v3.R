# ============================================================
# 04_make_mancript_figures_v3.R
#
# Purpose:
# Generate manuscript figures from v3 annual RAI model outputs.
#
# Inputs from script 03:
# - Fig2_zone_year_mean_annual_RAI_v3.csv
# - Fig3_main_zone_specific_slopes_annual_RAI_v3.csv
# - Fig4_robustness_slope_comparison_v3.csv
#
# Main manuscript figures:
# - Figure 2: Descriptive zone-year annual RAI trajectories
# - Figure 3: Main model zone-specific slopes
# - Figure 4: Robustness comparison across analytical settings
#
# Supplementary / diagnostic figures:
# - Figure S1: Equal-count elevation quintile slope sensitivity
#
# Notes:
# - Figure labels use annual RAI, not activity intensity.
# - Slopes are shown as percent change per year in RAI + 1:
#     (exp(slope_log_RAI_per_year) - 1) * 100
# ============================================================

rm(list = ls())

# ============================================================
# 0) Packages
# ============================================================

pkgs <- c(
  "readr", "dplyr", "tidyr", "stringr", "forcats",
  "ggplot2", "scales", "patchwork"
)

to_install <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(to_install) > 0) install.packages(to_install)

invisible(lapply(pkgs, library, character.only = TRUE))

# ============================================================
# 1) Paths
# ============================================================

base_dir <- "G:/My Drive/R/R_2023-thesis/herbOI2015-2024"

v3_dir <- file.path(base_dir, "animal_RAI_v3_from_raw_xlsx")
model_dir <- file.path(v3_dir, "model_outputs_v3")
figdata_dir <- file.path(model_dir, "figure_ready_data")

fig2_path <- file.path(
  figdata_dir,
  "Fig2_zone_year_mean_annual_RAI_v3.csv"
)

fig3_path <- file.path(
  figdata_dir,
  "Fig3_main_zone_specific_slopes_annual_RAI_v3.csv"
)

fig4_path <- file.path(
  figdata_dir,
  "Fig4_robustness_slope_comparison_v3.csv"
)

out_dir <- file.path(model_dir, "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 2) Global settings
# ============================================================

species_levels <- c("Sambar", "Muntjac", "Serow", "Macaque", "WildBoar")

species_labels <- c(
  Sambar = "Sambar",
  Muntjac = "Muntjac",
  Serow = "Serow",
  Macaque = "Macaque",
  WildBoar = "Wild boar"
)

zone_levels <- c("E1", "E2", "E3", "E4", "E5")

zone_labels <- c(
  E1 = "E1 <300 m",
  E2 = "E2 300–800 m",
  E3 = "E3 800–1200 m",
  E4 = "E4 1200–2000 m",
  E5 = "E5 ≥2000 m"
)

quintile_levels <- paste0("Q", 1:5)

setting_levels_zone <- c(
  "main_speciesEffort_m9_annualRAI_zone",
  "robust_speciesEffort_m6_annualRAI_zone",
  "robust_totalEffort_m9_annualRAI_zone",
  "robust_speciesEffort_m9_meanMonthlyRAI_zone"
)

setting_labels_zone <- c(
  main_speciesEffort_m9_annualRAI_zone =
    "Main\nspecies effort\nn_obs ≥ 9",
  robust_speciesEffort_m6_annualRAI_zone =
    "Species effort\nn_obs ≥ 6",
  robust_totalEffort_m9_annualRAI_zone =
    "Total effort\nn_obs ≥ 9",
  robust_speciesEffort_m9_meanMonthlyRAI_zone =
    "Mean monthly RAI\nspecies effort\nn_obs ≥ 9"
)

theme_paper <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey92", colour = "grey50"),
      strip.text = element_text(face = "bold"),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      axis.title = element_text(face = "bold"),
      plot.title = element_text(face = "bold", hjust = 0),
      plot.subtitle = element_text(hjust = 0),
      plot.caption = element_text(hjust = 0)
    )
}

save_fig <- function(plot_obj, filename_base, width, height, dpi = 300) {
  
  png_path <- file.path(out_dir, paste0(filename_base, ".png"))
  pdf_path <- file.path(out_dir, paste0(filename_base, ".pdf"))
  
  ggsave(
    filename = png_path,
    plot = plot_obj,
    width = width,
    height = height,
    dpi = dpi
  )
  
  ggsave(
    filename = pdf_path,
    plot = plot_obj,
    width = width,
    height = height,
    device = cairo_pdf
  )
  
  message("Saved: ", png_path)
  message("Saved: ", pdf_path)
}

# ============================================================
# 3) Read figure-ready data
# ============================================================

fig2_df <- readr::read_csv(fig2_path, show_col_types = FALSE) %>%
  mutate(
    species = as.character(species),
    species = factor(species, levels = species_levels),
    species_label = species_labels[as.character(species)],
    species_label = factor(species_label, levels = species_labels[species_levels]),
    
    Zone = as.character(Zone),
    Zone = factor(Zone, levels = zone_levels),
    zone_label = zone_labels[as.character(Zone)],
    zone_label = factor(zone_label, levels = zone_labels[zone_levels]),
    
    year = as.integer(year),
    mean_annual_RAI = as.numeric(mean_annual_RAI),
    se_annual_RAI = as.numeric(se_annual_RAI),
    n_station = as.integer(n_station)
  )

fig3_df <- readr::read_csv(fig3_path, show_col_types = FALSE) %>%
  mutate(
    species = as.character(species),
    species = factor(species, levels = species_levels),
    species_label = species_labels[as.character(species)],
    species_label = factor(species_label, levels = species_labels[species_levels]),
    
    Zone = as.character(Zone),
    Zone = factor(Zone, levels = zone_levels),
    Zone_rev = forcats::fct_rev(Zone),
    
    zone_label = zone_labels[as.character(Zone)],
    zone_label = factor(zone_label, levels = zone_labels[zone_levels]),
    zone_label_rev = forcats::fct_rev(zone_label),
    
    annual_RAI_plus1_change_pct = as.numeric(annual_RAI_plus1_change_pct),
    ci_low_change_pct = as.numeric(ci_low_change_pct),
    ci_high_change_pct = as.numeric(ci_high_change_pct),
    slope_p_value = as.numeric(slope_p_value),
    significant_95 = ci_low_change_pct > 0 | ci_high_change_pct < 0
  )

fig4_df <- readr::read_csv(fig4_path, show_col_types = FALSE) %>%
  mutate(
    species = as.character(species),
    species = factor(species, levels = species_levels),
    species_label = species_labels[as.character(species)],
    species_label = factor(species_label, levels = species_labels[species_levels]),
    
    analysis_setting = as.character(analysis_setting),
    response_col = as.character(response_col),
    group_col = as.character(group_col),
    group = as.character(group),
    
    annual_RAI_plus1_change_pct = as.numeric(annual_RAI_plus1_change_pct),
    ci_low_change_pct = as.numeric(ci_low_change_pct),
    ci_high_change_pct = as.numeric(ci_high_change_pct),
    slope_p_value = as.numeric(slope_p_value),
    significant_95 = ci_low_change_pct > 0 | ci_high_change_pct < 0
  )

# ============================================================
# 4) Figure 2: descriptive zone-year annual RAI trajectories
# ============================================================

p_fig2 <- ggplot(
  fig2_df,
  aes(
    x = year,
    y = mean_annual_RAI,
    group = zone_label,
    colour = zone_label
  )
) +
  geom_line(linewidth = 0.75, alpha = 0.9) +
  geom_point(size = 1.7, alpha = 0.9) +
  facet_wrap(~ species_label, scales = "free_y", ncol = 2) +
  scale_x_continuous(
    breaks = sort(unique(fig2_df$year))
  ) +
  labs(
    title = "Figure 2. Descriptive annual RAI trajectories by altitudinal zone",
    subtitle = "Zone-year means of station-year annual RAI; y-axes are free among species.",
    x = "Year",
    y = "Mean annual RAI",
    colour = "Altitudinal zone",
    caption = "Annual RAI = independent detections per 100 camera-trap days, summarized at the station-year level before zone-year averaging."
  ) +
  theme_paper(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

save_fig(
  p_fig2,
  filename_base = "Figure2_zone_year_mean_annual_RAI_v3",
  width = 11,
  height = 8.5
)

# Optional log-scale version for diagnostic reading
p_fig2_log <- ggplot(
  fig2_df,
  aes(
    x = year,
    y = log1p(mean_annual_RAI),
    group = zone_label,
    colour = zone_label
  )
) +
  geom_line(linewidth = 0.75, alpha = 0.9) +
  geom_point(size = 1.7, alpha = 0.9) +
  facet_wrap(~ species_label, scales = "free_y", ncol = 2) +
  scale_x_continuous(
    breaks = sort(unique(fig2_df$year))
  ) +
  labs(
    title = "Figure 2 diagnostic. Descriptive annual RAI trajectories on log1p scale",
    subtitle = "Zone-year means of station-year annual RAI; log1p transformation used only for visualization.",
    x = "Year",
    y = "log(Mean annual RAI + 1)",
    colour = "Altitudinal zone"
  ) +
  theme_paper(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

save_fig(
  p_fig2_log,
  filename_base = "Figure2_zone_year_mean_annual_RAI_log1p_diagnostic_v3",
  width = 11,
  height = 8.5
)

# ============================================================
# 5) Figure 3: main model zone-specific slopes
# ============================================================

p_fig3 <- ggplot(
  fig3_df,
  aes(
    x = annual_RAI_plus1_change_pct,
    y = zone_label_rev
  )
) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.45) +
  geom_segment(
    aes(
      x = ci_low_change_pct,
      xend = ci_high_change_pct,
      y = zone_label_rev,
      yend = zone_label_rev
    ),
    linewidth = 0.65,
    alpha = 0.85
  ) +
  geom_point(
    aes(shape = significant_95),
    size = 2.4
  ) +
  facet_wrap(~ species_label, scales = "free_x", ncol = 2) +
  scale_shape_manual(
    values = c(`TRUE` = 16, `FALSE` = 1),
    labels = c(`TRUE` = "95% CI excludes 0", `FALSE` = "95% CI overlaps 0")
  ) +
  labs(
    title = "Figure 3. Zone-specific temporal slopes in annual RAI",
    subtitle = "Mixed-effects models: log(annual RAI + 1) ~ year × altitudinal zone + (1 | camera station).",
    x = "Annual change in RAI + 1 (% per year)",
    y = "Altitudinal zone",
    shape = "Slope support",
    caption = "Points show model-estimated slopes transformed to percent change per year; horizontal lines show 95% confidence intervals."
  ) +
  theme_paper(base_size = 11)

save_fig(
  p_fig3,
  filename_base = "Figure3_main_zone_specific_slopes_annual_RAI_v3",
  width = 11,
  height = 8.5
)

# A compact one-column version, useful if journal layout needs it
p_fig3_compact <- ggplot(
  fig3_df,
  aes(
    x = annual_RAI_plus1_change_pct,
    y = zone_label_rev
  )
) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.45) +
  geom_segment(
    aes(
      x = ci_low_change_pct,
      xend = ci_high_change_pct,
      y = zone_label_rev,
      yend = zone_label_rev
    ),
    linewidth = 0.6,
    alpha = 0.85
  ) +
  geom_point(
    aes(shape = significant_95),
    size = 2.2
  ) +
  facet_wrap(~ species_label, scales = "free_x", ncol = 1) +
  scale_shape_manual(
    values = c(`TRUE` = 16, `FALSE` = 1),
    labels = c(`TRUE` = "95% CI excludes 0", `FALSE` = "95% CI overlaps 0")
  ) +
  labs(
    title = "Figure 3. Zone-specific temporal slopes in annual RAI",
    x = "Annual change in RAI + 1 (% per year)",
    y = "Altitudinal zone",
    shape = "Slope support"
  ) +
  theme_paper(base_size = 11)

save_fig(
  p_fig3_compact,
  filename_base = "Figure3_main_zone_specific_slopes_annual_RAI_compact_v3",
  width = 7.2,
  height = 11
)

# ============================================================
# 6) Figure 4: robustness across zone-based analytical settings
# ============================================================

fig4_zone_df <- fig4_df %>%
  filter(
    group_col == "Zone",
    analysis_setting %in% setting_levels_zone
  ) %>%
  mutate(
    analysis_setting = factor(
      analysis_setting,
      levels = setting_levels_zone,
      labels = setting_labels_zone[setting_levels_zone]
    ),
    Zone = factor(group, levels = zone_levels),
    zone_label = zone_labels[as.character(Zone)],
    zone_label = factor(zone_label, levels = zone_labels[zone_levels])
  )

p_fig4 <- ggplot(
  fig4_zone_df,
  aes(
    x = analysis_setting,
    y = annual_RAI_plus1_change_pct,
    group = zone_label,
    colour = zone_label
  )
) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.45) +
  geom_pointrange(
    aes(
      ymin = ci_low_change_pct,
      ymax = ci_high_change_pct
    ),
    position = position_dodge(width = 0.55),
    linewidth = 0.45,
    fatten = 1.4,
    alpha = 0.85
  ) +
  facet_wrap(~ species_label, scales = "free_y", ncol = 2) +
  labs(
    title = "Figure 4. Robustness of zone-specific annual RAI slopes",
    subtitle = "Comparison across data-completeness, effort-definition, and annual-summary settings.",
    x = "Analytical setting",
    y = "Annual change in RAI + 1 (% per year)",
    colour = "Altitudinal zone",
    caption = "Vertical intervals show 95% confidence intervals. The main analysis uses species effort, n_obs ≥ 9, and effort-weighted annual RAI."
  ) +
  theme_paper(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1)
  )

save_fig(
  p_fig4,
  filename_base = "Figure4_robustness_zone_based_slope_comparison_v3",
  width = 12,
  height = 9
)

# ============================================================
# 7) Supplementary Figure S1: equal-count altitude quintile sensitivity
# ============================================================

figS1_df <- fig4_df %>%
  filter(
    group_col == "alt_quintile",
    analysis_setting == "robust_speciesEffort_m9_annualRAI_altQuintile"
  ) %>%
  mutate(
    alt_quintile = factor(group, levels = quintile_levels),
    alt_quintile_rev = forcats::fct_rev(alt_quintile)
  )

p_figS1 <- ggplot(
  figS1_df,
  aes(
    x = annual_RAI_plus1_change_pct,
    y = alt_quintile_rev
  )
) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.45) +
  geom_segment(
    aes(
      x = ci_low_change_pct,
      xend = ci_high_change_pct,
      y = alt_quintile_rev,
      yend = alt_quintile_rev
    ),
    linewidth = 0.65,
    alpha = 0.85
  ) +
  geom_point(
    aes(shape = significant_95),
    size = 2.4
  ) +
  facet_wrap(~ species_label, scales = "free_x", ncol = 2) +
  scale_shape_manual(
    values = c(`TRUE` = 16, `FALSE` = 1),
    labels = c(`TRUE` = "95% CI excludes 0", `FALSE` = "95% CI overlaps 0")
  ) +
  labs(
    title = "Figure S1. Sensitivity analysis using equal-count altitude quintiles",
    subtitle = "Alternative elevation classification with equal numbers of camera stations in each quintile.",
    x = "Annual change in RAI + 1 (% per year)",
    y = "Altitude quintile",
    shape = "Slope support"
  ) +
  theme_paper(base_size = 11)

save_fig(
  p_figS1,
  filename_base = "FigureS1_altitude_quintile_slope_sensitivity_v3",
  width = 11,
  height = 8.5
)

# ============================================================
# 8) Optional: combined Figure 3 + Figure S1 comparison
# ============================================================

p_fig3_titleless <- p_fig3 +
  labs(
    title = NULL,
    subtitle = NULL,
    caption = NULL
  )

p_figS1_titleless <- p_figS1 +
  labs(
    title = NULL,
    subtitle = NULL
  )

p_combined_slope_sensitivity <- p_fig3_titleless / p_figS1_titleless +
  plot_annotation(
    title = "Zone-specific annual RAI slopes under primary and alternative elevation classifications",
    subtitle = "Top: primary altitudinal zones. Bottom: equal-count altitude quintiles."
  )

save_fig(
  p_combined_slope_sensitivity,
  filename_base = "FigureS2_primary_zone_vs_altitude_quintile_slopes_v3",
  width = 12,
  height = 16
)

# ============================================================
# 9) Export figure data used by each plot
# ============================================================

readr::write_csv(
  fig2_df,
  file.path(out_dir, "DATA_Figure2_zone_year_mean_annual_RAI_v3.csv")
)

readr::write_csv(
  fig3_df,
  file.path(out_dir, "DATA_Figure3_main_zone_specific_slopes_v3.csv")
)

readr::write_csv(
  fig4_zone_df,
  file.path(out_dir, "DATA_Figure4_robustness_zone_based_slopes_v3.csv")
)

readr::write_csv(
  figS1_df,
  file.path(out_dir, "DATA_FigureS1_altitude_quintile_slopes_v3.csv")
)

# ============================================================
# 10) Console summary
# ============================================================

message("\nDone: manuscript figures created.")
message("Figure output folder: ", out_dir)

message("\nMain figures:")
message("- Figure2_zone_year_mean_annual_RAI_v3.png / .pdf")
message("- Figure3_main_zone_specific_slopes_annual_RAI_v3.png / .pdf")
message("- Figure4_robustness_zone_based_slope_comparison_v3.png / .pdf")

message("\nSupplementary / diagnostic figures:")
message("- Figure2_zone_year_mean_annual_RAI_log1p_diagnostic_v3.png / .pdf")
message("- Figure3_main_zone_specific_slopes_annual_RAI_compact_v3.png / .pdf")
message("- FigureS1_altitude_quintile_slope_sensitivity_v3.png / .pdf")
message("- FigureS2_primary_zone_vs_altitude_quintile_slopes_v3.png / .pdf")

# ============================================================
# End of script
# ============================================================
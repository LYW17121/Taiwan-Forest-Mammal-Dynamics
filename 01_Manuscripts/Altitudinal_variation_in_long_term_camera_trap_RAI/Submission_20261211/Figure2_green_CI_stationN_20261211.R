# ============================================================
# Figure 2 / Scientific Reports / 2026-12-11
# Five species x five altitudinal zones, using real station-year RAI.
#
# Lines: log( mean(RAI across stations) + 1 ), by zone/year.
# Circles: area mapped to number of eligible camera stations; alpha = 0.65.
# Whiskers: 95% nonparametric bootstrap percentile CI for the
#           station-level mean RAI, transformed by log1p AFTER summary.
#
# This is a descriptive plot, NOT fitted model trends or model CI.
# It uses the ORIGINAL 2016-2023 species-effort, >=9-month dataset.
# Outputs: color/greyscale PNG and vector PDF; figure-data CSV.
# ============================================================

packages <- c('ggplot2', 'dplyr', 'readr', 'tibble', 'patchwork')
need <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(need)) install.packages(need)
invisible(lapply(packages, library, character.only = TRUE))

# ---- 1. File paths --------------------------------------------------
# The supplied figure-data CSV reproduces the preview exactly.
# If it is unavailable, the script recomputes it from annual station-year data.
# Update `project_dir` if your Google Drive is not mounted as G:/My Drive.
project_dir <- 'G:/My Drive/R/R_2023-thesis/herbOI2015-2024'
annual_path <- file.path(project_dir, 'animal_RAI_v3_from_raw_xlsx',
                         'annual_station_year_outputs_v3',
                         'animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3.csv')

# Running from RStudio: set the working directory to the folder containing
# this script and the downloaded Fig2_new_green_20261211_figure_data.csv.
figure_data_path <- 'Fig2_new_green_20261211_figure_data.csv'
out_dir <- 'Figure2_20261211_outputs'
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 2. Source-data summary ----------------------------------------
if (file.exists(figure_data_path)) {
  fig2 <- readr::read_csv(figure_data_path, show_col_types = FALSE)
  message('Using supplied figure-data CSV: ', figure_data_path)
} else {
  annual_candidates <- c(annual_path,
      'animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3.csv',
      'animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3(1).csv')
  present <- annual_candidates[file.exists(annual_candidates)]
  if (length(present) == 0L) stop('Input not found. Put the supplied figure-data CSV next to the script, or set annual_path.')
  dat <- readr::read_csv(present[[1]], show_col_types = FALSE)
  required <- c('species','Zone','year','CID','annual_RAI')
  if (!all(required %in% names(dat))) stop('Missing input columns: ', paste(setdiff(required,names(dat)),collapse=', '))
  dat <- dat %>% dplyr::filter(year >= 2016, year <= 2023,
                               !is.na(annual_RAI), annual_RAI >= 0)
  if (anyDuplicated(dat[c('species','CID','year')])) stop('Duplicate species-station-year records; review input.')

  # Bootstrap at the camera-station level WITHIN each species x zone x year.
  # Replicates are per-year station resamples, not longitudinal-block bootstrap.
  set.seed(20261211)
  B <- 2500L
  fig2 <- dat %>%
    dplyr::group_by(species, Zone, year) %>%
    dplyr::group_modify(~{
      x <- as.numeric(.x$annual_RAI)
      n <- length(x)
      if (n < 2L) stop('Cannot estimate station bootstrap CI when n < 2.')
      boot_matrix <- matrix(sample(x, size = n*B, replace = TRUE),
                            nrow = n, ncol = B)
      means <- colMeans(boot_matrix)
      ends <- as.numeric(stats::quantile(means, probs = c(0.025,0.975), names = FALSE))
      mu <- mean(x)
      tibble::tibble(n_station = n, mean_annual_RAI = mu,
                     ci95_low_RAI = ends[1], ci95_high_RAI = ends[2],
                     log1p_mean_RAI = log1p(mu),
                     log1p_ci95_low = log1p(ends[1]),
                     log1p_ci95_high = log1p(ends[2]))
    }) %>% dplyr::ungroup()
  readr::write_csv(fig2, file.path(out_dir,'Fig2_new_green_20261211_figure_data_recomputed.csv'))
}

needed <- c('species','Zone','year','n_station','log1p_mean_RAI','log1p_ci95_low','log1p_ci95_high')
if (!all(needed %in% names(fig2))) stop('Figure summary missing columns: ',paste(setdiff(needed,names(fig2)),collapse=', '))
stopifnot(nrow(fig2) == 190L)

# ---- 3. Colors and labels ------------------------------------------
zone_levels <- c('E1','E2','E3','E4','E5')
species_levels <- c('Sambar','Muntjac','Serow','Macaque','WildBoar')
species_labels <- c(Sambar='Sambar deer',Muntjac="Reeves's muntjac",
                    Serow='Formosan serow',Macaque='Formosan macaque',
                    WildBoar='Wild boar')
zone_labels <- c(E1='E1  <300 m', E2='E2  300–<800 m',
                 E3='E3  800–<1,200 m', E4='E4  1,200–<2,000 m',
                 E5='E5  ≥2,000 m')
colors_green <- c(E1='#A8D8A2', E2='#76B97C', E3='#43955E',
                  E4='#216C48', E5='#0C3B2E')
colors_gray <- c(E1='#C4C4C4', E2='#A4A4A4', E3='#7F7F7F',
                 E4='#595959', E5='#303030')
fig2 <- fig2 %>% mutate(species=factor(species,levels=species_levels),
                        Zone=factor(Zone,levels=zone_levels),
                        year=as.integer(year), n_station=as.numeric(n_station))

# ---- 4. Plot --------------------------------------------------------
base_theme <- function() {
  theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour='#E8E9E8',linewidth=.3),
          plot.title = element_text(size=11,face='bold',hjust=.5,
                                    margin=margin(b=10)),
          axis.text.x=element_text(angle=45,hjust=1,size=8),
          axis.text.y=element_text(size=9),
          axis.title=element_blank(),
          legend.position='none',
          plot.margin = margin(8,12,8,8))
}

panel_plot <- function(sp, palette) {
  d <- fig2 %>% filter(species == sp)
  ggplot(d,aes(x=year,y=log1p_mean_RAI,group=Zone,colour=Zone)) +
    geom_errorbar(aes(ymin=log1p_ci95_low,ymax=log1p_ci95_high),
                  linewidth=.32,width=.07,alpha=.38) +
    geom_line(linewidth=.68) +
    geom_point(aes(size=n_station),alpha=.64) +
    scale_colour_manual(values=palette,drop=FALSE) +
    scale_size_area(max_size=4.6,limits=c(0,80)) +
    scale_x_continuous(breaks=2016:2023,limits=c(2015.65,2023.35)) +
    labs(title=species_labels[[sp]]) +
    base_theme() +
    (if (sp %in% c('Sambar','WildBoar')) expand_limits(y=0) else NULL)
}

legend_plot <- function(palette) {
  legend_df <- tibble::tibble(Zone=factor(zone_levels,levels=zone_levels),
                              y=seq(.79,.41,by=-.095),
                              label=unname(zone_labels[zone_levels]))
  n_df <- tibble::tibble(x=c(.11,.34,.57,.80),n=c(5,20,50,75),y=.19)
  ggplot() +
    annotate('text',x=.04,y=.91,label='Elevation band',hjust=0,
             fontface='bold',size=4) +
    geom_segment(data=legend_df,aes(x=.055,xend=.155,y=y,yend=y,colour=Zone),linewidth=1) +
    geom_point(data=legend_df,aes(x=.105,y=y,colour=Zone),alpha=.65,size=3) +
    geom_text(data=legend_df,aes(x=.21,y=y,label=label),hjust=0,size=3.1) +
    annotate('text',x=.04,y=.31,label='Valid camera stations',hjust=0,
             fontface='bold',size=3.8) +
    geom_point(data=n_df,aes(x=x,y=y,size=n),colour='#718575',alpha=.55) +
    geom_text(data=n_df,aes(x=x,y=.075,label=n),size=2.9) +
    annotate('text',x=.04,y=.01,label='Whiskers: 95% station-bootstrap CI',
             hjust=0,size=2.9,colour='#555555') +
    scale_colour_manual(values=palette) +
    scale_size_area(max_size=4.6,limits=c(0,80)) +
    scale_x_continuous(limits=c(0,1),expand=c(0,0)) +
    scale_y_continuous(limits=c(0,1),expand=c(0,0)) +
    theme_void() + theme(legend.position='none',plot.margin=margin(8,12,8,8))
}

make_figure <- function(palette, name) {
  panels <- lapply(species_levels, panel_plot, palette=palette)
  panels[[6]] <- legend_plot(palette)
  combined <- patchwork::wrap_plots(panels,ncol=2) +
    patchwork::plot_annotation(
      caption='Vertical axis: log(zonal mean annual RAI + 1). Bars depict descriptive station-bootstrap uncertainty, not fitted-model CI.',
      theme=theme(plot.caption=element_text(hjust=.5,size=8,colour='#555555'))
    )
  png_file <- file.path(out_dir,paste0('Figure2_green_CI_stationN_',name,'_20261211.png'))
  pdf_file <- file.path(out_dir,paste0('Figure2_green_CI_stationN_',name,'_20261211.pdf'))
  ggsave(png_file,combined,width=12,height=11,units='in',dpi=300,bg='white')
  pdf_device <- if (capabilities('cairo')) grDevices::cairo_pdf else 'pdf'
  ggsave(pdf_file,combined,width=12,height=11,units='in',device=pdf_device,bg='white')
  message('Saved ',png_file,' and ',pdf_file)
}
make_figure(colors_green,'color')
make_figure(colors_gray,'grayscale')

# Note: There are NO eligible E5 stations in 2016-2017; no lines are drawn then.

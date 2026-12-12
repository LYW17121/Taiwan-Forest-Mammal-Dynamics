# =============================================================================
# Scientific Reports / one-click R validation suite / 2026-12-12
#
# A. Refit 5 species x 2 random-effect structures (lmerTest + emmeans)
# B. Reproduce Fig. 2A from the ORIGINAL station-year annual RAI CSV,
#    including 2,500 within-year/zone station-bootstrap CIs (ggplot2)
# C. Replicate station-cluster bootstrap of annual slopes (Sambar, WildBoar;
#    250 samples/species). Entire station time series resampled by elevation.
#
# RUN ALL: Open this single script in RStudio, click Source (or source(...)).
# No prior objects, precomputed Python figures, or other scripts are required.
# No modification of original data, model outputs, manuscript or GitHub.
#
# IMPORTANT: prepared for R, but cannot be executed in this authoring
# environment; verify the outputs in YOUR installed R before publication.
# =============================================================================

options(stringsAsFactors = FALSE)

# ---- SETTINGS YOU MAY EDIT -----------------------------------------------
base_dir <- "G:/My Drive/R/R_2023-thesis/herbOI2015-2024"  # from previous thesis R scripts
input_override <- NA_character_    # Or full CSV path, e.g. "D:/data/annual_RAI.csv"
output_override <- NA_character_   # Optional full output folder path

RUN_RANDOM_SLOPES <- TRUE
RUN_FIGURE_2 <- TRUE
RUN_STATION_CLUSTER_BOOTSTRAP <- TRUE  # third validation: 250 fits each for 2 species

B_FIG2 <- 2500L
B_CLUSTER <- 250L
FIG2_POINT_RANGE_MM <- c(2.6, 4.8)  # larger-circle Fig. 2 A; visually verify
ALLOW_FILE_PICKER <- TRUE             # if Drive CSV is not found, select it once

# ---- Packages ------------------------------------------------------------
packages <- c("readr", "dplyr", "tibble", "lme4", "lmerTest", "emmeans",
              "ggplot2", "patchwork")
missing_pkg <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkg)) {
  stop("Required packages missing. Run in R Console:\ninstall.packages(c(",
       paste(sprintf('"%s"', missing_pkg), collapse = ", "), "))",
       call. = FALSE)
}

# Keep the same degrees-of-freedom method used in the thesis' original R model.
emmeans::emm_options(lmerTest.limit = 10000, pbkrtest.limit = 10000)

species_order <- c("Sambar", "Muntjac", "Serow", "Macaque", "WildBoar")
zone_order <- paste0("E", 1:5)
input_name <- "animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3.csv"
input_name_alt <- "animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3(1).csv"

# ---- One-time path discovery ---------------------------------------------
# Matches 02_build_annual_RAI_station_year_v3.R and
# 03_model_annual_RAI_trends_v3.R: `base_dir/animal_RAI_v3_from_raw_xlsx/...`
annual_dir <- file.path(base_dir, "animal_RAI_v3_from_raw_xlsx",
                        "annual_station_year_outputs_v3")

# Source directory when using RStudio Source / Rscript; getwd() for console.
script_path <- NA_character_
frames <- sys.frames()
if (length(frames)) {
  for (j in rev(seq_along(frames))) {
    ofile <- frames[[j]]$ofile
    if (is.character(ofile) && length(ofile) == 1L && file.exists(ofile)) {
      script_path <- normalizePath(ofile, winslash = "/", mustWork = TRUE)
      break
    }
  }
}
if (is.na(script_path)) {
  arg_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg_file)) {
    p <- sub("^--file=", "", arg_file[1])
    if (file.exists(p)) script_path <- normalizePath(p, winslash = "/", mustWork = TRUE)
  }
}
script_dir <- if (is.na(script_path)) getwd() else dirname(script_path)

candidates <- c(
  input_override,
  file.path(annual_dir, input_name),
  file.path(annual_dir, input_name_alt),
  file.path(script_dir, input_name),
  file.path(script_dir, input_name_alt),
  file.path(getwd(), input_name),
  file.path(getwd(), input_name_alt),
  file.path(base_dir, input_name),
  file.path(base_dir, input_name_alt)
)
candidates <- unique(candidates[!is.na(candidates) & nzchar(candidates)])
found <- candidates[file.exists(candidates)]
if (length(found) > 0L) {
  input_path <- normalizePath(found[1], winslash = "/", mustWork = TRUE)
} else if (interactive() && ALLOW_FILE_PICKER) {
  message("Input CSV not found at the old Drive path or beside this script. Choose it once.")
  input_path <- file.choose()
} else {
  stop("Original CSV not found. Edit `input_override` near the script top.\n",
       "Expected Drive location: ", file.path(annual_dir, input_name), call. = FALSE)
}
if (!file.exists(input_path)) stop("Selected file does not exist: ", input_path)

if (!is.na(output_override) && nzchar(output_override)) {
  out_dir <- output_override
} else if (dir.exists(file.path(base_dir, "animal_RAI_v3_from_raw_xlsx"))) {
  out_dir <- file.path(base_dir, "animal_RAI_v3_from_raw_xlsx",
                       "model_outputs_v3", "R_validation_20261212")
} else {
  out_dir <- file.path(script_dir, "R_validation_outputs_20261212")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(out_dir)) stop("Cannot create output directory: ", out_dir)

message("\n===== INPUT =====\n", input_path,
        "\n===== OUTPUT =====\n", normalizePath(out_dir, winslash = "/"), "\n")

# ---- Validate once, reuse for ALL analyses -------------------------------
raw <- readr::read_csv(input_path, show_col_types = FALSE)
needed <- c("species", "Zone", "year", "CID", "annual_RAI")
if (!all(needed %in% names(raw))) {
  stop("Missing required columns: ", paste(setdiff(needed, names(raw)), collapse = ", "))
}
raw <- dplyr::filter(raw, year >= 2016, year <= 2023)
raw <- dplyr::mutate(raw,
  species = as.character(species),
  Zone = as.character(Zone),
  CID = as.character(CID),
  year = as.integer(year),
  annual_RAI = as.numeric(annual_RAI)
)
if (nrow(raw) != 7265L) {
  stop("Wrong dataset/settings: expected 7,265 station-year-species rows, found ", nrow(raw))
}
if (anyNA(raw[needed]) || any(!is.finite(raw$annual_RAI)) || any(raw$annual_RAI < 0)) {
  stop("Essential fields contain NA/nonfinite/negative values")
}
if (anyDuplicated(raw[c("species", "CID", "year")])) {
  stop("Duplicate species–CID–year records detected")
}
if (!setequal(unique(raw$species), species_order) ||
    !setequal(unique(raw$Zone), zone_order)) {
  stop("Species or elevation labels differ from original m9 dataset")
}
for (sp in species_order) {
  this <- raw[raw$species == sp, , drop = FALSE]
  if (nrow(this) != 1453L || length(unique(this$CID)) != 298L) {
    stop("Wrong n/number of stations for species: ", sp)
  }
}
# Important: paper's original model uses year_c = year - first observed year.
raw$Zone <- factor(raw$Zone, levels = zone_order)
raw$CID <- factor(raw$CID)
raw$year_c <- raw$year - 2016L
raw$year_mid <- raw$year - 2019.5
raw$y <- log1p(raw$annual_RAI)
stopifnot(all(is.finite(raw$y)))

# Output data provenance; do not copy original data into public repositories.
writeLines(c(
  paste("Input:", input_path),
  paste("MD5:", as.character(tools::md5sum(input_path))),
  paste("Original rows:", nrow(raw)),
  paste("Distinct stations:", length(unique(raw$CID))),
  "Period: 2016–2023", "Filter: main5 / speciesEffort / m9",
  "Response: log(annual_RAI + 1)"
), file.path(out_dir, "data_provenance.txt"))

analysis_issues <- character()

# =============================================================================
# PART 1 / random intercept vs random intercept + station-specific time slope
# =============================================================================
if (RUN_RANDOM_SLOPES) {
  message("\n===== PART 1 / RANDOM-SLOPE MODEL COMPARISON =====")
  ctrl <- lme4::lmerControl(optimizer = "bobyqa",
                            optCtrl = list(maxfun = 200000))
  models_all <- list()
  slopes_all <- list()
  errors_all <- list()
  models_for_rds <- list()

  for (sp in species_order) {
    d <- droplevels(raw[raw$species == sp, , drop = FALSE])
    for (setting in c("random_intercept", "random_intercept_slope")) {
      # Fixed predictor matches the original script. The centred year_mid in
      # the random term improves numerical stability without changing the
      # fitted model class (an unstructured intercept–slope covariance).
      form <- if (setting == "random_intercept") {
        y ~ year_c * Zone + (1 | CID)
      } else {
        y ~ year_c * Zone + (1 + year_mid | CID)
      }
      warnings <- character()
      fit <- tryCatch(
        withCallingHandlers(
          lmerTest::lmer(form, data = d, REML = FALSE, control = ctrl),
          warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
          }), error = function(e) e)

      if (inherits(fit, "error")) {
        errors_all[[length(errors_all) + 1L]] <- data.frame(
          species = sp, model = setting, error = conditionMessage(fit),
          warnings = paste(unique(warnings), collapse = " | "))
        message("FIT FAILED: ", sp, " / ", setting)
        next
      }
      test <- tryCatch(as.data.frame(stats::anova(fit, type = 3,
                                ddf = "Satterthwaite")), error = function(e) e)
      if (inherits(test, "error")) {
        errors_all[[length(errors_all) + 1L]] <- data.frame(
          species = sp, model = setting,
          error = paste("Type III test failed:", conditionMessage(test)),
          warnings = paste(unique(warnings), collapse = " | "))
        next
      }
      row <- which(rownames(test) %in% c("year_c:Zone", "Zone:year_c"))
      if (length(row) != 1L) stop("Missing interaction term for ", sp, " / ", setting)
      test <- test[row, , drop = FALSE]

      # Conditional residual correlation for immediately adjacent YEAR pairs.
      lag_d <- data.frame(CID = d$CID, year = d$year,
                          resid = as.numeric(stats::residuals(fit)))
      lag_d <- dplyr::arrange(lag_d, CID, year)
      lag_d <- dplyr::group_by(lag_d, CID)
      lag_d <- dplyr::mutate(lag_d, py = dplyr::lag(year),
                             pr = dplyr::lag(resid))
      lag_d <- dplyr::ungroup(lag_d)
      pairs <- dplyr::filter(lag_d, year - py == 1)
      lag1 <- if (nrow(pairs) >= 5L) stats::cor(pairs$pr, pairs$resid) else NA_real_

      models_all[[length(models_all) + 1L]] <- data.frame(
        species = sp, model = setting, n_obs = stats::nobs(fit),
        n_stations = length(unique(d$CID)), REML = FALSE,
        AIC = stats::AIC(fit), logLik = as.numeric(stats::logLik(fit)),
        singular = lme4::isSingular(fit, tol = 1e-4),
        TypeIII_F = as.numeric(test[["F value"]]),
        df_num = as.numeric(test[["NumDF"]]),
        df_den = as.numeric(test[["DenDF"]]),
        TypeIII_p = as.numeric(test[["Pr(>F)"]]),
        residual_lag1_r = lag1, adjacent_year_pairs = nrow(pairs),
        optimizer_warnings = paste(unique(warnings), collapse = " | "))

      tr <- tryCatch(
        emmeans::emtrends(fit, specs = "Zone", var = "year_c",
                         lmer.df = "satterthwaite"), error = function(e) e)
      if (inherits(tr, "error")) {
        errors_all[[length(errors_all) + 1L]] <- data.frame(
          species = sp, model = setting,
          error = paste("emtrends failed:", conditionMessage(tr)),
          warnings = paste(unique(warnings), collapse = " | "))
        next
      }
      sl <- as.data.frame(summary(tr, infer = c(TRUE, TRUE), level = 0.95))
      if (!all(c("Zone", "year_c.trend", "SE", "df", "lower.CL",
                 "upper.CL", "p.value") %in% names(sl))) {
        stop("Unexpected emtrends columns for ", sp, " / ", setting,
             ": ", paste(names(sl), collapse = ", "))
      }
      if (nrow(sl) != 5L) stop("Expected 5 zone slopes for ", sp)
      slopes_all[[length(slopes_all) + 1L]] <- data.frame(
        species = sp, model = setting, Zone = as.character(sl$Zone),
        beta = sl$year_c.trend, SE = sl$SE, df = sl$df,
        ci_low = sl$lower.CL, ci_high = sl$upper.CL,
        slope_p = sl$p.value,
        annual_change_RAIplus1_pct = 100 * expm1(sl$year_c.trend),
        singular = lme4::isSingular(fit, tol = 1e-4))
      models_for_rds[[paste(sp, setting, sep = "_")]] <- fit
      message(sprintf("%s / %s : Type III p = %.4g ; singular = %s",
                      sp, setting, as.numeric(test[["Pr(>F)"]]),
                      lme4::isSingular(fit, tol = 1e-4)))
    }
  }

  if (length(models_all)) {
    mod_out <- dplyr::bind_rows(models_all)
    readr::write_csv(mod_out, file.path(out_dir, "random_slope_model_comparison_R.csv"))
  }
  if (length(slopes_all)) {
    slope_out <- dplyr::bind_rows(slopes_all)
    readr::write_csv(slope_out, file.path(out_dir, "random_slope_zone_slopes_R.csv"))
  }
  if (length(errors_all)) {
    readr::write_csv(dplyr::bind_rows(errors_all),
                     file.path(out_dir, "random_slope_model_errors_R.csv"))
  }
  # RDS is local/private; useful for future R verification, do not upload
  # if data governance forbids the derived station-level model objects.
  if (length(models_for_rds)) {
    saveRDS(models_for_rds, file.path(out_dir, "fitted_models_validation_only.rds"))
  }
  if (length(models_all) != 10L || length(slopes_all) != 10L) {
    analysis_issues <- c(analysis_issues, "PART 1 incomplete: not all 10 models/slopes succeeded")
  }
  if (length(models_all) == 10L && any(mod_out$singular)) {
    analysis_issues <- c(analysis_issues,
                         "PART 1 contains singular fits; interpret random effects cautiously")
  }
}

# =============================================================================
# PART 2 / Fig. 2A (raw annual data -> station-bootstrap -> publication image)
# =============================================================================
if (RUN_FIGURE_2) {
  message("\n===== PART 2 / FIGURE 2A =====")
  set.seed(20261211L)
  grouped <- dplyr::group_by(raw, species, Zone, year)
  fig2 <- dplyr::group_modify(grouped, ~ {
    x <- as.numeric(.x$annual_RAI)
    n <- length(x)
    if (n < 2L) stop("Figure 2 cell has fewer than 2 stations")
    # Rebuild CIs independently; NEVER read Python-precomputed Fig 2 data.
    boot_matrix <- matrix(sample(x, size = n * B_FIG2, replace = TRUE),
                          nrow = n, ncol = B_FIG2)
    means <- colMeans(boot_matrix)
    qs <- as.numeric(stats::quantile(means, probs = c(0.025, 0.975),
                                    names = FALSE))
    tibble::tibble(
      n_station = n, mean_annual_RAI = mean(x),
      ci95_low_RAI = qs[1], ci95_high_RAI = qs[2],
      log1p_mean_RAI = log1p(mean(x)),
      log1p_ci95_low = log1p(qs[1]), log1p_ci95_high = log1p(qs[2]))
  })
  fig2 <- dplyr::ungroup(fig2)
  if (nrow(fig2) != 190L) stop("Fig2 expected 190 cells, got ", nrow(fig2))
  if (any(!is.finite(fig2$log1p_mean_RAI))) stop("Fig2 invalid means")
  readr::write_csv(fig2, file.path(out_dir, "Figure2_A_recomputed_R.csv"))

  fig2$species <- factor(fig2$species, levels = species_order)
  fig2$Zone <- factor(fig2$Zone, levels = zone_order)
  fig2$year <- as.integer(fig2$year)

  labels_sp <- c(Sambar = "Sambar deer", Muntjac = "Reeves's muntjac",
                 Serow = "Formosan serow", Macaque = "Formosan macaque",
                 WildBoar = "Wild boar")
  labels_zone <- c(E1 = "E1  <300 m", E2 = "E2  300–<800 m",
                   E3 = "E3  800–<1,200 m", E4 = "E4  1,200–<2,000 m",
                   E5 = "E5  ≥2,000 m")
  greens <- c(E1 = "#A8D8A2", E2 = "#76B97C", E3 = "#43955E",
              E4 = "#216C48", E5 = "#0C3B2E")
  grays <- c(E1 = "#C4C4C4", E2 = "#A4A4A4", E3 = "#7F7F7F",
             E4 = "#595959", E5 = "#303030")

  plot_theme <- function() {
    ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major = ggplot2::element_line(colour = "#E8E9E8", linewidth = .3),
        plot.title = ggplot2::element_text(size = 11, face = "bold", hjust = .5,
                                           margin = ggplot2::margin(b = 10)),
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = ggplot2::element_text(size = 9),
        axis.title = ggplot2::element_blank(), legend.position = "none",
        plot.margin = ggplot2::margin(8, 12, 8, 8))
  }
  one_panel <- function(sp, palette) {
    d <- dplyr::filter(fig2, species == sp)
    p <- ggplot2::ggplot(d, ggplot2::aes(x = year, y = log1p_mean_RAI,
                                       group = Zone, colour = Zone)) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = log1p_ci95_low,
                                         ymax = log1p_ci95_high),
                             linewidth = .32, width = .07, alpha = .32) +
      ggplot2::geom_line(linewidth = .68) +
      ggplot2::geom_point(ggplot2::aes(size = n_station), alpha = .60) +
      ggplot2::scale_colour_manual(values = palette, drop = FALSE) +
      ggplot2::scale_size_continuous(range = FIG2_POINT_RANGE_MM,
                                     limits = c(3, 80)) +
      ggplot2::scale_x_continuous(breaks = 2016:2023,
                                  limits = c(2015.65, 2023.35)) +
      ggplot2::labs(title = labels_sp[[sp]]) + plot_theme()
    if (sp %in% c("Sambar", "WildBoar")) p <- p + ggplot2::expand_limits(y = 0)
    p
  }
  one_legend <- function(palette) {
    leg_z <- tibble::tibble(Zone = factor(zone_order, levels = zone_order),
                            y = seq(.79, .41, by = -.095),
                            label = unname(labels_zone[zone_order]))
    leg_n <- tibble::tibble(x = c(.11, .34, .57, .80),
                            n = c(5, 20, 50, 75), y = .19)
    ggplot2::ggplot() +
      ggplot2::annotate("text", x = .04, y = .91, label = "Elevation band",
                        hjust = 0, fontface = "bold", size = 4) +
      ggplot2::geom_segment(data = leg_z, ggplot2::aes(x = .055, xend = .155,
                         y = y, yend = y, colour = Zone), linewidth = 1) +
      ggplot2::geom_point(data = leg_z, ggplot2::aes(x = .105, y = y,
                         colour = Zone), size = 3, alpha = .60) +
      ggplot2::geom_text(data = leg_z,
                         ggplot2::aes(x = .21, y = y, label = label),
                         hjust = 0, size = 3.1) +
      ggplot2::annotate("text", x = .04, y = .31, label = "Valid camera stations",
                        hjust = 0, fontface = "bold", size = 3.8) +
      ggplot2::geom_point(data = leg_n, ggplot2::aes(x = x, y = y, size = n),
                          colour = "#718575", alpha = .55) +
      ggplot2::geom_text(data = leg_n,
                         ggplot2::aes(x = x, y = .075, label = n), size = 2.9) +
      ggplot2::annotate("text", x = .04, y = .01,
                        label = "Whiskers: 95% station-bootstrap CI",
                        hjust = 0, size = 2.9, colour = "#555555") +
      ggplot2::scale_colour_manual(values = palette) +
      ggplot2::scale_size_continuous(range = FIG2_POINT_RANGE_MM,
                                     limits = c(3, 80)) +
      ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
      ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
      ggplot2::theme_void() +
      ggplot2::theme(legend.position = "none",
                     plot.margin = ggplot2::margin(8, 12, 8, 8))
  }
  save_fig2 <- function(palette, label) {
    p_list <- lapply(species_order, one_panel, palette = palette)
    p_list[[6]] <- one_legend(palette)
    plot <- patchwork::wrap_plots(p_list, ncol = 2) +
      patchwork::plot_annotation(
        caption = "Vertical axis: log(zonal mean annual RAI + 1). Whiskers: descriptive station-bootstrap CI, not model CI.",
        theme = ggplot2::theme(plot.caption = ggplot2::element_text(
          size = 8, colour = "#555555", hjust = .5)))
    ggplot2::ggsave(file.path(out_dir, paste0("Figure2_A_", label, "_R.png")),
                    plot, width = 12, height = 11, units = "in", dpi = 300,
                    bg = "white")
    ggplot2::ggsave(file.path(out_dir, paste0("Figure2_A_", label, "_R.pdf")),
                    plot, width = 12, height = 11, units = "in",
                    device = if (capabilities("cairo")) grDevices::cairo_pdf else "pdf",
                    bg = "white")
  }
  save_fig2(greens, "color")
  save_fig2(grays, "grayscale")
  message("Figure 2A outputs written (color and grayscale PNG/PDF + CSV).")
}

# =============================================================================
# PART 3 / resample COMPLETE station time series within elevation zones
# =============================================================================
if (RUN_STATION_CLUSTER_BOOTSTRAP) {
  message("\n===== PART 3 / STATION-CLUSTER BOOTSTRAP =====")
  ctrl_boot <- lme4::lmerControl(optimizer = "bobyqa",
                                optCtrl = list(maxfun = 100000))
  all_reps <- list()
  boot_errors <- list()
  count_success <- stats::setNames(integer(2), c("Sambar", "WildBoar"))

  for (sp in c("Sambar", "WildBoar")) {
    d <- droplevels(raw[raw$species == sp, , drop = FALSE])
    # Blocks are full annual histories of one CID, not individual years.
    blocks <- split(d, as.character(d$CID), drop = TRUE)
    ids_by_zone <- lapply(zone_order, function(z) {
      unique(as.character(d$CID[d$Zone == z]))
    })
    names(ids_by_zone) <- zone_order
    if (any(lengths(ids_by_zone) == 0L)) stop("Missing station zone for ", sp)
    set.seed(if (sp == "Sambar") 20261210L else 20261939L)

    for (b in seq_len(B_CLUSTER)) {
      copies <- vector("list", length(blocks))
      k <- 0L
      for (z in zone_order) {
        picked <- sample(ids_by_zone[[z]], length(ids_by_zone[[z]]), replace = TRUE)
        for (id in picked) {
          k <- k + 1L
          block <- blocks[[id]]
          block$CID_boot <- as.character(k)  # new ID for repeated station draws
          copies[[k]] <- block
        }
      }
      boot <- dplyr::bind_rows(copies)
      boot$CID_boot <- factor(boot$CID_boot)

      warnings <- character()
      fit <- tryCatch(
        withCallingHandlers(
          lme4::lmer(y ~ year_c * Zone + (1 | CID_boot),
                     data = boot, REML = FALSE, control = ctrl_boot),
          warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
          }), error = function(e) e)
      if (inherits(fit, "error")) {
        boot_errors[[length(boot_errors) + 1L]] <- data.frame(
          species = sp, replicate = b, error = conditionMessage(fit),
          warnings = paste(unique(warnings), collapse = " | "))
        next
      }
      co <- lme4::fixef(fit)
      effects <- paste0("year_c:Zone", zone_order[-1L])
      if (!("year_c" %in% names(co)) || !all(effects %in% names(co))) {
        boot_errors[[length(boot_errors) + 1L]] <- data.frame(
          species = sp, replicate = b,
          error = "Fixed time slope or interaction coefficient missing",
          warnings = paste(unique(warnings), collapse = " | "))
        next
      }
      betas <- stats::setNames(numeric(5L), zone_order)
      for (z in zone_order) {
        betas[[z]] <- co[["year_c"]] +
          (if (z == "E1") 0 else co[[paste0("year_c:Zone", z)]])
      }
      if (any(!is.finite(betas))) {
        boot_errors[[length(boot_errors) + 1L]] <- data.frame(
          species = sp, replicate = b, error = "Non-finite slope",
          warnings = paste(unique(warnings), collapse = " | "))
        next
      }
      count_success[sp] <- count_success[sp] + 1L
      all_reps[[length(all_reps) + 1L]] <- data.frame(
        species = sp, replicate = b, as.list(betas),
        E4_minus_E1 = betas[["E4"]] - betas[["E1"]],
        singular = lme4::isSingular(fit, tol = 1e-4),
        warnings = paste(unique(warnings), collapse = " | "))
      if (b %% 25L == 0L) message(sp, ": ", b, "/", B_CLUSTER,
                                 " attempts; successful = ", count_success[[sp]])
    }
    message(sp, " final success = ", count_success[[sp]], "/", B_CLUSTER)
  }

  if (length(all_reps)) {
    rep_out <- dplyr::bind_rows(all_reps)
    readr::write_csv(rep_out,
                     file.path(out_dir, "station_cluster_bootstrap_replicates_R.csv"))
    sums <- list()
    for (sp in names(count_success)) {
      ds <- rep_out[rep_out$species == sp, , drop = FALSE]
      for (term in c(zone_order, "E4_minus_E1")) {
        vals <- ds[[term]]
        if (length(vals) == 0L) next
        sums[[length(sums) + 1L]] <- data.frame(
          species = sp, term = term, n_successful = length(vals),
          n_requested = B_CLUSTER, median = stats::median(vals),
          ci_low = unname(stats::quantile(vals, .025)),
          ci_high = unname(stats::quantile(vals, .975)),
          fraction_positive = mean(vals > 0))
      }
    }
    readr::write_csv(dplyr::bind_rows(sums),
                     file.path(out_dir, "station_cluster_bootstrap_CI_R.csv"))
  }
  if (length(boot_errors)) {
    readr::write_csv(dplyr::bind_rows(boot_errors),
                     file.path(out_dir, "station_cluster_bootstrap_errors_R.csv"))
  }
  if (any(count_success < B_CLUSTER)) {
    analysis_issues <- c(analysis_issues, paste(
      "PART 3 incomplete bootstraps:",
      paste(names(count_success), count_success, sep = "=", collapse = ", ")))
  }
}

# ---- Reproducibility + one-stop handover ---------------------------------
writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo_all_in_one.txt"))
summary_lines <- c(
  "SR R three-part validation – 2026-12-12",
  paste("Input:", input_path),
  paste("Output:", normalizePath(out_dir, winslash = "/", mustWork = TRUE)),
  paste("Part 1 random-slope models:", if (RUN_RANDOM_SLOPES) "RUN" else "SKIPPED"),
  paste("Part 2 Figure 2A:", if (RUN_FIGURE_2) "RUN" else "SKIPPED"),
  paste("Part 3 station-cluster bootstrap:",
        if (RUN_STATION_CLUSTER_BOOTSTRAP) "RUN" else "SKIPPED"),
  if (RUN_RANDOM_SLOPES && exists("mod_out")) paste("Successful model rows:", nrow(mod_out)),
  if (RUN_RANDOM_SLOPES && exists("slope_out")) paste("Successful slope rows:", nrow(slope_out)),
  if (RUN_FIGURE_2 && exists("fig2")) paste("Fig 2 cells:", nrow(fig2)),
  if (RUN_STATION_CLUSTER_BOOTSTRAP) paste("Bootstrap successes:",
                      paste(names(count_success), count_success, sep = "=", collapse = ", ")),
  if (!length(analysis_issues)) "STATUS: COMPUTATION FINISHED (manual scientific review still required)"
  else paste("CHECK REQUIRED:", paste(analysis_issues, collapse = " | ")),
  "All results must be reviewed before modifying the manuscript, GitHub, or data package."
)
writeLines(summary_lines, file.path(out_dir, "VALIDATION_SUMMARY.txt"))
cat("\n", paste(summary_lines, collapse = "\n"), "\n", sep = "")
if (length(analysis_issues)) warning("Some checks require review; see VALIDATION_SUMMARY.txt")

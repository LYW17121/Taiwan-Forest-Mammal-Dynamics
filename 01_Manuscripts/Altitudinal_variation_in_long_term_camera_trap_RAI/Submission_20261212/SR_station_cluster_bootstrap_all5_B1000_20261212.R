# =============================================================================
# Scientific Reports | all-five-species station-cluster bootstrap | 2026-12-12
# =============================================================================
# PURPOSE
#   Reproduce the station-level bootstrap used in the 2026-12-12 R validation,
#   now for ALL FIVE species and 1,000 resamples per species.
#
# WHAT IT DOES
#   - Resamples complete time series of camera stations (CID), WITH replacement,
#     separately within elevation bands (E1..E5).
#   - Fits the paper's original random-intercept model for every resample:
#         log(annual_RAI + 1) ~ year_c * Zone + (1 | CID_boot)
#     with year_c = year - 2016 and REML = FALSE.
#   - Stores five zone-specific annual slopes per resample and all 10 pairwise
#     slope differences, as well as failure/singularity/warning diagnostics.
#   - Computes percentile bootstrap 95% intervals from successful resamples.
#
# DOES NOT rerun Fig. 2, random-slope models, or change the original data.
# This is a random-INTERCEPT model station-bootstrap, not a bootstrap of the
# alternative random-slope model.
#
# RUN: Open in RStudio and click Source, or source('this_script.R').
# No Python output is used.
# =============================================================================

options(stringsAsFactors = FALSE)

# ---- Settings -------------------------------------------------------------
base_dir <- "G:/My Drive/R/R_2023-thesis/herbOI2015-2024"
input_override  <- NA_character_    # Set full CSV path only if necessary.
output_override <- NA_character_    # Optional destination folder.
ALLOW_FILE_PICKER <- TRUE
SKIP_COMPLETED_SPECIES <- TRUE       # Completed species are reused on rerun.
B_CLUSTER <- 1000L

species_order <- c("Sambar", "Muntjac", "Serow", "Macaque", "WildBoar")
zone_order <- paste0("E", 1:5)
seed_by_species <- c(Sambar = 20261210L,
                     Muntjac = 20261211L,
                     Serow = 20261212L,
                     Macaque = 20261213L,
                     WildBoar = 20261939L)

required <- c("readr", "dplyr", "lme4")
missing_pkg <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkg)) {
  stop("Missing R packages. Run install.packages(c(",
       paste(sprintf('"%s"', missing_pkg), collapse = ", "), "))",
       call. = FALSE)
}

# ---- Locate input: same Google Drive location as original thesis scripts ---
annual_dir <- file.path(base_dir, "animal_RAI_v3_from_raw_xlsx",
                        "annual_station_year_outputs_v3")
input_names <- c(
  "animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3.csv",
  "animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3(1).csv"
)

script_path <- NA_character_
for (f in rev(sys.frames())) {
  if (is.character(f$ofile) && length(f$ofile) == 1L && file.exists(f$ofile)) {
    script_path <- normalizePath(f$ofile, winslash = "/", mustWork = TRUE)
    break
  }
}
if (is.na(script_path)) {
  arg_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg_file)) {
    p <- sub("^--file=", "", arg_file[1])
    if (file.exists(p)) script_path <- normalizePath(p, winslash = "/")
  }
}
script_dir <- if (is.na(script_path)) getwd() else dirname(script_path)

candidates <- c(input_override,
                file.path(annual_dir, input_names),
                file.path(script_dir, input_names),
                file.path(getwd(), input_names),
                file.path(base_dir, input_names))
candidates <- unique(candidates[!is.na(candidates) & nzchar(candidates)])
found <- candidates[file.exists(candidates)]
if (length(found)) {
  input_path <- normalizePath(found[1], winslash = "/", mustWork = TRUE)
} else if (interactive() && ALLOW_FILE_PICKER) {
  message("Annual RAI CSV not found. Please choose the speciesEffort_m9_v3 CSV.")
  input_path <- file.choose()
} else {
  stop("Input CSV not found. Edit input_override at the top of this script.")
}

if (!is.na(output_override) && nzchar(output_override)) {
  out_dir <- output_override
} else if (dir.exists(file.path(base_dir, "animal_RAI_v3_from_raw_xlsx"))) {
  out_dir <- file.path(base_dir, "animal_RAI_v3_from_raw_xlsx",
                       "model_outputs_v3", "R_validation_bootstrap1000_all5_20261212")
} else {
  out_dir <- file.path(script_dir, "R_validation_bootstrap1000_all5_20261212")
}
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(out_dir)) stop("Could not create output directory: ", out_dir)

# ---- Load and validate EXACT input used in the prior validated analysis ----
raw <- readr::read_csv(input_path, show_col_types = FALSE)
needed <- c("species", "Zone", "CID", "year", "annual_RAI")
if (!all(needed %in% names(raw))) {
  stop("Missing input columns: ", paste(setdiff(needed, names(raw)), collapse = ", "))
}
raw <- dplyr::filter(raw, year >= 2016, year <= 2023)
raw <- dplyr::mutate(raw,
                     species = as.character(species),
                     Zone = as.character(Zone),
                     CID = as.character(CID),
                     year = as.integer(year),
                     annual_RAI = as.numeric(annual_RAI))
if (nrow(raw) != 7265L) stop("Expected 7,265 data rows; got ", nrow(raw))
if (anyNA(raw[needed]) || any(!is.finite(raw$annual_RAI)) ||
    any(raw$annual_RAI < 0)) stop("Input contains invalid/missing values")
if (anyDuplicated(raw[c("species", "CID", "year")])) {
  stop("Duplicated species-CID-year records")
}
if (!setequal(unique(raw$species), species_order) ||
    !setequal(unique(raw$Zone), zone_order)) {
  stop("Species/zone levels do not match the validated m9 dataset")
}
for (sp in species_order) {
  ds <- raw[raw$species == sp, , drop = FALSE]
  if (nrow(ds) != 1453L || length(unique(ds$CID)) != 298L) {
    stop("Expected 1,453 observations / 298 stations for ", sp)
  }
  n_zones_per_cid <- tapply(as.character(ds$Zone), ds$CID,
                             function(z) length(unique(z)))
  if (any(n_zones_per_cid != 1L)) stop("A station occurs in >1 zone: ", sp)
}
raw$Zone <- factor(raw$Zone, levels = zone_order)
raw$year_c <- raw$year - 2016L
raw$y <- log1p(raw$annual_RAI)
input_md5 <- unname(as.character(tools::md5sum(input_path)))

# When rerunning, never accidentally reuse earlier results from a DIFFERENT CSV.
provenance_path <- file.path(out_dir, "bootstrap_data_provenance.txt")
if (SKIP_COMPLETED_SPECIES && file.exists(provenance_path)) {
  previous <- readLines(provenance_path, warn = FALSE)
  prior_md5 <- sub("^Input MD5: ", "", grep("^Input MD5: ", previous, value = TRUE))
  if (length(prior_md5) != 1L || !identical(prior_md5, input_md5)) {
    stop("Output folder contains results from a different input CSV. Set a NEW output_override.")
  }
}
writeLines(c(
  "Scientific Reports | station-cluster bootstrap | 2026-12-12",
  paste("Input:", normalizePath(input_path, winslash = "/")),
  paste("Input MD5:", input_md5),
  "2016-2023; main5 / speciesEffort / m9; 7,265 records; 298 stations",
  "Model: log1p(annual_RAI) ~ year_c * Zone + (1 | CID_boot); REML=FALSE",
  "Resample: entire within-station annual history, stratified by Zone",
  paste("Bootstrap draws per species:", B_CLUSTER),
  "Confidence intervals: percentile 2.5%-97.5%; no multiple-testing adjustment"
), provenance_path)

message("INPUT:  ", normalizePath(input_path, winslash = "/"))
message("OUTPUT: ", normalizePath(out_dir, winslash = "/", mustWork = TRUE))
message("BOOTSTRAP: ", B_CLUSTER, " draws per species (", length(species_order), " species)")

# ---- Bootstrap -----------------------------------------------------------
ctrl <- lme4::lmerControl(optimizer = "bobyqa",
                          optCtrl = list(maxfun = 100000))
all_replicates <- vector("list", length(species_order))
all_errors <- list()
n_reused <- 0L

for (i_sp in seq_along(species_order)) {
  sp <- species_order[[i_sp]]
  species_csv <- file.path(out_dir, paste0("bootstrap_", sp, "_1000_replicates.csv"))

  # A completed species is left untouched if the script is run again.
  if (SKIP_COMPLETED_SPECIES && file.exists(species_csv)) {
    previous <- readr::read_csv(species_csv, show_col_types = FALSE)
    if (nrow(previous) == B_CLUSTER &&
        identical(sort(as.integer(previous$replicate)), seq_len(B_CLUSTER)) &&
        all(as.character(previous$species) == sp)) {
      all_replicates[[i_sp]] <- previous
      n_reused <- n_reused + 1L
      message("SKIP completed: ", sp, " (", B_CLUSTER, "/", B_CLUSTER, ")")
      next
    }
    message("Incomplete prior file for ", sp, "; recomputing species from seed.")
  }

  d <- raw[raw$species == sp, c("CID", "Zone", "year_c", "y"), drop = FALSE]
  d <- droplevels(d)
  blocks <- split(d, d$CID, drop = TRUE)
  ids_by_zone <- lapply(zone_order, function(z) {
    unique(as.character(d$CID[d$Zone == z]))
  })
  names(ids_by_zone) <- zone_order
  if (any(lengths(ids_by_zone) == 0L) ||
      sum(lengths(ids_by_zone)) != length(blocks)) {
    stop("Station-zone bootstrap blocks invalid for ", sp)
  }
  set.seed(unname(seed_by_species[[sp]]))
  rep_list <- vector("list", B_CLUSTER)
  err_list <- list()
  n_success <- 0L
  message("\n===== ", sp, " / ", B_CLUSTER, " cluster-resamples =====")

  for (b in seq_len(B_CLUSTER)) {
    # Resample IDs in each elevation band; preserve all years for each ID.
    station_copies <- vector("list", length(blocks))
    k <- 0L
    for (z in zone_order) {
      picks <- sample(ids_by_zone[[z]], size = length(ids_by_zone[[z]]),
                      replace = TRUE)
      for (id in picks) {
        k <- k + 1L
        copy <- blocks[[id]]
        copy$CID_boot <- as.character(k)  # distinct ID for every sampled copy
        station_copies[[k]] <- copy
      }
    }
    boot <- dplyr::bind_rows(station_copies)
    boot$CID_boot <- factor(boot$CID_boot)

    fit_warnings <- character()
    fit <- tryCatch(
      withCallingHandlers(
        lme4::lmer(y ~ year_c * Zone + (1 | CID_boot),
                   data = boot, REML = FALSE, control = ctrl),
        warning = function(w) {
          fit_warnings <<- c(fit_warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) e
    )
    if (inherits(fit, "error")) {
      err_list[[length(err_list) + 1L]] <- data.frame(
        species = sp, replicate = b, error = conditionMessage(fit),
        warnings = paste(unique(fit_warnings), collapse = " | "))
      next
    }
    co <- lme4::fixef(fit)
    required_coefs <- c("year_c", paste0("year_c:Zone", zone_order[-1]))
    if (!all(required_coefs %in% names(co))) {
      err_list[[length(err_list) + 1L]] <- data.frame(
        species = sp, replicate = b, error = "Missing time/interaction coefficient",
        warnings = paste(unique(fit_warnings), collapse = " | "))
      next
    }
    beta <- stats::setNames(numeric(length(zone_order)), zone_order)
    for (z in zone_order) {
      beta[z] <- unname(co["year_c"]) +
        if (z == "E1") 0 else unname(co[paste0("year_c:Zone", z)])
    }
    if (any(!is.finite(beta))) {
      err_list[[length(err_list) + 1L]] <- data.frame(
        species = sp, replicate = b, error = "Nonfinite zone slope",
        warnings = paste(unique(fit_warnings), collapse = " | "))
      next
    }

    n_success <- n_success + 1L
    rep_list[[b]] <- data.frame(
      species = sp, replicate = b,
      E1 = beta["E1"], E2 = beta["E2"], E3 = beta["E3"],
      E4 = beta["E4"], E5 = beta["E5"],
      E4_minus_E1 = unname(beta["E4"] - beta["E1"]),
      singular = lme4::isSingular(fit, tol = 1e-4),
      warnings = paste(unique(fit_warnings), collapse = " | ")
    )
    if (b %% 50L == 0L) {
      message(sp, ": ", b, "/", B_CLUSTER, "; successful = ", n_success)
    }
  }

  # Save each species immediately; if interrupted, completed species stay done.
  sp_reps <- dplyr::bind_rows(rep_list)
  if (nrow(sp_reps)) readr::write_csv(sp_reps, species_csv)
  all_replicates[[i_sp]] <- sp_reps
  species_error_csv <- file.path(out_dir, paste0("bootstrap_", sp, "_errors.csv"))
  if (length(err_list)) {
    err_df <- dplyr::bind_rows(err_list)
    readr::write_csv(err_df, species_error_csv)
    all_errors[[length(all_errors) + 1L]] <- err_df
  } else if (file.exists(species_error_csv)) {
    file.remove(species_error_csv)  # Clear errors from an earlier, incomplete attempt.
  }
  message(sp, " FINAL: ", nrow(sp_reps), "/", B_CLUSTER, " successful")
}

# ---- Complete outputs and percentile CI ----------------------------------
reps <- dplyr::bind_rows(all_replicates)
if (!nrow(reps)) stop("No successful bootstrap replications")
readr::write_csv(reps, file.path(out_dir,
                                "station_cluster_bootstrap_replicates_R_1000_all5.csv"))

# All 10 pairwise elevation-slope contrasts, generated from the same resamples.
pairs <- utils::combn(zone_order, 2, simplify = FALSE)
for (p in pairs) {
  lab <- paste(p[2], "minus", p[1], sep = "_")
  reps[[lab]] <- reps[[p[2]]] - reps[[p[1]]]
}

terms_to_summarise <- c(zone_order,
                        vapply(pairs, function(p) paste(p[2], "minus", p[1],
                                                       sep = "_"), character(1)))
summary_list <- list()
quality_list <- list()
for (sp in species_order) {
  ds <- reps[reps$species == sp, , drop = FALSE]
  if (!nrow(ds)) next
  quality_list[[length(quality_list) + 1L]] <- data.frame(
    species = sp,
    requested = B_CLUSTER,
    successful = nrow(ds),
    singular_count = sum(ds$singular),
    warning_count = sum(!is.na(ds$warnings) & nzchar(ds$warnings)),
    completed = nrow(ds) == B_CLUSTER &&
      identical(sort(as.integer(ds$replicate)), seq_len(B_CLUSTER)))
  for (term in terms_to_summarise) {
    vals <- as.numeric(ds[[term]])
    if (!length(vals)) next
    bounds <- unname(stats::quantile(vals, c(.025, .975), na.rm = FALSE))
    summary_list[[length(summary_list) + 1L]] <- data.frame(
      species = sp,
      term = term,
      n_successful = length(vals),
      n_requested = B_CLUSTER,
      median = stats::median(vals),
      mean = mean(vals),
      ci_low = bounds[1],
      ci_high = bounds[2],
      fraction_positive = mean(vals > 0))
  }
}
ci <- dplyr::bind_rows(summary_list)
qc <- dplyr::bind_rows(quality_list)
readr::write_csv(ci, file.path(out_dir,
                              "station_cluster_bootstrap_CI_R_1000_all5.csv"))
readr::write_csv(qc, file.path(out_dir,
                              "station_cluster_bootstrap_QC_R_1000_all5.csv"))
combined_error_csv <- file.path(out_dir,
                       "station_cluster_bootstrap_errors_R_1000_all5.csv")
if (length(all_errors)) {
  readr::write_csv(dplyr::bind_rows(all_errors), combined_error_csv)
} else if (file.exists(combined_error_csv)) {
  file.remove(combined_error_csv)
}

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo_bootstrap_R_1000_all5.txt"))
passed <- nrow(qc) == length(species_order) &&
  all(qc$completed) && all(qc$singular_count == 0) &&
  all(qc$warning_count == 0) && !length(all_errors)
summary_lines <- c(
  "SR all-five-species station-cluster bootstrap | 2026-12-12",
  paste("Input:", input_path),
  paste("Output:", normalizePath(out_dir, winslash = "/")),
  paste("Original rows:", nrow(raw)),
  paste("Resamples requested per species:", B_CLUSTER),
  paste("Previously completed species reused:", n_reused),
  paste("Total successful resamples:", nrow(reps)),
  paste("Zone/contrast confidence-interval rows:", nrow(ci)),
  apply(qc, 1, function(r) paste(r[["species"]], ": ", r[["successful"]],
                                 "/", r[["requested"]],
                                 "; singular=", r[["singular_count"]],
                                 "; warnings=", r[["warning_count"]], sep = "")),
  if (passed) "STATUS: ALL COMPUTATIONS COMPLETED WITHOUT SINGULAR FITS OR WARNINGS"
  else "STATUS: CHECK ERRORS / WARNINGS / INCOMPLETE SPECIES BEFORE USE",
  "All numerical conclusions still require scientific review before publication."
)
writeLines(summary_lines, file.path(out_dir, "VALIDATION_SUMMARY_bootstrap1000_all5.txt"))
cat("\n", paste(summary_lines, collapse = "\n"), "\n", sep = "")
if (!passed) warning("Some bootstrap checks need review; see QC/errors files.")

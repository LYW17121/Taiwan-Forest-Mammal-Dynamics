## ============================================================
## Build Species-Year-Zone (E1–E5) from v2 wide files (ALL species)
## + Plot AbsI (I_zone_all) facet by species
## - Robust CID detection even if readr repairs duplicate names (CID...3 etc.)
## - Robust month column detection even if duplicates exist (2023-01...99 etc.)
## - Month mapping rule: the 2nd occurrence of a base month is treated as next year
## - Continuity check for 2015-09 to 2024-07
## ============================================================

## ---- Packages ----
pkgs <- c("tidyverse", "readr", "stringr", "purrr")
invisible(lapply(pkgs, require, character.only = TRUE))

## ---- (Recommended) clean workspace to avoid using old objects ----
## Comment this out if you do not want to clear everything.
rm(list = ls())

## ---- Paths ----
## Set base_path to your local folder. Script will fallback to /mnt/data in ChatGPT env.
base_path <- "herbOI2015-2024"

species_files <- tibble::tribble(
  ~species,     ~file,
  "BlackBear",  "BlackBearOI2015-2024DBSCANv2.csv",
  "Goat",       "GoatOI2015-2024DBSCANv2.csv",
  "Macaque",    "MacaqueOI2015-2024DBSCANv2.csv",
  "Muntjac",    "MuntjacOI2015-2024DBSCANv2.csv",
  "Sambar",     "SambarOI2015-2024DBSCANv2.csv",
  "WildBoar",   "WildBoarOI2015-2024DBSCANv2.csv"
)

## =========================
## Helpers
## =========================

## Pick a column robustly:
## 1) exact match (case-insensitive)
## 2) starts-with match (case-insensitive)
pick_col_any <- function(nms, candidates){
  nms_low <- tolower(nms)
  cand_low <- tolower(candidates)
  
  hit_exact <- candidates[cand_low %in% nms_low]
  if (length(hit_exact) > 0) {
    return(nms[nms_low == tolower(hit_exact[1])][1])
  }
  
  ## startswith
  for (cand in candidates) {
    cand_l <- tolower(cand)
    idx <- which(stringr::str_starts(nms_low, cand_l))
    if (length(idx) > 0) return(nms[idx[1]])
  }
  
  NA_character_
}

## Detect month columns in v2 files:
## - allow readr repaired names: "2023-01...99"
detect_month_cols_v2 <- function(nms){
  nms[stringr::str_detect(nms, "^\\d{4}[-_.]\\d{2}")]
}

## Build month map:
## - Extract base "YYYY-MM" from column name
## - For the 2nd occurrence of the same base month, assign year+1, same month
build_month_map <- function(month_cols){
  tibble(col = month_cols) %>%
    mutate(
      ym_base = stringr::str_extract(col, "^\\d{4}[-_.]\\d{2}") %>%
        stringr::str_replace_all("[-_.]", "-"),
      y_base = as.integer(stringr::str_sub(ym_base, 1, 4)),
      m_base = as.integer(stringr::str_sub(ym_base, 6, 7))
    ) %>%
    group_by(ym_base) %>%
    mutate(occ = row_number()) %>%
    ungroup() %>%
    mutate(
      year  = y_base + (occ - 1),
      month = m_base,
      ym    = sprintf("%04d-%02d", year, month)
    ) %>%
    select(col, ym, year, month, ym_base, occ)
}

check_month_continuity <- function(month_map, start_ym = "2015-09", end_ym = "2024-07"){
  start <- as.Date(paste0(start_ym, "-01"))
  end   <- as.Date(paste0(end_ym, "-01"))
  exp_seq <- seq.Date(from = start, to = end, by = "month")
  exp_ym  <- format(exp_seq, "%Y-%m")
  
  got_ym  <- sort(unique(month_map$ym))
  missing <- setdiff(exp_ym, got_ym)
  extra   <- setdiff(got_ym, exp_ym)
  
  list(
    n_expected = length(exp_ym),
    n_got = length(got_ym),
    missing = missing,
    extra = extra
  )
}

## Core: read one v2 wide file -> monthly_long -> annual(CID-year) -> syz(species-year-zone)
build_syz_from_v2_wide <- function(species_label, file_path){
  
  wide_raw <- readr::read_csv(file_path, show_col_types = FALSE)
  
  ## Robust meta columns
  ## Note: some files contain duplicate "CID" columns repaired by readr => "CID...3", "CID...4"
  cid_col <- pick_col_any(names(wide_raw), c("CID","cid","相機","camera","CameraID","camera_id"))
  alt_col <- pick_col_any(names(wide_raw), c("ALT","alt","Elevation","elev","elevation","altitude"))
  
  if (is.na(cid_col) || is.na(alt_col)) {
    stop("Cannot find CID/ALT columns in: ", file_path, "\n",
         "Detected columns: ", paste(names(wide_raw), collapse = ", "))
  }
  
  month_cols <- detect_month_cols_v2(names(wide_raw))
  if (length(month_cols) == 0) stop("No YYYY-MM style month columns detected in: ", file_path)
  
  month_map <- build_month_map(month_cols)
  
  ## Continuity check
  cc <- check_month_continuity(month_map, "2015-09", "2024-07")
  cat("\n[CHECK] ", species_label, " month continuity\n", sep = "")
  cat("  expected months: ", cc$n_expected, "\n", sep = "")
  cat("  got months:      ", cc$n_got, "\n", sep = "")
  if (length(cc$missing) > 0) {
    cat("  MISSING (first 20): ", paste(head(cc$missing, 20), collapse = ", "), "\n", sep = "")
  } else {
    cat("  MISSING: none\n")
  }
  if (length(cc$extra) > 0) {
    cat("  EXTRA (first 20):   ", paste(head(cc$extra, 20), collapse = ", "), "\n", sep = "")
  }
  
  monthly_long <- wide_raw %>%
    mutate(
      CID = as.character(.data[[cid_col]]),
      ALT = suppressWarnings(as.numeric(.data[[alt_col]]))
    ) %>%
    pivot_longer(
      cols = all_of(month_cols),
      names_to = "col",
      values_to = "OI_raw"
    ) %>%
    left_join(month_map, by = "col") %>%
    mutate(
      OI_chr = as.character(OI_raw),
      OI_chr = na_if(OI_chr, "-"),
      OI_chr = na_if(OI_chr, ""),
      OI_chr = na_if(OI_chr, "NA"),
      OI     = suppressWarnings(as.numeric(OI_chr)),
      is_obs = !is.na(OI),
      species = species_label,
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
    select(species, CID, ALT, ALT_zone, ym, year, month, OI, is_obs)
  
  annual_cy <- monthly_long %>%
    group_by(species, CID, year, ALT_zone) %>%
    summarise(
      months_obs = sum(is_obs),
      annual_sum = sum(OI, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(months_obs > 0)
  
  syz_one <- annual_cy %>%
    group_by(species, year, ALT_zone) %>%
    summarise(
      I_zone_all  = sum(annual_sum, na.rm = TRUE),
      months_obs  = sum(months_obs, na.rm = TRUE),
      n_cam_year  = n(),
      n_cam       = n_distinct(CID),
      .groups = "drop"
    )
  
  syz_one
}

## =========================
## Build syz_raw for ALL species (v2)
## =========================
syz_raw <- purrr::pmap_dfr(
  list(species_files$species, species_files$file),
  function(species_label, file_name){
    
    fp1 <- file.path(base_path, file_name)
    
    ## ChatGPT env fallback (does not affect your local machine)
    fp_fallback <- file.path("/mnt/data", file_name)
    if (!file.exists(fp1) && file.exists(fp_fallback)) fp1 <- fp_fallback
    
    cat("\n[INFO] Reading: ", species_label, " => ", fp1, "\n", sep = "")
    stopifnot(file.exists(fp1))
    
    ## Keep going even if one species fails
    out <- tryCatch(
      build_syz_from_v2_wide(species_label, fp1),
      error = function(e){
        cat("\n[ERROR] ", species_label, " failed: ", conditionMessage(e), "\n", sep = "")
        NULL
      }
    )
    out
  }
)

cat("\n[INFO] syz_raw built.\n")
print(table(syz_raw$species, syz_raw$ALT_zone, useNA = "ifany"))

## =========================
## Plot: All species AbsI (I_zone_all)
## =========================
p_all_abs <- syz_raw %>%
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

## Save plot
out_png <- file.path(base_path, "AbsI_AllSpecies_E1E5_FROMv2.png")
ggsave(filename = out_png, plot = p_all_abs, width = 10, height = 6, dpi = 300)
cat("\n[INFO] Plot saved: ", out_png, "\n", sep = "")

cat("\nALL DONE.\n")

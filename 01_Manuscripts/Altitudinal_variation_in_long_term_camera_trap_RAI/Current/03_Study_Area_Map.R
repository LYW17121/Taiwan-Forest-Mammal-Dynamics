# Reconstructed Figure 1 workflow using sf and ggplot2.
# Plots the full monitoring network by elevation band in the supplied boundary CRS.

# 01. Inputs and settings ----
library(sf)
library(readr)
library(dplyr)
library(ggplot2)

location_path <- "data/raw/map_station_locations.csv"
boundary_path <- "data/raw/study_boundary.gpkg"
crs_path <- "data/raw/station_crs.wkt"
figure_dir <- "outputs/figures"
expected_stations <- 315L
if (!all(file.exists(c(location_path, boundary_path, crs_path)))) {
  stop("Supply the complete map station CSV, the original study boundary, and the verified station CRS WKT.")
}

# 02. Station geometry ----
boundary <- st_read(boundary_path, quiet = TRUE)
station_crs <- st_crs(paste(readLines(crs_path, warn = FALSE), collapse = "\n"))
if (is.na(st_crs(boundary)) || is.na(station_crs)) stop("Both input CRS definitions are required")
stations <- read_csv(location_path, col_types = cols(
  .default = col_skip(), CID = col_character(), X = col_double(), Y = col_double(),
  ALT = col_double()
))
if (!all(c("CID", "X", "Y", "ALT") %in% names(stations))) stop("Missing station map columns")
stop_for_problems(stations)
stations <- stations |>
  mutate(CID = trimws(sub("\\s*\\(.*\\)$", "", trimws(CID)))) |>
  distinct()
if (nrow(stations) != expected_stations) stop("Expected the full 315-station map network")
if (anyNA(stations$CID) || any(stations$CID == "") ||
    anyDuplicated(stations$CID) || any(!is.finite(stations$X) | !is.finite(stations$Y)) ||
    any(!is.finite(stations$ALT))) stop("Missing or conflicting station map fields")
stations <- stations |>
  mutate(Zone = cut(ALT, c(-Inf, 300, 800, 1200, 2000, Inf),
                    right = FALSE, labels = paste0("E", 1:5))) |>
  st_as_sf(coords = c("X", "Y"), crs = station_crs) |>
  st_transform(st_crs(boundary))
print(st_drop_geometry(stations) |> count(Zone, .drop = FALSE))

# 03. Study area figure ----
p <- ggplot() +
  geom_sf(data = boundary, fill = "grey95", color = "grey55", linewidth = 0.25) +
  geom_sf(data = stations, aes(color = Zone), size = 1.2, alpha = 0.75) +
  scale_color_viridis_d(end = 0.88, drop = FALSE) +
  labs(color = "Elevation zone", x = NULL, y = NULL) +
  theme_minimal()
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
print(p)
ggsave(file.path(figure_dir, "Figure_1_study_area.png"), p, width = 7, height = 8, dpi = 300)
ggsave(file.path(figure_dir, "Figure_1_study_area.pdf"), p, width = 7, height = 8)
writeLines(capture.output(sessionInfo()), file.path(figure_dir, "sessionInfo_map.txt"))

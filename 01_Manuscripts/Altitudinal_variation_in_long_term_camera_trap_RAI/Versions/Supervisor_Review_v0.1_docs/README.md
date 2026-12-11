# Chapter 2 · Annual camera-trap RAI

**R workflow, version 0.1 — 30 November 2026**

*Altitudinal variation in long-term camera-trap relative abundance indices of large-bodied forest mammals in subtropical Taiwan*

## Run in RStudio

Open the scripts as UTF-8 and set the working directory to this folder. Run the scripts in order, or run their numbered sections from top to bottom. Use R 4.2 or later with `readxl`, `readr`, `dplyr`, `tidyr`, `ggplot2`, `lme4`, `lmerTest` and `emmeans` installed. The map also requires `sf`.

Put the authorized input files in `data/raw/` with the filenames below.

| Input | Workbook structure |
| --- | --- |
| `2015年9月-2024年7月野生動物長期監測計畫315相機工作時數20241020更新.xlsx` | `相機運作時數` sheet. Row 1 contains headers. A–D are metadata; E–DG are 107 months, Sep 2015–Jul 2024. Rows 2–316 are station records. |
| `2015年9月-2024年7月野生動物長期監測計畫315相機樣點動物OI20241020更新.xlsx` | Six sheets used: 水鹿、山羌、山羊、獼猴、野豬、黑熊. Rows 1–2 contain the year and month headers. A–G are metadata; H–DJ are the same 107 months; DK is 歷年平均OI_3. Rows 3–317 are station records. |
| `CTS_ALL_LOCATIONS.csv` | Station ID and elevation. This recovered table covers 301 stations. |

1. `01_Prepare_Animal_Data.R` builds monthly and annual CSVs under `data/derived/` and records monthly QC and the R session.
2. `02_Annual_RAI_Analysis.R` fits 30 models across six settings. It prints results to the Console, displays plots, and writes CSV, PNG, PDF, model RDS and session information under `outputs/`. The robustness figure and long-format CSVs cover the same six settings as the November 21 supplementary tables.
3. `03_Study_Area_Map.R` can run independently when `map_station_locations.csv` (the complete 315-station network with CID, ALT, X and Y), `study_boundary.gpkg` and `station_crs.wkt` are supplied in `data/raw/`. Use the original boundary and a verified WKT definition for the coordinate columns X and Y. The figure plots the full network and labels the five elevation bands. The map exports precise positions and should be retained with the restricted inputs until release is authorized.

## Data and inference

Positive operating time defines a valid Total effort month. Species effort additionally requires an OI₃ value. An observed zero contributes time and zero estimated detections under either setting. Missing OI₃ contributes zero detections only under Total effort, when recorded time is positive. Annual RAI uses full-precision hours and unrounded estimated monthly detections. BlackBear is retained during preparation. Formal models use the five focal species.

The primary period is 2016–2023 with at least nine valid months. The extended comparison includes 2024 with at least six months, where the source workbook ends in July. The repeated-station comparisons count distinct eligible station-years in the primary data. Satterthwaite degrees of freedom are specified independently for the Type III interaction F-test and the emtrends slope tests. See the validation report for the source comparison and precision audit.

The archive index documents the two alternative v3 specifications used for Table S4. Current scripts implement the primary and five active sensitivity settings. Git excludes raw and derived data and generated outputs by default. The package contains no station-level records, maps, or fitted objects.

- [Validation_Report.md](Validation_Report.md)
- [Data_Dictionary.csv](Data_Dictionary.csv)
- [Archive index](archive/README.md)

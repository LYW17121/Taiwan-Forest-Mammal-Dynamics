# Altitudinal variation in long-term camera-trap relative abundance indices of large-bodied forest mammals in subtropical Taiwan

This directory provides the companion research code for the Scientific Reports manuscript. **The primary language of the current submission workflow is R.** The latest verified random-slope, bootstrap and Figure 2 scripts (12 December 2026, v5) are stored on the default `main` branch in [Submission_20261212/](Submission_20261212/).

## Data and model scope

The primary dataset contains **7,265 species–station–year observations** from **298 camera stations**, for five forest mammals across five elevation bands in **2016–2023**. The primary effort setting is species effort with at least nine valid months per station-year (m9).

The de-identified annual dataset and documentation are available at [Zenodo: 10.5281/zenodo.25083014](https://doi.org/10.5281/zenodo.25083014). Original monitoring records and precise station locations require the relevant authority's permission.

## Current analysis scripts

| Analysis | Current R script | Validation / output |
| --- | --- | --- |
| Primary models, effort, coverage and repeated-station sensitivity analyses | [Current/02_Annual_RAI_Analysis.R](Current/02_Annual_RAI_Analysis.R) | Original main workflow; 30 models, 150 zone slopes across six analytical settings |
| Five-species random-intercept vs station-specific random-slope comparison | [Submission_20261212/SR_validate_all_in_one_20261212.R](Submission_20261212/SR_validate_all_in_one_20261212.R) | 10 models and 50 zone slopes; [validated R results](Submission_20261212/Validated_Results/) |
| Figure 2 (recomputed from station-year data) | [Submission_20261212/SR_validate_all_in_one_20261212.R](Submission_20261212/SR_validate_all_in_one_20261212.R) | 190 species–zone–year cells, 2,500 bootstrap resamples per cell; full color and grayscale R renderings |
| All-five-species station-cluster bootstrap | [Submission_20261212/SR_station_cluster_bootstrap_all5_B1000_20261212.R](Submission_20261212/SR_station_cluster_bootstrap_all5_B1000_20261212.R) | 1,000 complete-station-history resamples per species; [75 aggregate percentile intervals](Submission_20261212/Validated_Results/station_cluster_bootstrap_CI_R_1000_all5.csv) |
| Alternative annual aggregation and elevation quintiles | [Versions/Original_Analysis_v3/03_model_annual_RAI_trends_v3.R](Versions/Original_Analysis_v3/03_model_annual_RAI_trends_v3.R) | Original source for S4 alternative models |
| Raw-to-annual preparation | [Current/01_Prepare_Animal_Data.R](Current/01_Prepare_Animal_Data.R) | Requires authorized original monitoring input |
| Study area map | [Current/03_Study_Area_Map.R](Current/03_Study_Area_Map.R) | Requires original verified spatial data |

**Important distinction:** the random-slope model changes the random-effects structure, whereas the station-cluster bootstrap re-fits the **random-intercept** model to whole-station resamples. They address related but different aspects of statistical uncertainty.

### How to reproduce the v5 R validation

Download the de-identified primary annual m9 CSV from the Zenodo dataset and set `input_override` near the top of either of the two scripts in `Submission_20261212/`; the hard-coded Windows Drive path is only the author's local default. The scripts require R packages including `readr`, `dplyr`, `tibble`, `lme4`, `lmerTest`, `emmeans`, `ggplot2` and `patchwork`. For precise output definitions and QC, read the [v5 R workflow instructions](Submission_20261212/README.md).

The author executed the v5 workflow in R 4.6.1 (Windows 11): all 10 random-effects models converged without singular fits, 190 Figure 2 cells were generated, and all 5,000 station-cluster bootstrap fits succeeded without singular fits or warnings. The original primary analysis and sensitivity results have their own historical validation notes.

## Supplementary tables and provenance

The v5 manuscript's random-slope S5 results are based on **R Type III F-tests using Satterthwaite degrees of freedom**, not the previous Python Wald tests. The 1,000-replicate, five-species bootstrap results are presented in S6. The earlier [Submission_20261211/](Submission_20261211/) folder contains historical Python cross-validation and a supplementary table assembler for the previous S1–S5 snapshot; do not regenerate v5 S5 from that Python assembler.

Earlier scripts and supporting documentation remain in [Versions/](Versions/) and [Validation/](Validation/). Historical preservation should not be mistaken for competing publication pipelines. The scripts in `Submission_20261212/` are the **current verified R workflows** for the newly validated analyses.

The public repository excludes original station identifiers and locations, raw camera records, and restricted model objects.

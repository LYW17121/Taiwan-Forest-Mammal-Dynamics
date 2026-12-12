# Scientific Reports — R-validated submission workflow (12 December 2026)
This folder contains the **current v5 validated R workflows on the default `main` branch**. The manuscript's publication/submission status is separate from code validation; this is not a journal release or a claim that the manuscript has already been submitted.

## Validated analysis
- `SR_validate_all_in_one_20261212.R`: comparison of five species × two random-effects structures with ML, R lme4/lmerTest Satterthwaite Type III tests and emmeans slopes. Also recomputes Figure 2 from annual station-year data, with 2,500 station resamples per species–zone–year.
- `SR_station_cluster_bootstrap_all5_B1000_20261212.R`: five species × 1,000 complete-station-history resamples stratified within elevation zone; ML random-intercept models, 25 slopes + 50 within-species zone contrasts.

Author executed both workflows in R 4.6.1 (Windows 11) on the primary **species-effort m9** dataset: **7,265 species–station–year records, 298 stations, 2016–2023**.
Validation: 10/10 mixed models, 50/50 model-based zone slopes, 190 Figure 2 groups, 5,000/5,000 station-cluster bootstrap fits, no singular fits or warnings. The first 250 bootstrap replicates for sambar and wild boar agreed exactly with the previous 250-run implementation. Input checksum MD5: `036e78734adb57f3dc70212789e65138`.

## Outputs
`Validated_Results/` holds station-ID-free **aggregate** CSV outputs:
- `random_slope_model_comparison_R.csv`: 10 fitted-model summaries and Type III tests.
- `random_slope_zone_slopes_R.csv`: 50 zone-specific slopes and pointwise 95% intervals.
- `station_cluster_bootstrap_CI_R_1000_all5.csv`: 75 bootstrap percentile 95% intervals (25 slopes, 50 pairwise contrasts).
- `station_cluster_bootstrap_QC_R_1000_all5.csv`: per-species run QC.

These are two **different sensitivity analyses**: the random-slope test allows station-specific year effects, whereas the bootstrap refits the primary **random-intercept** structure to resampled complete station histories. Do not treat bootstrap intervals as random-slope-model confidence intervals; they are unadjusted percentile intervals.

## Reproduction
Download/extract the de-identified annual dataset at https://doi.org/10.5281/zenodo.25083014 and set `input_override` at the top of each R script to the path of `animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3.csv`. Both scripts retain the author's original Windows Google Drive path as a default, but the absolute path is not portable.
Packages include readr, dplyr, tibble, lme4, lmerTest, emmeans, ggplot2 and patchwork. Refer to the original full workflow in `../Current/` and `../Versions/` for the primary model and historical sensitivity analyses.

The 2026-12-11 Python statsmodels scripts remain in the preceding historical folder for provenance only. The v5 manuscript and S5 tables use **R Type III F-tests**, rather than the earlier Python Wald chi-square tests; S6 uses the five-species 1,000-replicate R bootstrap.

Do not upload original camera-trap workbooks, station ID/coordinate files, restricted analytical exports or fitted-model RDS objects to a public repository. The scripts and aggregate results here were verified against the author's R outputs; any journal release remains subject to author approval.

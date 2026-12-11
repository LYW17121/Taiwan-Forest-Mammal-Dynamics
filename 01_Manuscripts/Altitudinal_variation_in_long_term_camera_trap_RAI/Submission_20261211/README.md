# Submission supplement workflow — 2026-12-11

For *Altitudinal variation in long-term camera-trap relative abundance indices of large-bodied forest mammals in subtropical Taiwan*. This directory supplements, not replaces, the existing R workflow and validation archive. The manuscript submission version is not yet a frozen publication release.

## Provenance and verification

- `random_slope_sensitivity.py` is a **reconstructed implementation**, not a byte-identical copy of the original 2026-12-10 script. The original ZIP was identified but could not be retrieved in the current session. The reconstructed implementation uses the documented model specification and the optimizer recorded for each original fit, with Python statsmodels MixedLM, maximum likelihood, and year centered at 2019.5.
- Tested on 2026-12-11 using the authorized species-effort m9 station-year CSV: 2016–2023, 298 stations and 1,453 observations per species. All ten Wald interaction statistics/p-values reproduced the archived 2026-12-10 results to displayed precision. Sambar E4 random-slope estimate 0.0479438 (95% CI 0.0305628–0.0653248); wild boar interaction chi-square(4) 7.4218829, p=0.1152037. The original water deer (sambar) and wild boar random-slope fits had boundary warnings; consult the generated warning and covariance diagnostics. No AR(1) residual model is fitted. This is distinct from the primary R/lmerTest Satterthwaite F-tests. The original R independent random-slope cross-check was not rerun.
- `build_supplementary_tables.py` is a newly authored, tested assembly script. It reads archived R outputs for S1–S4 and generated Python outputs for S5; it checks expected row counts, keys and model convergence. It does not independently refit the R models. All eight CSV tables were generated successfully in the 2026-12-11 test.
- No raw station records, station IDs, exact coordinates, archived numerical outputs, or restricted input data are committed here. The inputs are subject to the original providers' authorization. Generated outputs should also be reviewed for data-sharing rights before publication.

## Run

Install dependencies in an isolated Python environment:

```sh
python -m pip install -r requirements.txt
```

Run from this directory, substituting authorized local paths for INPUT, VALIDATED, ORIGINAL, and ANNUAL:

```sh
python random_slope_sensitivity.py INPUT/animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3.csv --out random_slope_outputs
python build_supplementary_tables.py --validated VALIDATED --original ORIGINAL --annual ANNUAL --random random_slope_outputs --out supplementary_tables
```

Expected input files:
- VALIDATED: `03_interaction_tests_REPAIRED.csv` and `04_zone_slopes.csv` from SC_validation_20261121 (use the repaired Type III results, not the superseded file).
- ORIGINAL: `05_robustness_interaction_tests_v3.csv` and `06_robustness_zone_or_quintile_slopes_v3.csv` from the original v3 model outputs.
- ANNUAL: `QC_altitude_quintile_ranges_v3.csv` from the annual station-year output.
- INPUT: the species-effort m9 annual main5 data with species, CID, year, Zone, and annual_RAI. Do not upload this file.

## Table mapping

| Table | Output | Rows | Method |
|---|---|---:|---|
| S1 | S1_interaction_tests.csv | 30 | R Type III F, six settings |
| S2 | S2_repeated_stations.csv | 25 | R zone slopes, primary and repeated >=4/5 years |
| S3 | S3_effort_and_coverage.csv | 25 | R zone slopes, primary/matched m6/extended m6/total effort |
| S4a | S4a_alternative_interactions.csv | 10 | Original v3 Type III F for mean-monthly RAI and elevation quintiles |
| S4b | S4b_alternative_slopes.csv | 50 | Original v3 zone or quintile slopes |
| S4c | S4c_quintile_definition.csv | 5 | Original 315-station quintile definitions |
| S5a | S5a_random_slope_models.csv | 10 | Python ML Wald chi-square, AIC and diagnostics |
| S5b | S5b_random_slope_estimates.csv | 25 | Python zone slopes and normal-approximation pointwise 95% CI |

Slopes are on the log(RAI + 1) scale, not percent changes in untransformed RAI. For mean-monthly RAI the response is log(mean_monthly_RAI + 1). R and Python tests are not interchangeable. Conditional residual lag-1 correlations are not an explicit AR(1) model. S4 quintiles were defined on 315 original stations; the fitted dataset uses 298 retained stations. The S4 original outputs were checked against manuscript values, not independently refitted here. S1–S5 output CSV files are assembly inputs for the formatted Supplementary Information document, not the finished publication PDF. The exploratory station bootstrap is outside this submission workflow.

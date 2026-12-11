# Random-slope sensitivity analysis and supplementary tables

Companion workflow for *Altitudinal variation in long-term camera-trap relative abundance indices of large-bodied forest mammals in subtropical Taiwan*.

## Random-slope analysis

The script `random_slope_sensitivity.py` implements the documented random-intercept and station-specific random-slope models using statsmodels MixedLM, maximum likelihood and year centered at 2019.5. The primary annual dataset contains 1,453 observations per species from 298 stations (2016–2023).

### Run

Install the pinned Python dependencies in an isolated environment:

```sh
python -m pip install -r requirements.txt
```

From this directory, run the following command, replacing DATA with the directory containing the extracted [Zenodo dataset](https://doi.org/10.5281/zenodo.25083014):

```sh
python random_slope_sensitivity.py DATA/v3_inputs/animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3.csv --out random_slope_outputs
```

The input requires species, CID (pseudonymous identifiers are sufficient), year, Zone and annual_RAI. Outputs include Wald interaction tests, model comparisons, covariance and convergence diagnostics, and zone-specific slopes with pointwise 95% confidence intervals. Do not commit restricted monitoring data or precise station locations.

## Figure 2

- `Figure2_green_CI_stationN_20261211.R` produces descriptive zonal mean annual RAI trajectories and percentile confidence intervals, using the primary species-effort m9 dataset (2016–2023).
- `Fig2_new_green_20261211_figure_data.csv` is the archived aggregate plotting summary (190 species–zone–year groups, 7,265 species–station–year observations). It contains no station identifiers or coordinates.

Use R with ggplot2, dplyr, readr, tibble and patchwork. In an isolated working directory containing both files, run:

```sh
Rscript Figure2_green_CI_stationN_20261211.R
```

To recompute the summary, run in a separate working directory without the archived plotting CSV and with `animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3.csv` from the Zenodo dataset's `v3_inputs/` directory. The script uses 2,500 station-level resamples with replacement within each species–zone–year, seed 20261211 and 2.5% and 97.5% percentile endpoints. The arithmetic means and interval endpoints are transformed with log1p after calculation. These are descriptive intervals, not fitted-model confidence intervals.

The archived summary was recovered from the saved figure-data table. The script preserves the saved analysis and plotting implementation; the final manuscript layout and point-size adjustments may differ. The R bootstrap was not independently rerun against the archived summary during this archive update.

## Supplementary table assembly

The script `build_supplementary_tables.py` assembles eight CSV tables from existing R and Python model outputs. It checks expected record counts, keys and model convergence; it is a table-assembly step rather than an independent model-fitting workflow.

```sh
python build_supplementary_tables.py --validated VALIDATED --original ORIGINAL --annual ANNUAL --random random_slope_outputs --out supplementary_tables
```

Replace VALIDATED, ORIGINAL and ANNUAL with local directories containing the following upstream files:

- VALIDATED: `03_interaction_tests_REPAIRED.csv` and `04_zone_slopes.csv` from the November 21 R validation (use the repaired Type III results).
- ORIGINAL: `05_robustness_interaction_tests_v3.csv` and `06_robustness_zone_or_quintile_slopes_v3.csv` from the original v3 model outputs.
- ANNUAL: `QC_altitude_quintile_ranges_v3.csv` from the original annual station-year output.

These archived upstream CSVs are additional inputs; they are not supplied by the public annual dataset or committed in this directory. Model fitting from the annual data is described in the [main analysis guide](../README.md).

| Table | Output | Rows | Method |
| --- | --- | ---: | --- |
| S1 | S1_interaction_tests.csv | 30 | R Type III F, six settings |
| S2 | S2_repeated_stations.csv | 25 | R zone slopes, primary and repeated ≥4/5 years |
| S3 | S3_effort_and_coverage.csv | 25 | R zone slopes, primary/matched m6/extended m6/total effort |
| S4a | S4a_alternative_interactions.csv | 10 | Original v3 Type III F for mean-monthly RAI and elevation quintiles |
| S4b | S4b_alternative_slopes.csv | 50 | Original v3 zone or quintile slopes |
| S4c | S4c_quintile_definition.csv | 5 | Original 315-station quintile definitions |
| S5a | S5a_random_slope_models.csv | 10 | Python ML Wald chi-square, AIC and diagnostics |
| S5b | S5b_random_slope_estimates.csv | 25 | Python zone slopes and normal-approximation pointwise 95% CI |

## Statistical interpretation and verification

Slopes are expressed on the log(RAI + 1) scale, not as percentage changes in untransformed RAI. For the alternative annual summary, the response is log(mean_monthly_RAI + 1). The Python Wald tests and R Satterthwaite F-tests are distinct. Conditional residual lag-1 correlations are diagnostics, not an explicit AR(1) residual model.

The Python analysis is a reconstruction of the documented 10 December 2026 model specification, using the recorded optimizer for each fit. On 11 December, all ten Wald interaction statistics and p-values agreed with the archived reference results at their reported precision. The sambar E4 random-slope estimate was 0.0479438 (95% CI 0.0305628–0.0653248); the wild boar interaction was χ²(4) = 7.4218829, p = 0.1152037. Boundary warnings for the sambar and wild boar random-slope fits are retained in the diagnostics.

All eight supplementary CSVs were generated in the 11 December assembly test. The alternative v3 specifications in S4 were checked against the archived results rather than independently refitted in that test. S4 quintiles were defined for the full 315-station network before filtering to the 298 primary stations. The separate historical R random-slope cross-check was not rerun.

For detailed provenance, including the source reconstruction history, see the [archived workflow notes](https://github.com/LYW17121/Taiwan-Forest-Mammal-Dynamics/blob/28b34f759c7dcda5627dbb7acacfb962767aa29f/01_Manuscripts/Altitudinal_variation_in_long_term_camera_trap_RAI/Submission_20261211/README.md) and [R validation report](../Versions/Supervisor_Review_v0.1_docs/Validation_Report.md).

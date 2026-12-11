# Altitudinal variation in long-term camera-trap relative abundance indices of large-bodied forest mammals in subtropical Taiwan

Companion R and Python code for a study of elevation-specific temporal trends in five forest mammals in Taiwan. The primary analysis comprises 7,265 species–station–year records from 298 camera stations in 2016–2023.

## Analytical data

The de-identified annual analytical datasets, data dictionary and documentation are available on Zenodo (v1, 11 December 2026): **[10.5281/zenodo.25083014](https://doi.org/10.5281/zenodo.25083014)**.

The annual data retain pseudonymous station identifiers, elevation bands and quintile assignments, sampling effort and the RAI response variables. The original monthly monitoring records and precise station locations are managed through the [Taiwan Camera Trap Information System](https://camera-trap.tw/); access requires approval from the relevant data-management authority.

## Analysis guide

| Analysis | Code | Input and output |
| --- | --- | --- |
| Primary models and sensitivity to effort, coverage and repeated stations | [02_Annual_RAI_Analysis.R](Current/02_Annual_RAI_Analysis.R) | Annual analytical data; interaction tests, zone-specific slopes, diagnostics, descriptive means and coverage plots |
| Alternative annual aggregation and elevation quintiles | [Original v3 analysis](Versions/Original_Analysis_v3/03_model_annual_RAI_trends_v3.R) | Annual v3 input tables; mean-monthly RAI and elevation-quintile models (Table S4) |
| Random-intercept and random-slope comparisons | [random_slope_sensitivity.py](Submission_20261211/random_slope_sensitivity.py) | Primary annual analytical data; Wald tests, slope estimates and diagnostics (Table S5) |
| Supplementary table assembly | [build_supplementary_tables.py](Submission_20261211/build_supplementary_tables.py) | Archived R model outputs and Python model outputs; S1–S5 CSV tables |
| Preparation from monthly monitoring data | [01_Prepare_Animal_Data.R](Current/01_Prepare_Animal_Data.R) | Authorized original monitoring workbooks; monthly and annual analytical tables |
| Figure 2: descriptive annual trajectories and bootstrap intervals | [Figure2_green_CI_stationN_20261211.R](Submission_20261211/Figure2_green_CI_stationN_20261211.R) | Primary annual m9 data or [archived figure summary](Submission_20261211/Fig2_new_green_20261211_figure_data.csv); 2,500 station resamples per species–zone–year, percentile intervals and plots |
| Study-area map | [03_Study_Area_Map.R](Current/03_Study_Area_Map.R) | Authorized full station inventory, verified coordinate system and study boundary |

### Starting with the annual analytical dataset

1. Download and extract the Zenodo dataset into a separate working directory.
2. Use its `data/derived/animal_annual.csv` as the input to the primary R workflow. In a working copy of this manuscript directory, place the file at that relative path and run:

   ```sh
   Rscript Current/02_Annual_RAI_Analysis.R
   ```

   This workflow fits 30 models (five species across six analytical settings) and estimates 150 zone-specific slopes. The supplied annual data already contain the calculated RAI values; no raw-data preparation is needed for these models.
3. For random-slope models, use the primary m9 CSV in the dataset's `v3_inputs/` folder. See the [Python workflow and dependencies](Submission_20261211/README.md).
4. For the two alternative specifications in Table S4, use the archived v3 model script with the three supplied `v3_inputs/` CSV files. Configure its local input/output paths and remove the unused conversions of `alt`, `X` and `Y` in `read_annual()` when working with the de-identified files (and adjust the comma after the last retained argument). Those three fields are not predictors in the models. This public-input adaptation has not been independently run.

5. For Figure 2, run the R figure script from a working directory containing the archived figure summary. To recalculate the intervals, omit that summary and place the primary m9 annual CSV in the working directory. See the [Figure 2 instructions](Submission_20261211/README.md#figure-2).

Run scripts in an isolated working copy and review output paths before execution.

## Software and verification

The primary workflow uses R, lme4, lmerTest and emmeans. The Python workflow uses statsmodels MixedLM. Package versions and execution instructions are given in the [R workflow documentation](Versions/Supervisor_Review_v0.1_docs/README.md) and [Python workflow documentation](Submission_20261211/README.md).

The primary and five R sensitivity settings were numerically checked against the archived reference results. The Python mixed-model comparisons were also checked against their reference results. See the [R validation report](Versions/Supervisor_Review_v0.1_docs/Validation_Report.md) and the [Python verification notes](Submission_20261211/README.md) for details.

The annual analytical data support model fitting and descriptive summaries. Raw-to-annual preparation, reconstruction of the original 315-station quintile definitions and mapping require authorized source inputs. The separate Figure 2 workflow includes the 2,500-resample station bootstrap and the archived 190-row plotting summary. The archived summary is the starting point for recreating the plotted values; independently recalculated percentile endpoints can differ slightly with the random-number generator. Supplementary table assembly uses archived upstream model outputs as specified in its documentation.

## Source organization

- [Current/](Current/): R preparation, statistical analysis and map workflow.
- [Submission_20261211/](Submission_20261211/): Python random-slope analysis and supplementary table assembly.
- [Versions/](Versions/): original analysis scripts and detailed workflow documentation.
- [Validation/](Validation/): validation scripts and historical model checks.

Historical source versions are retained for provenance. The documented workflows and public annual dataset are the starting points for independent analysis.

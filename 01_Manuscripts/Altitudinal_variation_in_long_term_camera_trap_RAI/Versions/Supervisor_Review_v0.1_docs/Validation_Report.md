# Chapter 2 reproducibility validation

**Version 0.1 — numerical validation report**  
**Validation date** 2026-11-30, Asia/Taipei

## Source decisions

- The November 30 Scientific Reports submission proof, *Altitudinal_variation_SR_final_proofread_20261130.docx*, defines the figures and formal specification. Its six active settings agree with Chapter 2 of the November 26 English qualification proposal. The primary window is 2016–2023 in both texts. Each includes a distinct six-month extension to 2024 and the two repeated-station comparisons. Both texts still describe the two legacy v3 checks. The two alternative v3 specifications are implemented in the original v3 scripts and were outside the independent reruns documented in this report. The November 21 *Altitudinal_variation_SR_final_Supplementary_Tables_20261121.docx* supplies the six active settings for Tables S1–S3.
- The submission proof numbers the network, descriptive trajectories, coverage, and slope plots as Figs. 1–4, respectively. The qualification proposal uses Figs. 2.1–2.4. The current code follows the submission sequence. The robustness comparison plot accompanies the supplement.
- `01_Prepare_Animal_Data.R` refactors `build_animal_monthly_long_from_raw_xlsx.R` and `build_annual_RAI_station_year_v3.R` using both recovered October 20 workbooks and `CTS_ALL_LOCATIONS.csv`. The original monthly/annual scripts were examined. The archived `station_year_*` files with `annual_sum` and `annual_mean` use a separate earlier OI summary.
- **Reconstructed** applies to the statistical and plotting code in `02_Annual_RAI_Analysis.R` and the map workflow in `03_Study_Area_Map.R`. A current Chapter 2 Python implementation and final original model/plot scripts were not recovered. Model and diagnostic logic was verified numerically against recovered CSV output. Script-to-script Python parity and identification of the upstream hour-rounding step remain open.

## Workbook and response checks

The raw workbooks each contributed 315 station rows and 107 months, September 2015 to July 2024. The six species sheets contributed 202,230 monthly records. Four 2024 OI sheet year headings are blank, but their January–July month labels and the corresponding date positions in the hours workbook were confirmed. The analytical station inventory has no missing elevations after workbook fallback for 14 stations. The resulting E1–E5 network counts were 83, 68, 27, 90 and 47, as reported.

Across stored v3 and rebuilt monthly data, OI₃ and unrounded D_est matched numerically. There are 456 species-month rows with a material hour difference across the six species, or 76 station-months. The archived monthly H values in these rows are integer-rounded. The three recovered effort-weighted annual datasets match the rebuilt analysis rows on species, CID, year, Zone, and valid-month count. The maximum absolute annual D_est_total difference was approximately 2.3 × 10⁻¹³.

The legacy H_total is reproduced by summing rounded monthly H, while the legacy D_est_total uses raw hours. In the primary data, H_total differs in 55 records (11 station-years). The maximum differences are 1.061 camera-hours in H_total and 0.039554 detections per 100 camera-trap days in annual RAI. The supplied v3 R source does not show a monthly H rounding step. The default uses full-precision H in both the numerator and denominator per the requested calculation and workbook values. A separate audit reran the model with `sum(round(H))` as the annual denominator while preserving the unrounded D estimates, to isolate the reference precision difference.

## Counts and main estimates from the current R run

| Setting | Stations | Species–station–year records |
| --- | ---: | ---: |
| Primary, ≥9 months, 2016–2023 | 298 | 7,265 |
| Species effort, ≥6 months, 2016–2023 | 305 | 8,385 |
| Species effort, ≥6 months, 2016–2024 | 305 | 9,525 |
| Total effort, ≥9 months, 2016–2023 | 304 | 7,420 |
| Primary subset, ≥4 eligible years | 205 | 6,290 |
| Primary subset, ≥5 eligible years | 155 | 5,290 |

The primary data contain 1,453 eligible station-years per species and 190 nonempty species–year–zone combinations. E5 has no eligible station-years in 2016 or 2017. Station restrictions count unique eligible years per station. Eligibility was identical across the five focal species for the primary dataset.

| Species | Current year × zone p | Reference p, rounded as in proposal |
| --- | ---: | ---: |
| Sambar | 0.000140493 | 0.00014 |
| Muntjac | 0.001903595 | 0.00190 |
| Serow | 0.4022714 | 0.40228 |
| Macaque | 0.009692017 | 0.00969 |
| WildBoar | 0.03197315 | 0.03197 |

Sambar E4 slopes were 0.040371 (primary), 0.042912 (≥4 years) and 0.040146 (≥5 years), agreeing with the requested four-decimal values. Relative to `03_interaction_tests_REPAIRED.csv` and `04_zone_slopes.csv`, the default raw-hour run differed by at most 9.14 × 10⁻⁶ in the 30 interaction p-values and 1.94 × 10⁻⁶ in the 150 slope estimates. The rounded-hour audit reduced these maxima to 4.06 × 10⁻⁹ and 1.32 × 10⁻⁹, respectively. The maximum slope CI endpoint difference in the audit was 3.19 × 10⁻⁹.

## Degrees of freedom and diagnostics

The submission text and its supplement explicitly identify Satterthwaite denominator degrees of freedom for the Type III interaction test. The model code separately sets Satterthwaite for `emtrends` with pointwise 95% t intervals and unadjusted two-sided tests. That slope choice matches the 150 recovered `04_zone_slopes.csv` records numerically in the rounded-hour audit, including their degrees of freedom (maximum absolute difference 1.49 × 10⁻⁵). The separate historical `Table_zone_slopes_main_for_manuscript_v3(2).csv` has different SE and df values for the same slope estimates. For example, Sambar E1 has SE 0.00501009 and df 1165.46 there, versus 0.00499930 and 1154.52 in the matching reference. The final proof's displayed Sambar E1 p = 0.751 agrees with the matching reference rather than 0.752 from the alternate table. The alternate table's exact df method is unverified.

All 30 fits in the current run converged, with no singular fits or captured fit warnings. The reconstructed diagnostic pairs conditional residuals within each station in chronological order, keeps only pairs exactly one calendar year apart and computes one Pearson correlation per species and setting across the pooled pairs. In the rounded-hour audit, all 30 adjacent-pair counts matched `05_model_diagnostics.csv`. The maximum correlation difference was 1.21 × 10⁻⁸. The residual-versus-fitted and normal Q–Q figures use conditional residuals for all six settings. The recovered diagnostics also contain additional shape summaries and a year-specific residual SD ratio, which are outside the diagnostic suite specified here.

The preparation and analysis scripts were run using R 4.5.0, lme4 1.1-37, lmerTest 3.1-3, emmeans 1.10.7, ggplot2 3.5.1, readr 2.1.5, dplyr 1.1.4 and tidyr 1.3.1. Scripts save session details with their outputs.

## Remaining validation

- Figure 1 remains pending. The recovered coordinate table has 301 stations. Reproducing the original 315-station map requires the complete coordinate inventory, confirmed source CRS and the original study boundary. The map script is a reconstructed workflow awaiting those inputs.
- The two archive sensitivities are deferred. Current Python source provenance is unresolved. The original hourly export or transformation that rounded H has not been identified.

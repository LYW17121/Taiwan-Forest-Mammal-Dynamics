# Altitudinal variation in long-term camera-trap relative abundance indices of large-bodied forest mammals in subtropical Taiwan

## Scientific Reports v7.6

[Run the analysis](Submission_20261219/README.md) · [Download the R source](Submission_20261219/SR_v7_6.R)

The manuscript uses the 18 December v7 analysis. Its technical revisions did not change the fitted models. E1–E4 span 2016–2023. E5 (≥2,000 m) starts in 2020. All five species share 1,438 station-years from 297 stations, giving 7,190 records.

## Primary results for verification

| Species | Zones with lower 95% limit above zero | Year × zone F | P |
|---|---|---:|---:|
| Sambar | E4 | 5.7671 | 0.00013501 |
| Muntjac | E1, E2, E3, E4 | 3.5920 | 0.006413 |
| Serow | E2, E3, E4 | 1.2325 | 0.29516 |
| Macaque | E1, E2, E3, E4 | 1.8861 | 0.11052 |
| WildBoar | E2, E4 | 2.4743 | 0.042731 |

The F-test compares all five slopes within each species. The zone list uses pointwise intervals for annual change in log(RAI + 1). Station resampling retained the sambar increase in E4, all four increases for muntjac and macaques, and the serow increase in E2. All wild boar bootstrap intervals included zero.

## Earlier workflows

- [v5 analysis and validation](Submission_20261212/) and [earlier Python checks](Submission_20261211/)
- [Earlier annual scripts](Current/), [versions](Versions/) and [validation](Validation/)

The historical directory named `Current` predates v7.6. Use the dated workflow linked above for the current manuscript.

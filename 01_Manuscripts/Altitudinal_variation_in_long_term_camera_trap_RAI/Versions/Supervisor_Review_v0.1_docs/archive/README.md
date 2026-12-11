# Archive index

The v3 annual builder produced two specifications that remain cited in the November 30 submission proof and November 26 proposal. The original v3 annual builder and model script implement these specifications; the six-setting R workflow covers the primary, effort, coverage and repeated-station analyses. The v3 alternative models were outside the November 30 independent refit.

| Specification | Evidence from the v3 annual builder |
| --- | --- |
| Mean monthly RAI | Arithmetic mean of the valid monthly RAI values. The builder uses zero-filled monthly RAI for operational months with missing OI under Total effort. This gives each valid month equal weight. |
| Equal-count elevation quintiles | Distinct station/elevation pairs ordered by altitude, divided using `dplyr::ntile(alt, 5)`, then labelled Q1–Q5. This grouping can split tied elevations. |

The original scripts are identified in the validation report. Older `station_year_main`, `station_year_alt6`, and `station_year_totalEffort` CSVs with `annual_sum` and `annual_mean` are earlier OI summaries. They do not supply the effort-weighted annual response for the active models.

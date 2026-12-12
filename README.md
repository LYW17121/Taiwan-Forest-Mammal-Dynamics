# Taiwan Forest Mammal Dynamics

R-based analytical code and documentation for research on forest mammal monitoring in Taiwan.

## Current manuscript analysis (Scientific Reports, v5 — 12 December 2026)

**[Altitudinal variation in long-term camera-trap relative abundance indices of large-bodied forest mammals in subtropical Taiwan](01_Manuscripts/Altitudinal_variation_in_long_term_camera_trap_RAI/README.md)**

The current, author-executed and numerically checked R workflows are available **directly on `main`**:

- [Main annual analysis and sensitivity models](01_Manuscripts/Altitudinal_variation_in_long_term_camera_trap_RAI/Current/02_Annual_RAI_Analysis.R) — original primary analytical workflow.
- [R random-slope comparisons and Figure 2 reproduction](01_Manuscripts/Altitudinal_variation_in_long_term_camera_trap_RAI/Submission_20261212/SR_validate_all_in_one_20261212.R) — five species, two random-effects structures per species; 2,500 resamples per Figure 2 cell.
- [R station-cluster bootstrap (five species × 1,000 replicates)](01_Manuscripts/Altitudinal_variation_in_long_term_camera_trap_RAI/Submission_20261212/SR_station_cluster_bootstrap_all5_B1000_20261212.R).
- [Validation summaries and reproducibility notes](01_Manuscripts/Altitudinal_variation_in_long_term_camera_trap_RAI/Submission_20261212/README.md).

The data for publication-level reanalysis are documented in the manuscript directory; de-identified annual analytical datasets are available at [Zenodo DOI 10.5281/zenodo.25083014](https://doi.org/10.5281/zenodo.25083014). The original camera monitoring data and precise locations are controlled separately.

Previous Python cross-checks and earlier script versions remain in the manuscript-specific historical folders for provenance. **The 12 December 2026 R results are the current source for the manuscript's random-slope and station-cluster bootstrap analyses.**

## Repository organization

- `01_Manuscripts/`: manuscript-specific current workflows, archived versions and verification.
- `02_Research_Tools/`: reusable analysis tools under development.
- `03_Ongoing_Research/`: ongoing research projects.
- `04_Research_Archive/`: retired or superseded code.
- `05_Documentation/`: original source manifests, registry and curation records.

The broader repository includes research code in different stages of development; the v5 scripts linked above have been executed and validated, while other archived code may not have been. Do not publish restricted camera observations, exact station coordinates, spatial layers or serialized model objects in this public repository.

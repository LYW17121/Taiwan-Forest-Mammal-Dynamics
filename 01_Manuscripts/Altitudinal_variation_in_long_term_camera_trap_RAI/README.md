# Altitudinal variation in long-term camera-trap relative abundance indices of large-bodied forest mammals in subtropical Taiwan

Candidate current workflow: Supervisor Review v0.1 (2026-11-30), pending reproducibility validation. `Current/` holds the reconstructed three-script pipeline. `Versions/` preserves original v3 code and the historical v4 figure script. `Validation/` preserves the November 21 validation and repair scripts; these relate to earlier saved model objects.

Run only in an isolated working directory with authorized inputs and after reviewing every write path. See `Versions/Supervisor_Review_v0.1_docs/README.md` and `Validation_Report.md` for the original run instructions and known limitations. The map requires a verified full network and CRS; never publish exact camera locations without authorization. The current source uses predefined elevation bands and station-level mixed-effects models. DBSCAN is retired, not part of this current pipeline.

The first submission/revision/publication tags are intentionally not created until the author confirms the actual manuscript-code correspondence.

## 2026-12-11 submission supplement

See [Submission_20261211](Submission_20261211/README.md) for the tested reconstructed Python random-slope analysis and S1–S5 supplementary-table CSV generation workflow. Existing R source versions and validation files are preserved. The supplement workflow does not constitute a full verification or public-data release.

## Data availability

The de-identified annual station-level relative abundance index (RAI) datasets for the primary and sensitivity analyses, together with a data dictionary and documentation, were published on Zenodo on 11 December 2026 (version v1): [https://doi.org/10.5281/zenodo.25083014](https://doi.org/10.5281/zenodo.25083014). These are derived analytical datasets, not the original monthly camera-trap records or precise station locations. The original monitoring records are archived in the [Taiwan Camera Trap Information System](https://camera-trap.tw/); access is subject to application to and approval by the relevant data-management authority.

The archived scripts and validation notes document their respective input requirements; the public annual datasets do not replace the restricted raw inputs required by the original data-preparation and mapping workflows.

# Reproducing the v7.6 manuscript analysis

The public script retains the model and plotting code from the 18 December 2026 R run. It removes the local drive default and the embedded station map (Figure 1). The variable SR_V7_BASE and generated v7 directory names follow the original script.

## Inputs and execution

Obtain the two original monthly workbooks through the [Taiwan Camera Trap Information System](https://camera-trap.tw/) with data provider approval. Keep both in a writable directory outside this repository. [R_session.txt](R_session.txt) lists filenames, MD5 checksums and package versions for the Windows R 4.4.2 run.

The [earlier annual dataset](https://doi.org/10.5281/zenodo.25083014) cannot reconstruct monthly event counts. Removing E5 before 2020 from its nine-month subset matches the sample size. Some indices differ slightly because the current analysis retains fractional operating hours.

In a UTF-8 R session working in this script's directory, install missing packages and run:

```r
pk <- c("readxl","dplyr","lme4","lmerTest","emmeans","glmmTMB","ggplot2","patchwork")
missing_pk <- setdiff(pk, rownames(installed.packages()))
if (length(missing_pk)) install.packages(missing_pk)
Sys.setenv(SR_V7_BASE = "/path/to/authorized/workbooks")
source("SR_v7_6.R", encoding = "UTF-8")
```

## Output checks

Each run creates a directory under SR_V7_BASE/animal_RAI_v3_from_raw_xlsx/Ch2_R_Audit. Read STATUS.txt and README.txt there. Review residuals and simulations even when status is DONE.

- 01_Main contains Tables 1–2 and Figures 2–4. Compare against the [reference results](../README.md). Expect 180 species–zone–year means and 2,500 station resamples per mean.
- 02_Supplement covers S1–S4 (sampling, effort and grouping), S5 (random slopes), S6 (1,000 station-history resamples per species) and S7 (matched negative binomial models and 2,000 simulations per species). S7b should show agreement in direction for 24 of 25 slopes. Both intervals include zero for sambar in E5. See S7c for model discrepancies.
- Keep 03_QC_internal private. It contains station records and diagnostics.

Numerical results may vary slightly across platforms. Manuscript typography and text are prepared separately.

Public script SHA-256: `133ec39d26eadfb6f2e2d1720ad422dc7d273a6bb1ba923228e040b3d24e63a1`

Original Supplementary Code 1 script SHA-256: `21da775778780970a7f7fa8c2b67d63bcab187dcdb42ae8764f1ce3d80382d1b`

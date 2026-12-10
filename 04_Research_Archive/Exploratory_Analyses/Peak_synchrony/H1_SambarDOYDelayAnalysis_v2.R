# =============================================================================
# Script Name   : H1_SambarDOYDelayAnalysis_v2.R
# Author        : LY W
# Created Date  : 2025-07-24
# Last Modified : 2025-08-05
# Project       : Formosan sambar deer green wave hypothesis testing
#
# Description   : 
# This script tests H1: the synchrony hypothesis between vegetation green-up 
# (IRG peak) and animal activity (RAI peak) for Formosan sambar deer across 
# Taiwan. We estimate IRG peak DOY from sigmoid midpoints and compare with 
# camera-based RAI peak DOY. The ΔDOY is tested against 0 and regressed on altitude.
#
# Data Source   : 
# - Sambar_IRG_full_table_altitude.csv (includes NDVI smoothing, IRG, RAI)
#
# Key Variables:
# - id: Camera trap site ID
# - altitude: Elevation in meters
# - yr: Year
# - xmidS: Midpoint of sigmoid curve for spring green-up
# - RAI_Peak_DOY: DOY of RAI peak per site-year
#
# Outputs:
# - Histogram of ΔDOY (RAI - IRG)
# - T-test and Wilcoxon test of synchrony lag
# - Linear model of lag ~ altitude
# =============================================================================

# ---- Load libraries ----
library(readr)

# ---- Load data ----
df <- read_csv("R_IRG/Sambar_CTs_test/Sambar_IRG_full_table_altitude.csv")

# ---- Estimate IRG Peak DOY ----
df$IRG_Peak_DOY <- round(df$xmidS * 365)  # Convert xmid to DOY
df$DOY_difference <- df$RAI_Peak_DOY - df$IRG_Peak_DOY

# ---- Summary stats ----
summary(df$DOY_difference)

# ---- Histogram of DOY difference ----
hist(df$DOY_difference,
     breaks = 30,
     main = "Difference Between RAI Peak and IRG Peak",
     xlab = "RAI_DOY - IRG_DOY",
     col = "lightblue")

# ---- Statistical tests ----
t.test(df$DOY_difference)
wilcox.test(df$DOY_difference, mu = 0)

# ---- Plot with altitude ----
plot(df$altitude, df$DOY_difference,
     xlab = "Altitude (m)", ylab = "ΔDOY (RAI - IRG)",
     main = "Altitude vs. Peak Offset",
     pch = 19, col = rgb(0, 0.4, 0.7, 0.6))
abline(lm(DOY_difference ~ altitude, data = df), col = "red", lwd = 2)

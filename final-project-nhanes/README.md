# NHANES 2017-2018 Sleep Duration and Depressive Symptoms

This directory contains the reproducible R analysis for a statistics final project examining whether usual weekday sleep duration has a nonlinear association with depressive symptom severity among U.S. adults aged 20 years or older.

## Research question

Is weekday sleep duration associated with PHQ-9 depressive symptom scores after accounting for age, sex, race/ethnicity, education, and family income-to-poverty ratio? A quadratic term tests whether the association is U-shaped. A sensitivity analysis removes DPQ030 (the PHQ-9 sleep item) from the outcome.

## Reproduce the analysis

1. Install R packages `haven`, `survey`, and `ggplot2`.
2. Open RStudio in this directory.
3. Run `source("run_all.R")`.

The cleaning script downloads the public NHANES XPT files from CDC when they are not already present. Derived data, tables, and the analysis figure are written to `work/results/` and are intentionally not committed.

## Files

- `01_data_cleaning.R`: downloads/merges DEMO_J, SLQ_J, and DPQ_J; validates item codes; creates PHQ-9 and PHQ-8 outcomes; and reproduces the final complete-case sample of 4,201 adults aged 20 years or older.
- `02_analysis.R`: performs survey-weighted descriptive analysis and adjusted linear/quadratic regression using MEC weights, masked strata, and masked PSUs.
- `run_all.R`: runs both scripts in order.
- `NHANES_Final_Project_LaTeX.tex`: LaTeX source for the two-page final report; compile it after running the analysis so that `work/results/adjusted_curve.png` is available.

## Data sources

- [Demographics and sample weights](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/DEMO_J.htm)
- [Sleep Disorders questionnaire](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/SLQ_J.htm)
- [Depression Screener questionnaire](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/DPQ_J.htm)
- [NHANES weighting guidance](https://wwwn.cdc.gov/nchs/nhanes/tutorials/weighting.aspx)

NHANES public-use data are provided by the U.S. National Center for Health Statistics.


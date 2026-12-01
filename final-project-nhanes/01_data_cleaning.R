#!/usr/bin/env Rscript

# NHANES 2017-2018: sleep duration and depressive symptoms
# Reproducible data preparation from the public-use XPT files.

suppressPackageStartupMessages({
  library(haven)
})

dir.create("work/data", recursive = TRUE, showWarnings = FALSE)
dir.create("work/results", recursive = TRUE, showWarnings = FALSE)

data_urls <- c(
  DEMO_J.xpt = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/DEMO_J.xpt",
  SLQ_J.xpt = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/SLQ_J.xpt",
  DPQ_J.xpt = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/DPQ_J.xpt"
)
for (filename in names(data_urls)) {
  destination <- file.path("work/data", filename)
  if (!file.exists(destination)) {
    download.file(data_urls[[filename]], destination, mode = "wb", quiet = FALSE)
  }
}

demo <- read_xpt("work/data/DEMO_J.xpt")
slq  <- read_xpt("work/data/SLQ_J.xpt")
dpq  <- read_xpt("work/data/DPQ_J.xpt")

dat <- Reduce(
  function(x, y) merge(x, y, by = "SEQN", all = FALSE),
  list(demo, slq, dpq)
)

dpq_items <- sprintf("DPQ%03d", seq(10, 90, 10))
valid_phq9 <- rowSums(sapply(dat[dpq_items], function(x) x %in% 0:3)) == 9
valid_education <- dat$DMDEDUC2 %in% 1:5

analysis_vars <- c(
  "SLD012", "RIDAGEYR", "RIAGENDR", "RIDRETH3", "DMDEDUC2",
  "INDFMPIR", "WTMEC2YR", "SDMVPSU", "SDMVSTRA"
)

keep <- dat$RIDAGEYR >= 20 & valid_phq9 & valid_education & complete.cases(dat[analysis_vars])
analysis <- dat[keep, c("SEQN", analysis_vars, dpq_items)]

analysis$phq9 <- rowSums(analysis[dpq_items])
analysis$phq8_no_sleep <- rowSums(analysis[setdiff(dpq_items, "DPQ030")])
analysis$sleep_weekday <- analysis$SLD012
analysis$sleep_c7 <- analysis$sleep_weekday - 7
analysis$age_c50 <- analysis$RIDAGEYR - 50

analysis$sex <- factor(
  analysis$RIAGENDR,
  levels = c(1, 2),
  labels = c("Male", "Female")
)
analysis$race_ethnicity <- factor(
  analysis$RIDRETH3,
  levels = c(3, 1, 2, 4, 6, 7),
  labels = c(
    "Non-Hispanic White", "Mexican American", "Other Hispanic",
    "Non-Hispanic Black", "Non-Hispanic Asian", "Other/multiracial"
  )
)
analysis$education <- factor(
  analysis$DMDEDUC2,
  levels = c(5, 4, 3, 2, 1),
  labels = c(
    "College graduate or above", "Some college/AA",
    "High school/GED", "9th-11th grade", "Less than 9th grade"
  )
)

stopifnot(nrow(analysis) == 4201L)
stopifnot(all(analysis$WTMEC2YR > 0))

saveRDS(analysis, "work/results/nhanes_2017_2018_analysis.rds")
write.csv(analysis, "work/results/nhanes_2017_2018_analysis.csv", row.names = FALSE)

flow <- data.frame(
  step = c(
    "Merged DEMO, SLQ, and DPQ by SEQN",
    "Valid responses to all nine PHQ-9 items",
    "Complete sleep and prespecified covariates",
    "Valid adult education category (final analytic sample)"
  ),
  n = c(
    nrow(dat),
    sum(valid_phq9),
    sum(valid_phq9 & complete.cases(dat[analysis_vars])),
    nrow(analysis)
  )
)
write.csv(flow, "work/results/sample_flow.csv", row.names = FALSE)
print(flow, row.names = FALSE)


#!/usr/bin/env Rscript

# Survey-weighted EDA, regression, quadratic model, and PHQ-8 sensitivity analysis.

.libPaths(c("work/Rlib", .libPaths()))
suppressPackageStartupMessages({
  library(survey)
  library(ggplot2)
})

options(survey.lonely.psu = "adjust")
dir.create("work/results", recursive = TRUE, showWarnings = FALSE)

d <- readRDS("work/results/nhanes_2017_2018_analysis.rds")
des <- svydesign(
  ids = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~WTMEC2YR,
  nest = TRUE,
  data = d
)

base_terms <- "age_c50 + sex + race_ethnicity + education + INDFMPIR"
linear_formula <- as.formula(paste("phq9 ~ sleep_c7 +", base_terms))
quad_formula <- as.formula(paste("phq9 ~ sleep_c7 + I(sleep_c7^2) +", base_terms))
sens_formula <- as.formula(paste("phq8_no_sleep ~ sleep_c7 + I(sleep_c7^2) +", base_terms))

m_linear <- svyglm(linear_formula, design = des)
m_quad <- svyglm(quad_formula, design = des)
m_sens <- svyglm(sens_formula, design = des)
design_df <- degf(des)

weighted_stats <- data.frame(
  measure = c(
    "Weekday sleep duration, hours",
    "PHQ-9 score",
    "PHQ-8 score excluding sleep item",
    "Age, years"
  ),
  estimate = c(
    coef(svymean(~sleep_weekday, des)),
    coef(svymean(~phq9, des)),
    coef(svymean(~phq8_no_sleep, des)),
    coef(svymean(~RIDAGEYR, des))
  ),
  se = c(
    SE(svymean(~sleep_weekday, des)),
    SE(svymean(~phq9, des)),
    SE(svymean(~phq8_no_sleep, des)),
    SE(svymean(~RIDAGEYR, des))
  )
)
write.csv(weighted_stats, "work/results/weighted_descriptives.csv", row.names = FALSE)

tidy_svy <- function(model, model_name, inference_df) {
  sm <- coef(summary(model))
  estimate <- sm[, "Estimate"]
  std_error <- sm[, "Std. Error"]
  statistic <- estimate / std_error
  data.frame(
    model = model_name,
    term = rownames(sm),
    estimate = estimate,
    std_error = std_error,
    statistic = statistic,
    p_value = 2 * pt(abs(statistic), df = inference_df, lower.tail = FALSE),
    conf_low = estimate - qt(0.975, df = inference_df) * std_error,
    conf_high = estimate + qt(0.975, df = inference_df) * std_error,
    row.names = NULL
  )
}

model_results <- rbind(
  tidy_svy(m_linear, "Linear PHQ-9", design_df),
  tidy_svy(m_quad, "Quadratic PHQ-9", design_df),
  tidy_svy(m_sens, "Quadratic PHQ-8 excluding DPQ030", design_df)
)
write.csv(model_results, "work/results/model_results.csv", row.names = FALSE)

# Design-based Wald test for the added quadratic term.
quad_test <- regTermTest(m_quad, ~I(sleep_c7^2), df = design_df)
sens_quad_test <- regTermTest(m_sens, ~I(sleep_c7^2), df = design_df)
tests <- data.frame(
  outcome = c("PHQ-9", "PHQ-8 excluding DPQ030"),
  F = c(as.numeric(quad_test$Ftest), as.numeric(sens_quad_test$Ftest)),
  df_num = c(as.numeric(quad_test$df), as.numeric(sens_quad_test$df)),
  df_den = c(as.numeric(quad_test$ddf), as.numeric(sens_quad_test$ddf)),
  p_value = c(quad_test$p, sens_quad_test$p)
)
write.csv(tests, "work/results/quadratic_tests.csv", row.names = FALSE)

# Standardized adjusted predictions: average predictions over the observed covariate mix.
sleep_grid <- seq(4, 11, by = 0.1)
predict_standardized <- function(model, outcome_label) {
  point <- lower <- upper <- numeric(length(sleep_grid))
  for (i in seq_along(sleep_grid)) {
    newd <- d
    newd$sleep_weekday <- sleep_grid[i]
    newd$sleep_c7 <- sleep_grid[i] - 7
    mm <- model.matrix(delete.response(terms(model)), newd)
    xbar <- colSums(mm * d$WTMEC2YR) / sum(d$WTMEC2YR)
    point[i] <- sum(xbar * coef(model))
    pred_se <- sqrt(drop(t(xbar) %*% vcov(model) %*% xbar))
    crit <- qt(0.975, df = design_df)
    lower[i] <- point[i] - crit * pred_se
    upper[i] <- point[i] + crit * pred_se
  }
  data.frame(sleep_hours = sleep_grid, estimate = point, lower = lower, upper = upper,
             outcome = outcome_label)
}

pred <- rbind(
  predict_standardized(m_quad, "PHQ-9"),
  predict_standardized(m_sens, "PHQ-8 excluding sleep item")
)
write.csv(pred, "work/results/adjusted_predictions.csv", row.names = FALSE)

p <- ggplot(subset(pred, outcome == "PHQ-9"), aes(sleep_hours, estimate)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#76A5AF", alpha = 0.28) +
  geom_line(color = "#1F4E5F", linewidth = 1.05) +
  labs(
    x = "Usual weekday sleep duration (hours)",
    y = "Adjusted predicted PHQ-9 score",
    caption = "NHANES 2017-2018; survey-weighted quadratic regression. Shaded band is the 95% CI."
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.caption = element_text(hjust = 0, size = 8, color = "#555555")
  )
ggsave("work/results/adjusted_curve.png", p, width = 6.6, height = 4.0, dpi = 300)

cat("Analytic n:", nrow(d), "\n")
cat("Survey design df:", degf(des), "\n\n")
print(weighted_stats, row.names = FALSE)
cat("\nQuadratic term tests:\n")
print(tests, row.names = FALSE)
cat("\nKey coefficients:\n")
print(subset(model_results, term %in% c("sleep_c7", "I(sleep_c7^2)")), row.names = FALSE)


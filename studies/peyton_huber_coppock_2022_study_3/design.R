# Peyton, Huber, and Coppock (2022), Study 3: gain versus loss framing (the Asian disease problem) ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R);
# `model` picks one, and redesign() swaps it. Respondents in five weekly waves (3,413 in the
# no-cue cell, 2,821 with an answer) chose between a sure-thing program and a risky one,
# described as lives saved (gain) or lives lost (loss). The paper estimates the framing effect
# within each week, divides it by the standard deviation of the gain-frame answers (Glass's
# delta), and pools the weeks by inverse-variance weights. The inquiry is that quantity: each
# respondent's framing effect divided by their week's standard deviation of the gain-frame
# outcome, averaged over respondents. Inverse-variance weights are close to sample-size weights,
# so a respondent-weighted average is the pooled quantity. Assignment is one independent coin
# flip per respondent.

model <- "Sharp null"

# Measurement puts the outcome on the Glass's delta scale: each answer over the standard deviation
# of the gain-frame answers in its week. The paper's estimator is each week's difference in means
# on that scale, pooled by inverse-variance weights; the difference in means blocked on week
# weights the weeks by size instead, which is the respondent-weighted inquiry; it returns 0.301
# against the paper's pooled 0.299, so the paper's own pooling is declared as a second estimator
# (`pooled_by_weeks`: a regression per week, combined by inverse-variance weights, with the
# normal interval the paper reports) and reproduces the published figure.
pooled_by_weeks <- function(data) {
  weeks <- split(data[!is.na(data$Y_glass), ], data$week[!is.na(data$Y_glass)])
  fits <- lapply(weeks, \(w) estimatr::tidy(estimatr::lm_robust(Y_glass ~ Z, data = w)))
  estimate <- vapply(fits, \(f) f$estimate[f$term == "Zloss"], numeric(1))
  std_error <- vapply(fits, \(f) f$std.error[f$term == "Zloss"], numeric(1))
  weight <- 1 / std_error^2
  pooled <- sum(weight * estimate) / sum(weight)
  pooled_se <- sqrt(1 / sum(weight))
  data.frame(
    term = "Zloss", estimate = pooled, std.error = pooled_se, statistic = pooled / pooled_se,
    p.value = 2 * (1 - stats::pnorm(abs(pooled / pooled_se))),
    conf.low = pooled - 1.96 * pooled_se, conf.high = pooled + 1.96 * pooled_se
  )
}
lin_covariates <- ~ week_3 + week_7 + week_8 + week_13 + age_7 + female + black + aapi + other_race + midwest + south + west + education_6 + pid_7

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    framing_effect = mean((Y_Z_loss - Y_Z_gain) / ave(Y_Z_gain, week, FUN = \(x) sd(x, na.rm = TRUE)), na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob = 0.5, conditions = c("gain", "loss"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(Y_glass = Y / ave(ifelse(Z == "gain", Y, NA), week, FUN = \(x) sd(x, na.rm = TRUE))) +
  declare_estimator(Y_glass ~ Z, .method = difference_in_means, blocks = week, inquiry = "framing_effect", term = "Zloss", label = "framing_effect DIM") +
  declare_estimator(handler = label_estimator(pooled_by_weeks), inquiry = "framing_effect", label = "framing_effect Pooled by weeks") +
  declare_estimator(Y_glass ~ Z, .method = lm_lin, covariates = lin_covariates, inquiry = "framing_effect", term = "Zloss", label = "framing_effect Lin")

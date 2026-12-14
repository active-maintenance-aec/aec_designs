# Peyton, Huber, and Coppock (2022), Study 4: "welfare" versus "assistance to the poor" ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R);
# `model` picks one, and redesign() swaps it. Respondents in ten weekly waves (12,230 with a
# recorded arm) were asked whether federal spending on "welfare" or on "assistance to the
# poor" should be increased (1), kept the same (0), or decreased (-1). The paper estimates the
# wording effect within each week, divides it by the standard deviation of the welfare arm
# (Glass's delta), and pools the weeks by inverse-variance weights. The inquiry is that
# quantity: each respondent's wording effect divided by their week's standard deviation of the
# welfare-wording outcome, averaged over respondents. Inverse-variance weights are close to
# sample-size weights, so a respondent-weighted average is the pooled quantity. Assignment is
# one independent coin flip per respondent (arm sizes within a week differ by up to 15 percent
# of the week, more than complete randomization would allow).

model <- "Sharp null"

# Measurement puts the outcome on the Glass's delta scale: each answer over the standard deviation
# of the welfare-wording answers in its week. The paper's estimator is each week's difference in
# means on that scale, pooled by inverse-variance weights; the difference in means blocked on week
# weights the weeks by size instead, which is the respondent-weighted inquiry, and on the real data
# returns the paper's pooled 0.434 (SE 0.018). No bespoke estimator is needed.
lin_covariates <- ~ week_2 + week_3 + week_4 + week_6 + week_7 + week_8 + week_11 + week_12 + week_13 + age_7 + female + black + aapi + other_race + midwest + south + west + education_6 + pid_7

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    wording_effect = mean((Y_Z_poor - Y_Z_welfare) / ave(Y_Z_welfare, week, FUN = \(x) sd(x, na.rm = TRUE)), na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob = 0.5, conditions = c("welfare", "poor"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(Y_glass = Y / ave(ifelse(Z == "welfare", Y, NA), week, FUN = \(x) sd(x, na.rm = TRUE))) +
  declare_estimator(Y_glass ~ Z, .method = difference_in_means, blocks = week, inquiry = "wording_effect", term = "Zpoor", label = "wording_effect DIM") +
  declare_estimator(Y_glass ~ Z, .method = lm_lin, covariates = lin_covariates, inquiry = "wording_effect", term = "Zpoor", label = "wording_effect Lin")

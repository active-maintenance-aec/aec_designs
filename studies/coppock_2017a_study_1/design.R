# Coppock (2017), Study 1: the Shy Trump list experiment ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R);
# `model` picks one, and redesign() swaps it. The second inquiry is the paper's quantity:
# the direct-question share minus the list estimate of Trump support. "Adjusted difference" is a
# Lin adjustment of the list arm means (not the paper's); "Published adjusted difference" is the
# paper's logit-and-NLS adjustment, averaged without the weights (direct_minus_list.R).

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ATE = weighted.mean(list_Y_Z_treatment - list_Y_Z_control, WEIGHTS),
    direct_minus_list = weighted.mean(direct_Y, WEIGHTS) - ATE
  ) +
  declare_assignment(Z = complete_ra(N, m = 2645, conditions = c("control", "treatment"))) +
  declare_measurement(list_Y = reveal_outcomes(list_Y ~ Z)) +
  declare_estimator(list_Y ~ Z, weights = WEIGHTS, inquiry = "ATE", label = "DIM") +
  declare_estimator(list_Y ~ Z, .method = lm_lin, weights = WEIGHTS, inquiry = "ATE", label = "Lin",
    covariates = ~ direct_Y + pid_7 + female + black + hispanic + white + educ_2 + educ_3 + USHHI2 + LV_INDEX_DUMMY) +
  declare_estimator(handler = label_estimator(direct_minus_list), covariates = covariates, adjust = FALSE,
    inquiry = "direct_minus_list", label = "Difference") +
  declare_estimator(handler = label_estimator(direct_minus_list), covariates = covariates, adjust = TRUE,
    inquiry = "direct_minus_list", label = "Adjusted difference") +
  declare_estimator(handler = label_estimator(published_adjusted_difference),
    inquiry = "direct_minus_list", label = "Published adjusted difference")

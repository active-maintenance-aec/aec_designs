# Yokum, Ravishankar and Coppock (2019), Study 1: DC body-worn cameras ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R);
# `model` picks one, and redesign() swaps it.

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ATE_use_of_force = mean(use_of_force_Z_treatment - use_of_force_Z_control),
    ATE_complaints = mean(complaints_Z_treatment - complaints_Z_control),
    ATE_disorderly_conduct = mean(disorderly_conduct_Z_treatment - disorderly_conduct_Z_control)
  ) +
  declare_assignment(
    Z = block_ra(blocks = district_block_id, prob_unit = prob_1, conditions = c("control", "treatment")),
    ipw = if_else(Z == "treatment", 1 / prob_1, 1 / prob_0)
  ) +
  declare_measurement(
    use_of_force = reveal_outcomes(use_of_force ~ Z),
    complaints = reveal_outcomes(complaints ~ Z),
    disorderly_conduct = reveal_outcomes(disorderly_conduct ~ Z)
  ) +
  declare_estimator(use_of_force ~ Z, weights = ipw, inquiry = "ATE_use_of_force", label = "DIM use_of_force") +
  declare_estimator(use_of_force ~ Z + use_of_force_pre, weights = ipw, inquiry = "ATE_use_of_force", label = "OLS pre use_of_force") +
  declare_estimator(complaints ~ Z, weights = ipw, inquiry = "ATE_complaints", label = "DIM complaints") +
  declare_estimator(complaints ~ Z + complaints_pre, weights = ipw, inquiry = "ATE_complaints", label = "OLS pre complaints") +
  declare_estimator(disorderly_conduct ~ Z, weights = ipw, inquiry = "ATE_disorderly_conduct", label = "DIM disorderly_conduct") +
  declare_estimator(disorderly_conduct ~ Z + disorderly_conduct_pre, weights = ipw, inquiry = "ATE_disorderly_conduct", label = "OLS pre disorderly_conduct")

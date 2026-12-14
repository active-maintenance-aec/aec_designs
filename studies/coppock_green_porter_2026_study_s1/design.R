# Coppock, Green, and Porter (2026), Survey Study 1: one video or none, as run ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. 1,446 MTurk respondents were each assigned no video or one of
# ten Democratic campaign videos (eleven arms, 1/11 each), and 1,434 answered the post-treatment
# party identification question (1 = strong Democrat, 7 = strong Republican). The paper pools the
# ten videos into "any video": the inquiry is the average over the ten videos of a video's effect,
# each counting equally, and the published estimator is OLS of the answer on the any-video indicator
# with HC2 standard errors. Assignment is independent draws with equal probabilities (the realized
# arm sizes are consistent with independent draws; see the page). The Lin estimator adds the
# pre-treatment covariates.

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ATE_any_video = mean((Y_Z_issues_a + Y_Z_performance_a + Y_Z_charisma_a + Y_Z_identity_a + Y_Z_generic_dnc +
      Y_Z_performance_b + Y_Z_charisma_b + Y_Z_identity_b + Y_Z_issues_b1 + Y_Z_issues_b2) / 10 - Y_Z_control, na.rm = TRUE)
  ) +
  declare_assignment(
    Z = simple_ra(N, conditions = c("control", "issues_a", "performance_a", "charisma_a", "identity_a", "generic_dnc",
      "performance_b", "charisma_b", "identity_b", "issues_b1", "issues_b2"))
  ) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(any_treat = as.numeric(Z != "control")) +
  declare_estimator(Y ~ any_treat, .method = lm_robust, se_type = "HC2",
    term = "any_treat", inquiry = "ATE_any_video", label = "Published") +
  declare_estimator(Y ~ any_treat, .method = lm_lin,
    covariates = ~ pid_7_pre + follow_pol_pre + age_pre + female_pre + educ_5_pre + white_pre + PK_score_pre,
    se_type = "HC2", term = "any_treat", inquiry = "ATE_any_video", label = "Lin")

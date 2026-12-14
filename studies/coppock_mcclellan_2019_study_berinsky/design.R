# Coppock and McClellan (2019), the Berinsky rumor experiment: Lucid as run ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. 3,504 Lucid respondents were assigned to one of five
# conditions (control, the rumor alone, and the rumor with a nonpartisan, Republican, or Democratic
# correction) and rated the death-panel rumor false, unsure, or true (-1, 0, 1; 3,503 answered).
# The inquiries are the four effects against the control, as the published regression's four
# coefficients are. Assignment is independent draws, one fifth to each condition: the deposit
# documents no procedure, and assignment_procedure() on the realized arms (723, 662, 704, 708, 707)
# returns simple (see diagnose.R for the test). The published estimator is lm_robust (HC2) of the
# answer on the condition; the alternative is Lin's estimator adjusting for `position`.

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    rumor = mean(Y_Z_rumor - Y_Z_control, na.rm = TRUE),
    rumor_nonpartisan = mean(Y_Z_rumor_nonpartisan - Y_Z_control, na.rm = TRUE),
    rumor_republican = mean(Y_Z_rumor_republican - Y_Z_control, na.rm = TRUE),
    rumor_democrat = mean(Y_Z_rumor_democrat - Y_Z_control, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("control", "rumor", "rumor_nonpartisan", "rumor_republican", "rumor_democrat"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_estimator(Y ~ Z, .method = lm_robust, se_type = "HC2",
    term = c("Zrumor", "Zrumor_nonpartisan", "Zrumor_republican", "Zrumor_democrat"),
    inquiry = c("rumor", "rumor_nonpartisan", "rumor_republican", "rumor_democrat"), label = "DIM") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ position, se_type = "HC2",
    term = c("Zrumor", "Zrumor_nonpartisan", "Zrumor_republican", "Zrumor_democrat"),
    inquiry = c("rumor", "rumor_nonpartisan", "rumor_republican", "rumor_democrat"), label = "Lin")

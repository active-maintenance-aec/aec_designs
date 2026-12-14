# Coppock and McClellan (2019), the Asian disease experiment: the Lucid replication as run ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. 1,813 Lucid respondents read the Asian disease vignette in
# one of two frames, lives saved (control) or deaths (mortality), and chose Program A or the
# probabilistic Program B (Y = 1). The inquiry is the average effect of the mortality frame on the
# probability of choosing Program B among the 1,813 who answered. Assignment is independent
# draws at one half: the deposit does not document a procedure, and assignment_procedure() on the
# realized arms (882 control, 931 mortality) returns simple (chi-square 1.32 on 1 df, lower tail
# 0.75). The published estimator is the regression of the choice on the frame with HC2 standard
# errors; the alternative is Lin's estimator adjusting for five demographics.

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(ATE = mean(Y_Z_mortality - Y_Z_control)) +
  declare_assignment(Z = simple_ra(N, conditions = c("control", "mortality"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_estimator(Y ~ Z, .method = lm_robust, se_type = "HC2", term = "Zmortality", inquiry = "ATE", label = "ATE DIM") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ female_imp + age01_imp + education01_7_imp + income01_imp + ideology01_imp,
    se_type = "HC2", term = "Zmortality", inquiry = "ATE", label = "ATE Lin")

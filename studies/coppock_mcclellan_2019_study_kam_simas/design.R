# Coppock and McClellan (2019), the Kam and Simas experiment: the Lucid replication as run ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. 1,629 Lucid respondents answered a risk acceptance battery
# (`ramean`, 0 to 1), then read a smallpox vignette in which the first pair of programs was framed
# in lives saved (control) or deaths (mortality), and chose the probabilistic program (Y = 1).
# The inquiries are the average effect of the mortality frame on that choice and the interaction:
# the least squares slope, across the 1,629, of each respondent's effect on risk acceptance (the
# parameter the paper's interaction coefficient estimates, so a negative value means the frame
# matters less to the risk accepting). Assignment is independent draws at one half: the deposit
# does not document a procedure, and assignment_procedure() on the realized arms (825 control,
# 804 mortality) returns simple (chi-square 0.27 on 1 df, lower tail 0.40). The published estimators
# are regressions with HC2 standard errors: the choice on the frame and risk acceptance (Base),
# with five demographics added (Controls), and on the frame interacted with risk acceptance
# (Published interaction). The alternatives are Lin's adjustment, the unadjusted difference in
# means, and the interaction with the demographics added.

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    ATE = mean(Y_Z_mortality - Y_Z_control),
    interaction = cov(Y_Z_mortality - Y_Z_control, ramean) / var(ramean)
  ) +
  declare_assignment(Z = simple_ra(N, conditions = c("control", "mortality"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_estimator(Y ~ Z, .method = lm_robust, se_type = "HC2", term = "Zmortality", inquiry = "ATE", label = "ATE DIM") +
  declare_estimator(Y ~ Z + ramean, .method = lm_robust, se_type = "HC2", term = "Zmortality", inquiry = "ATE", label = "ATE Base") +
  declare_estimator(Y ~ Z + ramean + female_imp + age01_imp + education01_7_imp + income01_imp + ideology01_imp,
    .method = lm_robust, se_type = "HC2", term = "Zmortality", inquiry = "ATE", label = "ATE Controls") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ ramean + female_imp + age01_imp + education01_7_imp + income01_imp + ideology01_imp,
    se_type = "HC2", term = "Zmortality", inquiry = "ATE", label = "ATE Lin") +
  declare_estimator(Y ~ Z * ramean, .method = lm_robust, se_type = "HC2", term = "Zmortality:ramean", inquiry = "interaction", label = "interaction Published") +
  declare_estimator(Y ~ Z * ramean + female_imp + age01_imp + education01_7_imp + income01_imp + ideology01_imp,
    .method = lm_robust, se_type = "HC2", term = "Zmortality:ramean", inquiry = "interaction", label = "interaction Adjusted")

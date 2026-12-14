# Graham and Coppock (2021), Study 3: asking the level question first ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. Control is the change format (the change question alone)
# and treated is change plus level (the level question first, then the change question). The
# paper estimates the effect of asking the level question first on two things: the share
# reporting any change (Figure 3a, with standard errors clustered on id) and the mean reported
# change on the -1, 0, 1 scale (Figure 3b, HC2), by party. The inquiries are those two
# differences, overall and within each party. Respondents are assigned by independent coin flips
# (arm sizes 555 and 526; the procedure is not documented, and five ids appear in both formats).

model <- "Sharp null"

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(
    any_all = mean(as.numeric(YC_Z_change_level != 0) - as.numeric(YC_Z_change != 0), na.rm = TRUE),
    any_democrat = weighted.mean(as.numeric(YC_Z_change_level != 0) - as.numeric(YC_Z_change != 0), pid_3 == "Democrat", na.rm = TRUE),
    any_independent = weighted.mean(as.numeric(YC_Z_change_level != 0) - as.numeric(YC_Z_change != 0), pid_3 == "Independent", na.rm = TRUE),
    any_republican = weighted.mean(as.numeric(YC_Z_change_level != 0) - as.numeric(YC_Z_change != 0), pid_3 == "Republican", na.rm = TRUE),
    mean_all = mean(YC_Z_change_level - YC_Z_change, na.rm = TRUE),
    mean_democrat = weighted.mean(YC_Z_change_level - YC_Z_change, pid_3 == "Democrat", na.rm = TRUE),
    mean_independent = weighted.mean(YC_Z_change_level - YC_Z_change, pid_3 == "Independent", na.rm = TRUE),
    mean_republican = weighted.mean(YC_Z_change_level - YC_Z_change, pid_3 == "Republican", na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob = 0.5, conditions = c("change", "change_level"))) +
  declare_measurement(
    YC = reveal_outcomes(YC ~ Z),
    any_change = as.numeric(YC != 0)
  ) +
  declare_estimator(any_change ~ Z, .method = lm_robust, clusters = id, term = "Zchange_level", inquiry = "any_all", label = "any_all DIM") +
  declare_estimator(any_change ~ Z, .method = lm_robust, clusters = id, subset = pid_3 == "Democrat", term = "Zchange_level", inquiry = "any_democrat", label = "any_democrat DIM") +
  declare_estimator(any_change ~ Z, .method = lm_robust, clusters = id, subset = pid_3 == "Independent", term = "Zchange_level", inquiry = "any_independent", label = "any_independent DIM") +
  declare_estimator(any_change ~ Z, .method = lm_robust, clusters = id, subset = pid_3 == "Republican", term = "Zchange_level", inquiry = "any_republican", label = "any_republican DIM") +
  declare_estimator(YC ~ Z, term = "Zchange_level", inquiry = "mean_all", label = "mean_all DIM") +
  declare_estimator(YC ~ Z, subset = pid_3 == "Democrat", term = "Zchange_level", inquiry = "mean_democrat", label = "mean_democrat DIM") +
  declare_estimator(YC ~ Z, subset = pid_3 == "Independent", term = "Zchange_level", inquiry = "mean_independent", label = "mean_independent DIM") +
  declare_estimator(YC ~ Z, subset = pid_3 == "Republican", term = "Zchange_level", inquiry = "mean_republican", label = "mean_republican DIM") +
  declare_estimator(any_change ~ Z, .method = lm_lin, covariates = ~ republican + democrat, term = "Zchange_level", inquiry = "any_all", label = "any_all Lin") +
  declare_estimator(YC ~ Z, .method = lm_lin, covariates = ~ republican + democrat, term = "Zchange_level", inquiry = "mean_all", label = "mean_all Lin")

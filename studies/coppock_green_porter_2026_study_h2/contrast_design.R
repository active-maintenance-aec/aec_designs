# Coppock, Green, and Porter (2026), Hypotheticals Study 2: the signed contrast between the scenario types ----
# An elaboration: the model and the data strategy are the as-run ones (design.R); the inquiry and the answer
# strategy change. The inquiry is the average difference between a respondent's party identification after the
# pro-Republican scenarios and after the pro-Democratic scenarios, which is ATE_pro_rep minus ATE_pro_dem.
# Each estimator is its as-run fit reparametrized so that one coefficient is the contrast: `d_any` marks
# either scenario type, so the coefficient on `d_rep` beside it is pro-Republican minus pro-Democratic, and
# the Lin estimator takes the pro-Democratic arm as its reference level. The paper reports no test of this
# contrast. `contrast_variation` is the same design on respondents resampled with replacement, with the
# number of respondents as a parameter.

model <- "Sharp null"
n <- 3050

contrast_design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(contrast = mean(Y_Z_pro_rep - Y_Z_pro_dem, na.rm = TRUE)) +
  declare_assignment(Z = simple_ra(N, conditions = c("status_quo", "pro_dem", "pro_rep"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(
    d_any = as.numeric(Z != "status_quo"),
    d_rep = as.numeric(Z == "pro_rep"),
    Z_dem = fct_relevel(Z, "pro_dem"),
    pid_f = factor(pid_7_pre),
    batch = factor(batch_dem - batch_rep)
  ) +
  declare_estimator(Y ~ d_any + d_rep, .method = lm_robust, se_type = "HC2",
    term = "d_rep", inquiry = "contrast", label = "Unadjusted") +
  declare_estimator(Y ~ d_any + d_rep + pid_f + batch, .method = lm_robust, se_type = "HC2",
    term = "d_rep", inquiry = "contrast", label = "Published") +
  declare_estimator(Y ~ Z_dem, .method = lm_lin, covariates = ~ pid_7_pre + batch_dem + batch_rep,
    se_type = "HC2", term = "Z_dempro_rep", inquiry = "contrast", label = "Lin")

contrast_variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(contrast = mean(Y_Z_pro_rep - Y_Z_pro_dem, na.rm = TRUE)) +
  declare_assignment(Z = simple_ra(N, conditions = c("status_quo", "pro_dem", "pro_rep"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(
    d_any = as.numeric(Z != "status_quo"),
    d_rep = as.numeric(Z == "pro_rep"),
    Z_dem = fct_relevel(Z, "pro_dem"),
    pid_f = factor(pid_7_pre),
    batch = factor(batch_dem - batch_rep)
  ) +
  declare_estimator(Y ~ d_any + d_rep, .method = lm_robust, se_type = "HC2",
    term = "d_rep", inquiry = "contrast", label = "Unadjusted") +
  declare_estimator(Y ~ d_any + d_rep + pid_f + batch, .method = lm_robust, se_type = "HC2",
    term = "d_rep", inquiry = "contrast", label = "Published") +
  declare_estimator(Y ~ Z_dem, .method = lm_lin, covariates = ~ pid_7_pre + batch_dem + batch_rep,
    se_type = "HC2", term = "Z_dempro_rep", inquiry = "contrast", label = "Lin")

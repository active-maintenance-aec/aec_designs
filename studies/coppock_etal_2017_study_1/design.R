# Coppock, Gerber, Green, and Kern (2017), Study 1: polarization with double sampling ----
# `schedules` holds one completed schedule of potential outcomes per model (diagnose.R); `model`
# picks one, and redesign() swaps it. A schedule has, for every respondent, the wave 2 outcome
# under each arm (Y), whether the respondent answers wave 2 under each arm (R1), and whether
# they answer the follow-up invitation under each arm (R2). The inquiry is the paper's: the
# average effect of the Polarized article against the Moderate article on wave 2 Perceived
# Polarization (0 to 6) among all 1,980 respondents, answered or not. Only the Polarized and
# Moderate arms are declared (995 and 985 respondents; the placebo arm is not).

model <- "Sharp null"

# The answer strategy's estimators: the paper's three bounds ----
# Each takes the data and returns one row. The bounds estimators (attrition::estimator_ds and
# estimator_ev) return the identification region [estimate_lower, estimate_upper] on the average
# effect and a 95 percent confidence interval for it; `estimate` is the region's midpoint and
# `p.value` is 0 when the interval excludes zero and 1 otherwise, so that the default power
# diagnosand is the rate at which the interval excludes zero.
bounds_estimate <- function(data, method) {
  d <- data.frame(Y = data$y_obs, Z1 = as.numeric(data$Z == "polarized"), R1 = data$R1, Attempt = data$Attempt, R2 = data$R2, pid = data$pid)
  out <- tryCatch(
    switch(method,
      ev = attrition::estimator_ev(Y = Y, Z = Z1, R = R1, minY = 0, maxY = 6, alpha = 0.05, data = d),
      ds = attrition::estimator_ds(Y = Y, Z = Z1, R1 = R1, Attempt = Attempt, R2 = R2, minY = 0, maxY = 6, alpha = 0.05, data = d),
      ds_pid = attrition::estimator_ds(Y = Y, Z = Z1, R1 = R1, Attempt = Attempt, R2 = R2, strata = pid, minY = 0, maxY = 6, alpha = 0.05, data = d)),
    error = function(e) NULL)
  if (is.null(out)) out <- c(estimate_lower = NA, estimate_upper = NA, std.error_lower = NA, std.error_upper = NA, conf.low = NA, conf.high = NA)
  data.frame(term = "polarized", estimate = mean(c(out[["estimate_lower"]], out[["estimate_upper"]])), std.error = NA_real_,
    p.value = as.numeric(!(out[["conf.low"]] > 0 | out[["conf.high"]] < 0)), conf.low = out[["conf.low"]], conf.high = out[["conf.high"]],
    estimate_lower = out[["estimate_lower"]], estimate_upper = out[["estimate_upper"]],
    std.error_lower = out[["std.error_lower"]], std.error_upper = out[["std.error_upper"]])
}

design <-
  declare_model(data = schedules[[model]]) +
  declare_inquiry(ATE = mean(Y_Z_polarized - Y_Z_moderate)) +
  declare_assignment(Z = simple_ra(N, prob = 0.5, conditions = c("moderate", "polarized"))) +
  declare_measurement(
    R1 = reveal_outcomes(R1 ~ Z),
    Y = reveal_outcomes(Y ~ Z),
    R2_if_invited = reveal_outcomes(R2 ~ Z)
  ) +
  declare_assignment(
    # The follow-up: among each arm's wave 2 nonrespondents, 50 are drawn at random
    # and invited (all of them if fewer); respondents are never invited.
    Attempt = strata_rs(strata = paste(Z, R1), n_unit = ifelse(R1 == 0, pmin(50, ave(R1 == 0, Z, FUN = sum)), 0))
  ) +
  declare_measurement(
    R2 = as.numeric(Attempt == 1 & R2_if_invited == 1),
    y_obs = ifelse(R1 == 1 | R2 == 1, Y, NA_real_)
  ) +
  declare_estimator(handler = label_estimator(bounds_estimate), method = "ev", inquiry = "ATE", label = "Bounds, no DS") +
  declare_estimator(handler = label_estimator(bounds_estimate), method = "ds", inquiry = "ATE", label = "Bounds + DS") +
  declare_estimator(handler = label_estimator(bounds_estimate), method = "ds_pid", inquiry = "ATE", label = "Bounds + DS + party")

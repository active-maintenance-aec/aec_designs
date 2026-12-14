# Coppock (2017), Study 1: the direct-minus-list estimator ----
# The paper's quantity: the weighted direct-question share minus the list experiment
# estimate, unadjusted or with the list arm means Lin-adjusted for the covariates. The
# direct share is measured on everyone, so it is correlated with both arm means; the
# standard error sums squared influence functions of the three pieces, the analytic
# counterpart of the paper's bootstrap. Under Lin, the influence function of each
# adjusted arm mean is its weighted regression residual plus the covariate-mean term
# (x - xbar)'beta_z, which the full-sample covariate mean contributes for every unit.
# Calls are namespaced, and the function object rather than its name goes into the
# design, because parallel workers attach nothing and see no globals.
direct_minus_list <- function(data, covariates, adjust) {
  w <- data$WEIGHTS
  treated <- data$Z == "treatment"
  x <- scale(as.matrix(data[, covariates]), center = apply(as.matrix(data[, covariates]), 2, weighted.mean, w = w), scale = FALSE)
  arm_fit <- function(in_arm) {
    if (adjust) {
      fit <- lm.wfit(cbind(1, x[in_arm, ]), data$list_Y[in_arm], w[in_arm])
      list(mean = fit$coefficients[[1]], beta = tidyr::replace_na(fit$coefficients[-1], 0), residuals = fit$residuals)
    } else {
      m <- weighted.mean(data$list_Y[in_arm], w[in_arm])
      list(mean = m, beta = rep(0, ncol(x)), residuals = data$list_Y[in_arm] - m)
    }
  }
  fit_t <- arm_fit(treated)
  fit_c <- arm_fit(!treated)
  direct <- weighted.mean(data$direct_Y, w)

  influence <- w * (data$direct_Y - direct) / sum(w) - w * drop(x %*% (fit_t$beta - fit_c$beta)) / sum(w)
  influence[treated] <- influence[treated] - w[treated] * fit_t$residuals / sum(w[treated])
  influence[!treated] <- influence[!treated] + w[!treated] * fit_c$residuals / sum(w[!treated])

  estimate <- direct - (fit_t$mean - fit_c$mean)
  std_error <- sqrt(sum(influence^2) * nrow(data) / (nrow(data) - 1))
  tibble::tibble(term = "direct_minus_list", estimate = estimate, std.error = std_error,
    conf.low = estimate - qnorm(0.975) * std_error, conf.high = estimate + qnorm(0.975) * std_error,
    p.value = 2 * pnorm(-abs(estimate / std_error)))
}

# The paper's adjusted difference (Figure 1, "Adjusted difference"): a weighted logit of the
# direct question and Imai's (2011) weighted NLS list regression (list::ictreg, J = 3), each on
# the paper's twelve covariates, with each model's predictions averaged over respondents
# WITHOUT the survey weights. The weighted average of the logit's fitted values is the weighted
# direct share exactly (the logit's score equations), so the adjustment moves the direct
# estimate only by switching to the unweighted sample. The paper's standard error is a
# bootstrap, so the estimator returns no standard error. NLS fails on some samples (singular
# gradient); those draws return NA. predict.ictreg() reads the formula from the call, so it is
# written out.
published_adjusted_difference <- function(data) {
  direct_fit <- suppressWarnings(stats::glm(
    direct_Y ~ pid_7 + republican + democrat + LV_INDEX_DUMMY + black + hispanic + white + female + educ_1 + educ_2 + educ_3 + USHHI2,
    family = stats::binomial(), weights = WEIGHTS, data = data))
  data <- as.data.frame(data)
  data$Z <- as.numeric(data$Z == "treatment")
  estimate <- tryCatch({
    list_fit <- list::ictreg(
      list_Y ~ pid_7 + republican + democrat + LV_INDEX_DUMMY + black + hispanic + white + female + educ_1 + educ_2 + educ_3 + USHHI2,
      weights = "WEIGHTS", treat = "Z", J = 3, method = "nls", data = data)
    mean(stats::plogis(stats::predict(direct_fit, newdata = data))) - mean(stats::predict(list_fit, newdata = data)$fit)
  }, error = function(e) NA_real_)
  tibble::tibble(term = "direct_minus_list", estimate = estimate, std.error = NA_real_)
}

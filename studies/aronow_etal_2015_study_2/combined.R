# Aronow et al. (2015), Study 2: the combined estimator and the two placebo tests ----
# list::combinedListDirect() is the paper's estimator: the direct-question share plus the
# share answering "no" times the list difference in means among those who answered "no".
# It assumes every respondent who says "yes" directly carries the item on the list. With
# an intercept-only formula it reproduces the paper's Table A2 and Table A5. These functions
# only reshape point estimates and standard errors into the one-row tibble DeclareDesign
# reads; calls are namespaced because parallel workers attach nothing.
tidy_combined <- function(data, formula, treat, direct) {
  fit <- list::combinedListDirect(formula, data = as.data.frame(data), treat = treat, direct = direct)
  estimate <- unname(fit$comb.est)
  std_error <- unname(fit$comb.se)
  tibble::tibble(term = "combined", estimate = estimate, std.error = std_error,
    conf.low = estimate - qnorm(0.975) * std_error, conf.high = estimate + qnorm(0.975) * std_error,
    p.value = 2 * pnorm(-abs(estimate / std_error)))
}

# Placebo Test I: among respondents who say "yes" directly, the list difference in means should
# be 1 (they carry the item on the list), so the test statistic is centered on 1, not 0. The
# estimate is the difference; the p-value is the paper's, against beta = 1.
tidy_placebo_i <- function(data, list, treat, direct) {
  yes <- data[[direct]] == 1
  treated <- data[[list]][yes & data[[treat]] == "treatment"]
  control <- data[[list]][yes & data[[treat]] == "control"]
  estimate <- mean(treated) - mean(control)
  std_error <- sqrt(var(treated) / length(treated) + var(control) / length(control))
  tibble::tibble(term = "placebo_i", estimate = estimate, std.error = std_error,
    conf.low = estimate - qnorm(0.975) * std_error, conf.high = estimate + qnorm(0.975) * std_error,
    p.value = 2 * pnorm(-abs(estimate - 1) / std_error))
}

# Placebo Test II: list assignment should not move the direct answers, so the difference in the
# direct "yes" share between the long-list and short-list arms is tested against 0.
tidy_placebo_ii <- function(data, treat, direct) {
  treated <- data[[direct]][data[[treat]] == "treatment"]
  control <- data[[direct]][data[[treat]] == "control"]
  estimate <- mean(treated) - mean(control)
  std_error <- sqrt(var(treated) / length(treated) + var(control) / length(control))
  tibble::tibble(term = "placebo_ii", estimate = estimate, std.error = std_error,
    conf.low = estimate - qnorm(0.975) * std_error, conf.high = estimate + qnorm(0.975) * std_error,
    p.value = 2 * pnorm(-abs(estimate) / std_error))
}

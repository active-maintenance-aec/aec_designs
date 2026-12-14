# Aronow et al. (2015): the combined list and direct question estimator ----
# list::combinedListDirect() is the paper's estimator: the direct-question share plus the
# share answering "no" times the list difference in means among those who answered "no".
# It assumes every respondent who says "yes" directly carries the item on the list. With
# an intercept-only formula it reproduces the paper's Table 3. This function only reshapes
# its point estimate and standard error into the one-row tibble DeclareDesign reads; calls
# are namespaced because parallel workers attach nothing.
tidy_combined <- function(data, formula, treat, direct) {
  fit <- list::combinedListDirect(formula, data = as.data.frame(data), treat = treat, direct = direct)
  estimate <- unname(fit$comb.est)
  std_error <- unname(fit$comb.se)
  tibble::tibble(term = "combined", estimate = estimate, std.error = std_error,
    conf.low = estimate - qnorm(0.975) * std_error, conf.high = estimate + qnorm(0.975) * std_error,
    p.value = 2 * pnorm(-abs(estimate / std_error)))
}

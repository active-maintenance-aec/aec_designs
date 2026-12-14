# The paper's unadjusted estimator on counts ----
# lm_robust(voted ~ condition, weights = ipw, se_type = "HC2") with ipw the inverse of the arm's share in the unit's
# stratum. Within an arm the weighted fit is the weighted mean, unit i's leverage is w_i / W (W the arm's total weight),
# and the HC2 variance of the arm's mean is sum(w_i^2 e_i^2 / (1 - w_i / W)) / W^2; the difference's variance is the sum
# over arms. Each sum runs over cells (stratum by arm by outcome) times the cell's count. The df is N - 2, as lm_robust's.
# The weights come from the whole analysis set's shares and stay fixed when a CATE subsets it, as in the paper, so
# add_ipw() runs on all cells before any subgroup is taken.

add_ipw <- function(cells) {
  cells |>
    mutate(share = sum(n[condition == "treat"]) / sum(n), .by = strata) |>
    mutate(w = if_else(condition == "treat", 1 / share, 1 / (1 - share))) |>
    select(-share)
}

ipw_estimate <- function(cells) {
  arms <-
    cells |>
    mutate(big_w = sum(n * w), mean = sum(n * w * voted_in_2020) / big_w, .by = condition) |>
    summarize(mean = first(mean), var = sum(n * w^2 * (voted_in_2020 - mean)^2 / (1 - w / big_w)) / first(big_w)^2, n = sum(n), .by = condition)
  treat <- arms |> filter(condition == "treat")
  control <- arms |> filter(condition == "control")
  estimate <- treat$mean - control$mean
  std.error <- sqrt(treat$var + control$var)
  df <- treat$n + control$n - 2
  tibble(estimate = estimate, std.error = std.error, df = df, p.value = 2 * pt(-abs(estimate / std.error), df), conf.low = estimate - qt(0.975, df) * std.error, conf.high = estimate + qt(0.975, df) * std.error)
}

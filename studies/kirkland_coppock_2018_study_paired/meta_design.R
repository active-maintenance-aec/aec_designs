# Kirkland and Coppock (2018): the MTurk and YouGov candidate conjoints, declared as a paired meta-analysis ----
# The unit is a pair: one effect (an attribute level's AMCE in nonpartisan or in partisan elections) estimated in the MTurk
# sample and in the YouGov sample (32 pairs, data.R), the paper's Discussion statistic being their Pearson correlation, 0.95.
# Each effect group (an attribute in one election type, 11 groups) has a group effect; a true MTurk effect is m + a group
# effect + an effect departure, and its true YouGov effect is a + b * (true MTurk effect) + delta. Estimates add normal errors
# at the published SEs (times se_scale, and se_scale_yougov for the YouGov sample alone). Within a sample every estimate shares
# respondents with every other (two regressions of one sample's respondents, one reference category per attribute), so errors
# are correlated at the cluster-robust covariance data.R computes; the two samples share no respondents. Parameters:
#   a, b, sigma_delta: the intercept and slope of true YouGov effects on true MTurk effects and the SD of departures from that
#     line (b = 1, a = 0, sigma_delta = 0 is correspondence; sigma_delta > 0 is equation error).
#   m, sd_group, sd_within: the mean of true MTurk effects, the SD of group effects, and the SD of effect departures.
#   error_cor: the weight on the measured error correlations; 1 is the design as run, 0 independent errors.
#   se_scale, se_scale_yougov: multiples of both samples' SEs (1 / sqrt of a multiple of respondents in both) and of the
#     YouGov SEs alone (a change in only one sample's size, which moves Deming's lambda and nothing about the true effects).
# Inquiries, design-free summaries of the 32 pairs of true effects: the forward slope b (YouGov on MTurk), the reverse slope
# (MTurk on YouGov, inverted), the SD ratio (the geometric mean slope), the correlation of true effects, the SD of departures
# sigma_delta, and the share of pairs whose true difference makes a significant test likely (the expected share of pairs
# with a significant difference). With equation error the first three separate. Answer strategies: the paper's Pearson
# correlation of the estimates; moments net of the sampling error covariance with a percentile interval from 200 bootstraps of
# effect groups (it estimates all five slopes, correlation, and sigma_delta); Deming and OLS slopes; and the share of pairs
# with a significant difference between samples. Benchmark: the share of draws in which the paper's correlation reaches the
# published 0.9494, under correspondence and under no relationship (reach_published). Run from the repository root.

library(tidyverse)
library(DeclareDesign)

pairs <- read_csv("studies/kirkland_coppock_2018_study_paired/output/pairs.csv", show_col_types = FALSE)
error_covariance <- read_csv("studies/kirkland_coppock_2018_study_paired/output/error_covariance.csv", show_col_types = FALSE)
published_correlation <- cor(pairs$estimate_mturk, pairs$estimate_yougov)

# Each sample's error correlation matrix over the 32 pairs, in the order of `pairs` ----
error_matrix <- function(s) {
  e <- error_covariance[error_covariance$sample == s, ]
  v <- matrix(0, nrow(pairs), nrow(pairs), dimnames = list(pairs$key, pairs$key))
  v[cbind(e$a, e$b)] <- e$covariance
  stopifnot(nrow(e) == nrow(pairs)^2, isSymmetric(v, tol = 1e-10))
  r <- stats::cov2cor(v)
  stopifnot(min(eigen(r, symmetric = TRUE, only.values = TRUE)$values) > 0)
  r
}
r_mturk <- error_matrix("mturk")
r_yougov <- error_matrix("yougov")
root_mturk <- t(chol(r_mturk))
root_yougov <- t(chol(r_yougov))

# Row sums of the error covariance matrix, for the error-variance correction ----
error_rowsums <- function(se, r, error_cor) {
  r <- error_cor * r + (1 - error_cor) * diag(nrow(r))
  as.numeric((se %o% se * r) %*% rep(1, length(se)))
}
net_var <- function(x, se, rowsum) {
  n <- length(x)
  stats::var(x) - (sum(se^2) - sum(rowsum) / n) / (n - 1)
}

# Moments of the pairs, net of the sampling error covariance ----
moment_fit <- function(d) {
  v_m <- net_var(d$estimate_mturk, d$se_mturk, d$rowsum_mturk)
  v_y <- net_var(d$estimate_yougov, d$se_yougov, d$rowsum_yougov)
  covariance <- stats::cov(d$estimate_mturk, d$estimate_yougov)
  c(b = if (v_m > 0) covariance / v_m else NA_real_,
    reverse_slope = if (covariance != 0) v_y / covariance else NA_real_,
    sd_ratio = if (v_m > 0) sign(covariance) * sqrt(max(0, v_y) / v_m) else NA_real_,
    correlation = if (v_m > 0 && v_y > 0) covariance / sqrt(v_m * v_y) else NA_real_,
    sigma_delta = if (v_m > 0) sqrt(max(0, v_y - covariance^2 / v_m)) else NA_real_)
}

with_rowsums <- function(d, error_cor = 1) {
  d$rowsum_mturk <- error_rowsums(d$se_mturk, r_mturk, error_cor)
  d$rowsum_yougov <- error_rowsums(d$se_yougov, r_yougov, error_cor)
  d
}
real <- with_rowsums(pairs)
published_fit <- moment_fit(real)
v_within <- {
  # Within-group sum of squares, and each group's error variances and the sum of its covariances (from the correlation matrix)
  cov_mturk <- real$se_mturk %o% real$se_mturk * r_mturk
  g <- real |> mutate(row = row_number()) |> summarize(ssw = sum((estimate_mturk - mean(estimate_mturk))^2), var_sum = sum(se_mturk^2), cov_sum = sum(cov_mturk[row, row]), n = n(), .by = group)
  v_m <- net_var(real$estimate_mturk, real$se_mturk, real$rowsum_mturk)
  min(v_m, max(0, (sum(g$ssw) - sum(g$var_sum - g$cov_sum / g$n)) / (sum(g$n) - nrow(g))))
}
v_m_real <- net_var(real$estimate_mturk, real$se_mturk, real$rowsum_mturk)
published_pars <- list(
  m = mean(real$estimate_mturk), b = published_fit[["b"]], a = mean(real$estimate_yougov) - published_fit[["b"]] * mean(real$estimate_mturk),
  sigma_delta = published_fit[["sigma_delta"]], sd_group = sqrt(v_m_real - v_within), sd_within = sqrt(v_within))

# Drawing the pairs ----
draw_pairs <- local({
  pairs <- pairs
  root_mturk <- root_mturk
  root_yougov <- root_yougov
  error_rowsums <- error_rowsums
  r_mturk <- r_mturk
  r_yougov <- r_yougov
  function(data = NULL, se_scale, se_scale_yougov, m, a, b, sigma_delta, sd_group, sd_within, error_cor) {
    rows <- pairs
    n <- nrow(rows)
    groups <- unique(rows$group)
    j <- match(rows$group, groups)
    rows$tau_mturk <- m + sd_group * stats::rnorm(length(groups))[j] + sd_within * stats::rnorm(n)
    rows$tau_yougov <- a + b * rows$tau_mturk + sigma_delta * stats::rnorm(n)
    rows$se_mturk <- rows$se_mturk * se_scale
    rows$se_yougov <- rows$se_yougov * se_scale * se_scale_yougov
    draw_z <- function(root) sqrt(error_cor) * as.numeric(root %*% stats::rnorm(n)) + sqrt(1 - error_cor) * stats::rnorm(n)
    rows$estimate_mturk <- rows$tau_mturk + rows$se_mturk * draw_z(root_mturk)
    rows$estimate_yougov <- rows$tau_yougov + rows$se_yougov * draw_z(root_yougov)
    rows$rowsum_mturk <- error_rowsums(rows$se_mturk, r_mturk, error_cor)
    rows$rowsum_yougov <- error_rowsums(rows$se_yougov, r_yougov, error_cor)
    rows[, c("key", "group", "tau_mturk", "tau_yougov", "estimate_mturk", "se_mturk", "rowsum_mturk", "estimate_yougov", "se_yougov", "rowsum_yougov")]
  }
})

# Power of a two-sided 0.05 z test at true value tau and SE se
power_at <- function(tau, se) stats::pnorm(tau / se - stats::qnorm(0.975)) + stats::pnorm(-tau / se - stats::qnorm(0.975))

pair_inquiries <- function(data, b, sigma_delta, sd_group, sd_within) {
  v_m <- sd_group^2 + sd_within^2
  covariance <- b * v_m
  v_y <- b^2 * v_m + sigma_delta^2
  tibble::tibble(
    inquiry = c("b", "reverse_slope", "sd_ratio", "correlation", "sigma_delta", "share_different"),
    estimand = c(b, if (covariance == 0) NA_real_ else v_y / covariance, sign(b) * sqrt(v_y / v_m), if (v_y == 0) NA_real_ else covariance / sqrt(v_m * v_y), sigma_delta,
      mean(power_at(data$tau_yougov - data$tau_mturk, sqrt(data$se_mturk^2 + data$se_yougov^2)))))
}

# Answer strategies ----
estimate_rows <- function(inquiry, estimate, std.error = NA_real_, conf.low = NA_real_, conf.high = NA_real_) {
  tibble::tibble(term = inquiry, inquiry = inquiry, estimate = estimate, std.error = std.error, p.value = NA_real_, conf.low = conf.low, conf.high = conf.high)
}

# The paper's statistic: the Pearson correlation of the 32 pairs of estimates
pearson_correlation <- function(data) estimate_rows("correlation", stats::cor(data$estimate_mturk, data$estimate_yougov))

moments_bootstrap <- function(data, boots = 200) {
  point <- moment_fit(data)
  by_group <- split(data, data$group)
  draws <- replicate(boots, moment_fit(dplyr::bind_rows(sample(by_group, length(by_group), replace = TRUE))))
  purrr::map(names(point), \(q) estimate_rows(q, point[[q]], stats::sd(draws[q, ], na.rm = TRUE),
    stats::quantile(draws[q, ], 0.025, na.rm = TRUE, names = FALSE), stats::quantile(draws[q, ], 0.975, na.rm = TRUE, names = FALSE))) |>
    dplyr::bind_rows()
}

deming_slope <- function(data) {
  fit <- tryCatch(deming::deming(estimate_yougov ~ estimate_mturk, ystd = se_yougov, xstd = se_mturk, data = data), error = function(e) NULL)
  if (is.null(fit)) return(estimate_rows("b", NA_real_))
  estimate_rows("b", unname(fit$coefficients[2]), unname(fit$se[2]), fit$ci[2, 1], fit$ci[2, 2])
}

ols_slope <- function(data) {
  fit <- estimatr::lm_robust(estimate_yougov ~ estimate_mturk, data = data)
  estimate_rows("b", unname(fit$coefficients[2]), unname(fit$std.error[2]), fit$conf.low[2], fit$conf.high[2])
}

share_significant <- function(data) {
  z <- (data$estimate_yougov - data$estimate_mturk) / sqrt(data$se_yougov^2 + data$se_mturk^2)
  estimate_rows("share_different", mean(abs(z) > stats::qnorm(0.975)))
}

# Diagnosands ----
# reach_published: the share of simulations whose estimate reaches the paper's published correlation (the benchmark that reads
# the paper's statistic: for the Pearson estimator, how often a design of this kind produces 0.95 or more)
pair_diagnosands <- declare_diagnosands(
  mean_estimand = mean(estimand, na.rm = TRUE), mean_estimate = mean(estimate, na.rm = TRUE), median_estimate = median(estimate, na.rm = TRUE),
  bias = mean(estimate - estimand, na.rm = TRUE), median_error = median(estimate - estimand, na.rm = TRUE), sd_estimate = sd(estimate, na.rm = TRUE),
  rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)), coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
  q05_estimate = quantile(estimate, 0.05, na.rm = TRUE), q95_estimate = quantile(estimate, 0.95, na.rm = TRUE),
  reach_published = mean(estimate >= published_correlation, na.rm = TRUE),
  mean_ci_width = mean(conf.high - conf.low, na.rm = TRUE), failed = mean(is.na(estimate)), keep_defaults = FALSE)

# Parameters: the fitted model ----
se_scale <- 1
se_scale_yougov <- 1
m <- published_pars$m
a <- published_pars$a
b <- published_pars$b
sigma_delta <- published_pars$sigma_delta
sd_group <- published_pars$sd_group
sd_within <- published_pars$sd_within
error_cor <- 1

design <-
  declare_model(handler = draw_pairs, se_scale = se_scale, se_scale_yougov = se_scale_yougov, m = m, a = a, b = b, sigma_delta = sigma_delta, sd_group = sd_group, sd_within = sd_within, error_cor = error_cor) +
  declare_inquiry(handler = pair_inquiries, b = b, sigma_delta = sigma_delta, sd_group = sd_group, sd_within = sd_within) +
  declare_estimator(handler = label_estimator(pearson_correlation), label = "Pearson correlation of estimates (the paper's)") +
  declare_estimator(handler = label_estimator(moments_bootstrap), label = "Moments net of error covariance, group bootstrap") +
  declare_estimator(handler = label_estimator(deming_slope), label = "Deming") +
  declare_estimator(handler = label_estimator(ols_slope), label = "OLS") +
  declare_estimator(handler = label_estimator(share_significant), label = "Share significantly different")

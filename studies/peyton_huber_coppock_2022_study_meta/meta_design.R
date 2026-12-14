# Peyton, Huber, and Coppock (2022): pre-COVID and COVID-era effects, declared as a paired meta-analysis, one panel at a time ----
# The unit is a point of the paper's Figures 2 and 3: one effect's pre-COVID summary (x) and its COVID-era Lucid summary
# (y). Within a panel, each effect group (a study group in the non-conjoint panel, an attribute in the conjoint panel) has
# a group effect; each true pre-COVID effect is m + a group effect + an effect departure, and its true COVID-era effect
# is a + b * (true pre-COVID effect) + delta. Estimates add normal errors at the published summary SEs (times se_scale),
# correlated within a sample among effects that share respondents (error_cov.R: the covariance of the fixed-effect pools,
# from per-survey covariances of outcomes of one treatment, arms against one control, and the 41 AMCEs of one conjoint
# regression). The two samples are different respondents, so their errors are independent. Parameters:
#   panel: "nonconjoint" (Figure 2, 28 effects, Glass's delta) or "conjoint" (Figure 3, 41 AMCEs).
#   a, b, sigma_delta: the intercept and slope of true COVID-era effects on true pre-COVID effects, and the SD of departures.
#   m, sd_group, sd_within: the mean of true pre-COVID effects and the SDs of group effects and effect departures.
#   error_cor: the weight on the published-pool error correlations; 1, the default, is the design as run, 0 independent.
#   se_scale: a multiple of every SE (1 / sqrt of a multiple of respondents in both samples).
# Inquiries: the slope b; the ratio of mean true effects (a + b m) / m, which the paper's "on average, 73% as large"
# describes; the mean over pairs whose true effects share a sign of the ratio of true effects (a property of the drawn
# pairs, the paper's wording taken literally, which a true effect near zero makes long-tailed); the correlation of true effects, b V / sqrt(V (b^2 V + sigma_delta^2)) with V = sd_group^2 + sd_within^2;
# and two properties of the drawn pairs: the expected number of pairs whose estimates share a sign, and the expected
# number whose difference is significant at 0.05 (the sum over pairs of the power of the paper's z test at the true
# difference). Unchanged effects are a = 0, b = 1, sigma_delta = 0.
# Answer strategies: the paper's mean ratio of estimates over the pairs signed alike, its count of pairs signed alike, and
# its counts of significant differences (unadjusted and Benjamini-Hochberg within the panel); the ratio of mean estimates;
# moments net of the sampling error covariance (as in the Coppock 2022 page), with a percentile interval from 200
# bootstraps of whole effect groups; and Deming regression (the Coppock-Leeper-Mullinix page's estimator).
# In the conjoint panel every AMCE shares respondents, so the attribute bootstrap resamples units whose errors are
# correlated across attributes as well as within them. Run from the repository root.

library(tidyverse)
library(DeclareDesign)

pairs <- read_csv("studies/peyton_huber_coppock_2022_study_meta/output/pairs.csv", show_col_types = FALSE)
error_covariance <- read_csv("studies/peyton_huber_coppock_2022_study_meta/output/error_covariance.csv", col_types = "ccccdd")
panels <- c("nonconjoint", "conjoint")

# Each panel's effects, effect groups, and, for each sample, the error correlation matrix over all its effects ----
error_matrix <- function(effects, s) {
  r <- diag(length(effects))
  dimnames(r) <- list(effects, effects)
  e <- error_covariance[error_covariance$sample == s & error_covariance$effect_a != error_covariance$effect_b & error_covariance$effect_a %in% effects, ]
  r[cbind(e$effect_a, e$effect_b)] <- e$correlation
  r[cbind(e$effect_b, e$effect_a)] <- e$correlation
  stopifnot(min(eigen(r, symmetric = TRUE, only.values = TRUE)$values) > 0)
  r
}
panel_data <- map(set_names(panels), \(p) {
  x <- pairs[pairs$panel == p, ]
  x$group <- if (p == "conjoint") x$attribute else x$cluster
  r <- map(c(pre = "pre", ycls = "ycls"), \(s) error_matrix(x$effect, s))
  list(pairs = x, r = r, root = map(r, \(m) t(chol(m))))
})

# Row sums of the error covariance matrix, for the error-variance correction: the sum of all covariances of a set of
# effects is the sum of their row sums. In a resample of groups each row keeps its row sum over the whole panel.
error_rowsums <- function(se, r, error_cor) {
  r <- error_cor * r + (1 - error_cor) * diag(nrow(r))
  as.numeric((se %o% se * r) %*% rep(1, length(se)))
}

# Moments of a set of points, net of the sampling error covariance ----
net_var <- function(x, se, rowsum) {
  n <- length(x)
  stats::var(x) - (sum(se^2) - sum(rowsum) / n) / (n - 1)
}
moment_fit <- function(d) {
  v_pre <- net_var(d$estimate_pre, d$se_pre, d$rowsum_pre)
  v_ycls <- net_var(d$estimate_ycls, d$se_ycls, d$rowsum_ycls)
  covariance <- stats::cov(d$estimate_pre, d$estimate_ycls)
  c(b = if (v_pre > 0) covariance / v_pre else NA_real_,
    correlation = if (v_pre > 0 && v_ycls > 0) covariance / sqrt(v_pre * v_ycls) else NA_real_,
    ratio_of_means = mean(d$estimate_ycls) / mean(d$estimate_pre))
}

# Published parameters of each panel, by those moments on the real data with the published-pool error covariances ----
with_rowsums <- function(d, r, error_cor) {
  d$rowsum_pre <- error_rowsums(d$se_pre, r$pre, error_cor)
  d$rowsum_ycls <- error_rowsums(d$se_ycls, r$ycls, error_cor)
  d
}
published_pars <-
  map(panels, \(p) {
    d <- with_rowsums(panel_data[[p]]$pairs, panel_data[[p]]$r, 1)
    v_pre <- net_var(d$estimate_pre, d$se_pre, d$rowsum_pre)
    v_ycls <- net_var(d$estimate_ycls, d$se_ycls, d$rowsum_ycls)
    covariance <- stats::cov(d$estimate_pre, d$estimate_ycls)
    b <- covariance / v_pre
    # The within-group variance of true pre-COVID effects: squared deviations from group means, net of their expected
    # sampling part (the within-group sum of error variances less the sum of the group's covariances over its size), over
    # n minus the number of groups. Groups of one effect carry no within information.
    group_cov <- d |> summarize(
      ssw = sum((estimate_pre - mean(estimate_pre))^2), var_sum = sum(se_pre^2),
      cov_sum = sum((se_pre %o% se_pre * panel_data[[p]]$r$pre[effect, effect])), n = n(), .by = group)
    v_within <- min(v_pre, max(0, (sum(group_cov$ssw) - sum(group_cov$var_sum - group_cov$cov_sum / group_cov$n)) / (sum(group_cov$n) - nrow(group_cov))))
    tibble(panel = p, m = mean(d$estimate_pre), b = b, a = mean(d$estimate_ycls) - b * mean(d$estimate_pre),
      sigma_delta = sqrt(max(0, v_ycls - covariance^2 / v_pre)), sd_group = sqrt(v_pre - v_within), sd_within = sqrt(v_within))
  }) |>
  list_rbind()

# Drawing the points ----
draw_points <- local({
  panel_data <- panel_data
  error_rowsums <- error_rowsums
  function(data = NULL, panel, se_scale, m, a, b, sigma_delta, sd_group, sd_within, error_cor) {
    pd <- panel_data[[panel]]
    rows <- pd$pairs
    n <- nrow(rows)
    groups <- unique(rows$group)
    j <- match(rows$group, groups)
    rows$tau_pre <- m + sd_group * stats::rnorm(length(groups))[j] + sd_within * stats::rnorm(n)
    rows$tau_ycls <- a + b * rows$tau_pre + sigma_delta * stats::rnorm(n)
    rows$se_pre <- rows$se_pre * se_scale
    rows$se_ycls <- rows$se_ycls * se_scale
    draw_z <- function(s) sqrt(error_cor) * as.numeric(pd$root[[s]] %*% stats::rnorm(n)) + sqrt(1 - error_cor) * stats::rnorm(n)
    rows$estimate_pre <- rows$tau_pre + rows$se_pre * draw_z("pre")
    rows$estimate_ycls <- rows$tau_ycls + rows$se_ycls * draw_z("ycls")
    rows$rowsum_pre <- error_rowsums(rows$se_pre, pd$r$pre, error_cor)
    rows$rowsum_ycls <- error_rowsums(rows$se_ycls, pd$r$ycls, error_cor)
    rows[, c("group", "effect", "tau_pre", "tau_ycls", "estimate_pre", "se_pre", "rowsum_pre", "estimate_ycls", "se_ycls", "rowsum_ycls")]
  }
})

# Power of a two-sided 0.05 z test at true value tau and SE se
power_at <- function(tau, se) stats::pnorm(tau / se - stats::qnorm(0.975)) + stats::pnorm(-tau / se - stats::qnorm(0.975))

pair_inquiries <- function(data, m, a, b, sigma_delta, sd_group, sd_within) {
  v <- sd_group^2 + sd_within^2
  p_pre <- stats::pnorm(data$tau_pre / data$se_pre)
  p_ycls <- stats::pnorm(data$tau_ycls / data$se_ycls)
  same <- sign(data$tau_pre) == sign(data$tau_ycls)
  tibble::tibble(
    inquiry = c("b", "ratio_of_means", "mean_true_ratio", "correlation", "same_sign", "significant_differences"),
    estimand = c(b, (a + b * m) / m, mean(data$tau_ycls[same] / data$tau_pre[same]), b * v / sqrt(v * (b^2 * v + sigma_delta^2)),
      sum(p_pre * p_ycls + (1 - p_pre) * (1 - p_ycls)),
      sum(power_at(data$tau_ycls - data$tau_pre, sqrt(data$se_pre^2 + data$se_ycls^2)))))
}

# Answer strategies ----
estimate_rows <- function(inquiry, estimate, std.error = NA_real_, conf.low = NA_real_, conf.high = NA_real_) {
  tibble::tibble(term = inquiry, inquiry = inquiry, estimate = estimate, std.error = std.error, p.value = NA_real_, conf.low = conf.low, conf.high = conf.high)
}

# The paper's mean of the ratio of estimates, over pairs whose estimates share a sign
mean_ratio <- function(data) {
  same <- sign(data$estimate_ycls) == sign(data$estimate_pre)
  estimate_rows(c("ratio_of_means", "mean_true_ratio"), mean(data$estimate_ycls[same] / data$estimate_pre[same]))
}

same_sign_count <- function(data) estimate_rows("same_sign", sum(sign(data$estimate_ycls) == sign(data$estimate_pre)))

# The paper's z test of each difference, counted unadjusted and after Benjamini-Hochberg within the panel
difference_p <- function(data) {
  z <- (data$estimate_ycls - data$estimate_pre) / sqrt(data$se_pre^2 + data$se_ycls^2)
  2 * stats::pnorm(-abs(z))
}
significant_count <- function(data) estimate_rows("significant_differences", sum(difference_p(data) < 0.05))
significant_count_fdr <- function(data) estimate_rows("significant_differences", sum(stats::p.adjust(difference_p(data), method = "fdr") < 0.05))

ratio_of_mean_estimates <- function(data) estimate_rows("ratio_of_means", mean(data$estimate_ycls) / mean(data$estimate_pre))

moments_bootstrap <- function(data, boots = 200) {
  point <- moment_fit(data)
  by_group <- split(data, data$group)
  draws <- replicate(boots, moment_fit(dplyr::bind_rows(sample(by_group, length(by_group), replace = TRUE))))
  purrr::map(names(point), \(q) estimate_rows(q, point[[q]], stats::sd(draws[q, ], na.rm = TRUE),
    stats::quantile(draws[q, ], 0.025, na.rm = TRUE, names = FALSE), stats::quantile(draws[q, ], 0.975, na.rm = TRUE, names = FALSE))) |>
    dplyr::bind_rows()
}

deming_slope <- function(data) {
  fit <- tryCatch(deming::deming(estimate_ycls ~ estimate_pre, ystd = se_ycls, xstd = se_pre, data = data), error = function(e) NULL)
  if (is.null(fit)) return(estimate_rows("b", NA_real_))
  estimate_rows("b", unname(fit$coefficients[2]), unname(fit$se[2]), fit$ci[2, 1], fit$ci[2, 2])
}

# Diagnosands, over the simulations in which an estimate was made ----
pair_diagnosands <- declare_diagnosands(
  mean_estimand = mean(estimand, na.rm = TRUE), mean_estimate = mean(estimate, na.rm = TRUE), median_estimate = median(estimate, na.rm = TRUE),
  bias = mean(estimate - estimand, na.rm = TRUE), median_error = median(estimate - estimand, na.rm = TRUE), sd_estimate = sd(estimate, na.rm = TRUE),
  rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)), coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
  q05_estimate = quantile(estimate, 0.05, na.rm = TRUE), q95_estimate = quantile(estimate, 0.95, na.rm = TRUE),
  mean_ci_width = mean(conf.high - conf.low, na.rm = TRUE), failed = mean(is.na(estimate)), keep_defaults = FALSE)

# Parameters: the fitted model of the non-conjoint panel; meta_diagnose.R redesigns to each panel's own ----
panel <- "nonconjoint"
pars <- published_pars[published_pars$panel == panel, ]
se_scale <- 1
m <- pars$m
a <- pars$a
b <- pars$b
sigma_delta <- pars$sigma_delta
sd_group <- pars$sd_group
sd_within <- pars$sd_within
error_cor <- 1

design <-
  declare_model(handler = draw_points, panel = panel, se_scale = se_scale, m = m, a = a, b = b, sigma_delta = sigma_delta, sd_group = sd_group, sd_within = sd_within, error_cor = error_cor) +
  declare_inquiry(handler = pair_inquiries, m = m, a = a, b = b, sigma_delta = sigma_delta, sd_group = sd_group, sd_within = sd_within) +
  declare_estimator(handler = label_estimator(mean_ratio), label = "Mean ratio, pairs signed alike (the paper's)") +
  declare_estimator(handler = label_estimator(same_sign_count), label = "Pairs signed alike (the paper's)") +
  declare_estimator(handler = label_estimator(significant_count), label = "Significant differences (the paper's)") +
  declare_estimator(handler = label_estimator(significant_count_fdr), label = "Significant differences, BH (the paper's)") +
  declare_estimator(handler = label_estimator(ratio_of_mean_estimates), label = "Ratio of mean estimates") +
  declare_estimator(handler = label_estimator(moments_bootstrap), label = "Moments net of error covariance, group bootstrap") +
  declare_estimator(handler = label_estimator(deming_slope), label = "Deming")

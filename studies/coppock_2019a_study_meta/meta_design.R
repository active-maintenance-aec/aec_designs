# Coppock (2019), fifteen experiments replicated on Mechanical Turk, declared as a paired meta-analysis ----
# The unit is a pair: one standardized coefficient estimated in an original study's sample and in its MTurk replication.
# Each study's true MTurk effects are a study effect plus an effect-level departure; each true original effect is
# a + b * (true MTurk effect) + delta. Estimates add normal errors at the published SEs (times se_scale). Parameters:
#   b, a: the slope and intercept of true original effects on true MTurk effects (a moves no inquiry and stays 0).
#   sigma_delta: the SD of delta, how far true original effects depart from the line.
#   delta_study_share: the share of sigma_delta^2 that is a departure shared by a study's effects.
#   sd_study, sd_within: the SDs of true MTurk study effects and of effect departures within a study.
#   error_cor: the weight on the bootstrap correlation of sampling errors among one study's estimates in one sample
#     (error_cov.R: shared respondents, shared controls, and two outcomes of one treatment); the samples are independent.
#     1, the default, is the design as run; 0 is independent errors.
#   k: the number of studies, resampled whole with their effects, SEs, and error correlations (NA is the published 12).
#   se_scale_orig: a further multiple of the original SEs alone, which changes the ratio of the two samples' sampling
#     variances (Deming's lambda) and the original studies' power, and nothing about the true effects.
# Inquiries: the forward slope b (original on MTurk, the axes of the paper's Figure 3), the reverse slope
# var(tau_orig) / cov, the SD ratio sign(b) sd(tau_orig) / sd(tau_mt), the correlation of true effects (the paper's
# headline target), and sigma_delta, all functions of V = sd_study^2 + sd_within^2, cov = b V, and
# var(tau_orig) = b^2 V + sigma_delta^2. One more is a property of the drawn pairs: the expected significance agreement,
# the mean over pairs of P(both significant) + P(both not), with each probability the power of a two-sided 0.05 test at
# the pair's true effect and SE. It is what the paper's replication rate estimates. Answer strategies: the paper's Pearson
# correlation, its replication rate, and its Figure 3 line (original on MTurk, weighted by 1 / se_mt^2); a method-of-
# moments fit of every summary with a cluster bootstrap on study; and Deming (the Coppock-Leeper-Mullinix page's estimator).
# Run from the repository root.

library(tidyverse)
library(DeclareDesign)

pairs <- read_csv("studies/coppock_2019a_study_meta/output/pairs.csv", show_col_types = FALSE)
error_correlation <- read_csv("studies/coppock_2019a_study_meta/output/error_correlation.csv", show_col_types = FALSE)

# A square root of each study's bootstrap error correlation matrix in each sample, rows in the order of `pairs` ----
error_root <- function(s, context) {
  effects <- pairs$pair[pairs$study == s]
  r <- diag(length(effects))
  dimnames(r) <- list(effects, effects)
  e <- error_correlation[error_correlation$study == s & error_correlation$context == context, ]
  r[cbind(e$pair_a, e$pair_b)] <- e$correlation
  r[cbind(e$pair_b, e$pair_a)] <- e$correlation
  stopifnot(min(eigen(r, symmetric = TRUE, only.values = TRUE)$values) > 0)
  t(chol(r))
}
error_roots <- map(set_names(unique(pairs$study)), \(s) list(mt = error_root(s, "mt"), orig = error_root(s, "orig")))

# Published parameters, by moments of the estimates net of their sampling variances ----
study_means <- pairs |> summarize(mean_mt = mean(estimate_mt), mean_se2 = mean(se_mt^2) / n(), .by = study)
moments <-
  pairs |>
  summarize(
    var_mt = var(estimate_mt) - mean(se_mt^2), var_orig = var(estimate_orig) - mean(se_orig^2),
    cov = cov(estimate_mt, estimate_orig), mean_mt = mean(estimate_mt), mean_orig = mean(estimate_orig))
published_pars <- list(
  b = moments$cov / moments$var_mt,
  sigma_delta = sqrt(max(0, moments$var_orig - moments$cov^2 / moments$var_mt)),
  m = mean(study_means$mean_mt),
  sd_study = sqrt(max(0, var(study_means$mean_mt) - mean(study_means$mean_se2))))
# The moment split of V between studies and effects within them is noisy with 12 studies; the total is what the inquiries
# use, so the within-study SD is set to make sd_study^2 + sd_within^2 equal the net MTurk variance
published_pars$sd_within <- sqrt(max(0, moments$var_mt - published_pars$sd_study^2))

# Drawing the pairs ----
draw_pairs <- local({
  pairs <- pairs
  error_roots <- error_roots
  function(data = NULL, k, se_scale, se_scale_orig = 1, m, b, a, sigma_delta, delta_study_share, sd_study, sd_within, error_cor) {
    studies <- unique(pairs$study)
    drawn <- if (is.na(k) || k == length(studies)) studies else sample(studies, k, replace = TRUE)
    rows <- purrr::imap(drawn, \(s, copy) {
      x <- pairs[pairs$study == s, ]
      x$study_key <- paste0("s", copy)
      x$source_study <- s
      x
    }) |>
      dplyr::bind_rows()
    keys <- unique(rows$study_key)
    j <- match(rows$study_key, keys)
    n <- nrow(rows)
    rows$tau_mt <- m + sd_study * stats::rnorm(length(keys))[j] + sd_within * stats::rnorm(n)
    rows$delta <- sigma_delta * (sqrt(delta_study_share) * stats::rnorm(length(keys))[j] + sqrt(1 - delta_study_share) * stats::rnorm(n))
    rows$tau_orig <- a + b * rows$tau_mt + rows$delta
    rows$se_mt <- rows$se_mt * se_scale
    rows$se_orig <- rows$se_orig * se_scale * se_scale_orig
    # Sampling errors: error_cor times the bootstrap correlations within a study and sample
    draw_z <- function(context) {
      z <- stats::rnorm(n)
      if (error_cor == 0) return(z)
      for (i in split(seq_len(n), rows$study_key)) {
        root <- error_roots[[rows$source_study[i[1]]]][[context]]
        z[i] <- sqrt(error_cor) * as.numeric(root %*% stats::rnorm(length(i))) + sqrt(1 - error_cor) * z[i]
      }
      z
    }
    rows$estimate_mt <- rows$tau_mt + rows$se_mt * draw_z("mt")
    rows$estimate_orig <- rows$tau_orig + rows$se_orig * draw_z("orig")
    rows[, c("study_key", "pair", "tau_mt", "tau_orig", "estimate_mt", "se_mt", "estimate_orig", "se_orig")] |>
      dplyr::rename(study = study_key)
  }
})

# Power of a two-sided 0.05 test at true effect tau and SE se
power_at <- function(tau, se) stats::pnorm(tau / se - stats::qnorm(0.975)) + stats::pnorm(-tau / se - stats::qnorm(0.975))

pair_inquiries <- function(data, b, sigma_delta, sd_study, sd_within) {
  v_mt <- sd_study^2 + sd_within^2
  covariance <- b * v_mt
  v_orig <- b^2 * v_mt + sigma_delta^2
  p_mt <- power_at(data$tau_mt, data$se_mt)
  p_orig <- power_at(data$tau_orig, data$se_orig)
  tibble::tibble(
    inquiry = c("b", "sigma_delta", "reverse_slope", "sd_ratio", "correlation", "significance_agreement"),
    estimand = c(b, sigma_delta, if (covariance == 0) NA_real_ else v_orig / covariance, sign(b) * sqrt(v_orig / v_mt),
      if (v_orig == 0) NA_real_ else covariance / sqrt(v_mt * v_orig),
      mean(p_mt * p_orig + (1 - p_mt) * (1 - p_orig))))
}

# Answer strategies ----
estimate_rows <- function(inquiry, estimate, std.error = NA_real_, conf.low = NA_real_, conf.high = NA_real_) {
  tibble::tibble(term = inquiry, inquiry = inquiry, estimate = estimate, std.error = std.error, p.value = NA_real_, conf.low = conf.low, conf.high = conf.high)
}

pearson <- function(data) estimate_rows("correlation", stats::cor(data$estimate_mt, data$estimate_orig))

# The paper's replication rate: the share of pairs whose significance at 0.05 agrees across samples, sign ignored
significance_agreement <- function(data) {
  sig_mt <- abs(data$estimate_mt / data$se_mt) > stats::qnorm(0.975)
  sig_orig <- abs(data$estimate_orig / data$se_orig) > stats::qnorm(0.975)
  estimate_rows("significance_agreement", mean(sig_mt == sig_orig))
}

# The paper's Figure 3 line: original on MTurk, weighted by the inverse MTurk variance, with lm's classical interval
# (stat_smooth's)
figure_3_line <- function(data) {
  fit <- estimatr::lm_robust(estimate_orig ~ estimate_mt, weights = 1 / se_mt^2, data = data, se_type = "classical")
  estimate_rows("b", unname(fit$coefficients[2]), unname(fit$std.error[2]), fit$conf.low[2], fit$conf.high[2])
}

deming_slope <- function(data) {
  fit <- tryCatch(deming::deming(estimate_orig ~ estimate_mt, ystd = se_orig, xstd = se_mt, data = data), error = function(e) NULL)
  if (is.null(fit)) return(estimate_rows("b", NA_real_))
  estimate_rows("b", unname(fit$coefficients[2]), unname(fit$se[2]), fit$ci[2, 1], fit$ci[2, 2])
}

# Method of moments over all pairs, percentile CI from a cluster bootstrap that resamples whole studies. A net variance at
# or below zero leaves the slopes and correlation undefined, and the draw returns NA for them
moment_fit <- function(d) {
  var_mt <- stats::var(d$estimate_mt) - mean(d$se_mt^2)
  covariance <- stats::cov(d$estimate_mt, d$estimate_orig)
  var_orig <- stats::var(d$estimate_orig) - mean(d$se_orig^2)
  ok <- var_mt > 0 && var_orig > 0
  c(b = if (var_mt > 0) covariance / var_mt else NA_real_,
    sigma_delta = if (var_mt > 0) sqrt(max(0, var_orig - covariance^2 / var_mt)) else NA_real_,
    reverse_slope = if (ok) var_orig / covariance else NA_real_,
    sd_ratio = if (ok) sign(covariance) * sqrt(var_orig / var_mt) else NA_real_,
    correlation = if (ok) covariance / sqrt(var_mt * var_orig) else NA_real_)
}

moments_bootstrap <- function(data, boots = 200) {
  point <- moment_fit(data)
  by_study <- split(data, data$study)
  draws <- replicate(boots, moment_fit(dplyr::bind_rows(sample(by_study, length(by_study), replace = TRUE))))
  purrr::map(names(point), \(q) estimate_rows(q, point[[q]], stats::sd(draws[q, ], na.rm = TRUE),
    stats::quantile(draws[q, ], 0.025, na.rm = TRUE, names = FALSE), stats::quantile(draws[q, ], 0.975, na.rm = TRUE, names = FALSE))) |>
    dplyr::bind_rows()
}

# Diagnosands, over the simulations in which an estimate was made. The two shares read the published 0.85 and 72.5
# percent as tests: how often a draw's estimate reaches the published correlation, and how often its agreement is as low
# as the published rate ----
meta_diagnosands <- declare_diagnosands(
  mean_estimand = mean(estimand, na.rm = TRUE), mean_estimate = mean(estimate, na.rm = TRUE), median_estimate = median(estimate, na.rm = TRUE),
  bias = mean(estimate - estimand, na.rm = TRUE), median_error = median(estimate - estimand, na.rm = TRUE), sd_estimate = sd(estimate, na.rm = TRUE),
  rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)), coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
  reject_0 = mean(conf.low > 0 | conf.high < 0, na.rm = TRUE), share_at_or_above_0.85 = mean(estimate >= 0.85, na.rm = TRUE),
  share_at_or_below_0.725 = mean(estimate <= 0.725, na.rm = TRUE),
  mean_ci_width = mean(conf.high - conf.low, na.rm = TRUE), failed = mean(is.na(estimate)), keep_defaults = FALSE)

# Parameters: the published model is the fitted one, with the error correlations of the design as run ----
k <- NA_real_
se_scale <- 1
se_scale_orig <- 1
m <- published_pars$m
b <- published_pars$b
a <- 0
sigma_delta <- published_pars$sigma_delta
delta_study_share <- 0
sd_study <- published_pars$sd_study
sd_within <- published_pars$sd_within
error_cor <- 1

design <-
  declare_model(handler = draw_pairs, k = k, se_scale = se_scale, se_scale_orig = se_scale_orig, m = m, b = b, a = a, sigma_delta = sigma_delta, delta_study_share = delta_study_share, sd_study = sd_study, sd_within = sd_within, error_cor = error_cor) +
  declare_inquiry(handler = pair_inquiries, b = b, sigma_delta = sigma_delta, sd_study = sd_study, sd_within = sd_within) +
  declare_estimator(handler = label_estimator(pearson), label = "Pearson (the paper's)") +
  declare_estimator(handler = label_estimator(significance_agreement), label = "Replication rate (the paper's)") +
  declare_estimator(handler = label_estimator(figure_3_line), label = "Figure 3 line (the paper's)") +
  declare_estimator(handler = label_estimator(moments_bootstrap), label = "Moments, study bootstrap") +
  declare_estimator(handler = label_estimator(deming_slope), label = "Deming, all pairs")

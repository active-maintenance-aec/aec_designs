# Coppock and Green (2015), twelve lab-field study pairs, declared as a paired meta-analysis ----
# The unit is a pair: one treatment effect, standardized by its control group's SD, estimated in a lab study and in its
# field counterpart. Each study's true lab effects are a study effect plus an effect-level departure; each true field effect
# is a + b * (true lab effect) + delta. Estimates add normal errors at the published SEs (times se_scale). Parameters:
#   b, a: the slope and intercept of true field effects on true lab effects (a moves no inquiry and stays 0).
#   sigma_delta: the SD of delta, how far true field effects depart from the line.
#   delta_study_share: the share of sigma_delta^2 that is a departure shared by a study's effects.
#   sd_study, sd_within: the SDs of true lab study effects and of effect departures within a study.
#   error_cor: the weight on the shared-control correlation of sampling errors among one study's effects in one context
#     (1 / n_control over the product of the two SEs, data.R); the lab and field samples are independent. 1, the default,
#     is the design as run (standing decision: estimates that share a control are drawn with their covariance); 0 is
#     independent errors.
#   k: the number of studies, resampled whole with their effects, SEs, and error correlations (NA is the published 12).
#   se_scale_lab: a further multiple of the lab SEs alone, which changes the ratio of the two contexts' sampling variances
#     (Deming's lambda) and nothing about the true effects.
# Inquiries: with equation error the cloud of true effects has more than one slope, so the declared summaries are all
# functions of V = sd_study^2 + sd_within^2, cov = b V, and var(tau_field) = b^2 V + sigma_delta^2: the forward slope b
# (field on lab), the reverse slope var(tau_field) / cov (lab on field, inverted), the SD ratio sign(b) sd(tau_field) /
# sd(tau_lab), the correlation of true effects (the paper's target), and sigma_delta. One more is a property of the drawn
# pairs rather than of the model: the rank correlation of the 21 true effects, which is what the paper's Spearman
# coefficient would be with no sampling error. Answer strategies: the paper's Spearman and Pearson correlations of the
# estimates, its disattenuated correlation (Pearson divided by the geometric mean of two simulated reliabilities, with
# the reliability as the reproduction corrects it and as footnote 7 squares it), a method-of-moments fit of every summary
# with a cluster bootstrap on study, and, for the slope, a Deming fit (not in the paper; the CLM page's estimator) and OLS.
# Run from the repository root.

library(tidyverse)
library(DeclareDesign)

pairs <- read_csv("studies/coppock_green_2015_study_meta/output/pairs.csv", show_col_types = FALSE)
error_correlation <- read_csv("studies/coppock_green_2015_study_meta/output/error_correlation.csv", show_col_types = FALSE)

# A square root of each study's shared-control error correlation matrix in each context, rows in the order of `pairs` ----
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
error_roots <- map(set_names(unique(pairs$study)), \(s) list(lab = error_root(s, "lab"), field = error_root(s, "field")))

# Published parameters, by moments of the estimates net of their sampling variances ----
study_means <- pairs |> summarize(mean_lab = mean(estimate_lab), mean_se2 = mean(se_lab^2) / n(), .by = study)
moments <-
  pairs |>
  summarize(
    var_lab = var(estimate_lab) - mean(se_lab^2), var_field = var(estimate_field) - mean(se_field^2),
    cov = cov(estimate_lab, estimate_field), mean_lab = mean(estimate_lab), mean_field = mean(estimate_field))
published_pars <- list(
  b = moments$cov / moments$var_lab,
  sigma_delta = sqrt(moments$var_field - moments$cov^2 / moments$var_lab),
  m = mean(study_means$mean_lab),
  sd_study = sqrt(max(0, var(study_means$mean_lab) - mean(study_means$mean_se2))),
  sd_within = sqrt(max(0, pairs |> mutate(x = estimate_lab - mean(estimate_lab), .by = study) |> filter(n() > 1, .by = study) |> summarize(v = var(x) - mean(se_lab^2)) |> pull(v))))
# The moment split of V between studies and effects within them is noisy with 12 studies; the total is what the inquiries
# use, so the within-study SD is set to make sd_study^2 + sd_within^2 equal the net lab variance
published_pars$sd_within <- sqrt(max(0, moments$var_lab - published_pars$sd_study^2))

# Drawing the pairs ----
draw_pairs <- local({
  pairs <- pairs
  error_roots <- error_roots
  function(data = NULL, k, se_scale, se_scale_lab = 1, m, b, a, sigma_delta, delta_study_share, sd_study, sd_within, error_cor) {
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
    rows$tau_lab <- m + sd_study * stats::rnorm(length(keys))[j] + sd_within * stats::rnorm(n)
    rows$delta <- sigma_delta * (sqrt(delta_study_share) * stats::rnorm(length(keys))[j] + sqrt(1 - delta_study_share) * stats::rnorm(n))
    rows$tau_field <- a + b * rows$tau_lab + rows$delta
    rows$se_lab <- rows$se_lab * se_scale * se_scale_lab
    rows$se_field <- rows$se_field * se_scale
    # Sampling errors: error_cor times the shared-control correlations within a study and context
    draw_z <- function(context) {
      z <- stats::rnorm(n)
      if (error_cor == 0) return(z)
      for (i in split(seq_len(n), rows$study_key)) {
        root <- error_roots[[rows$source_study[i[1]]]][[context]]
        z[i] <- sqrt(error_cor) * as.numeric(root %*% stats::rnorm(length(i))) + sqrt(1 - error_cor) * z[i]
      }
      z
    }
    rows$estimate_lab <- rows$tau_lab + rows$se_lab * draw_z("lab")
    rows$estimate_field <- rows$tau_field + rows$se_field * draw_z("field")
    rows[, c("study_key", "pair", "tau_lab", "tau_field", "estimate_lab", "se_lab", "estimate_field", "se_field")] |>
      dplyr::rename(study = study_key)
  }
})

pair_inquiries <- function(data, b, sigma_delta, sd_study, sd_within) {
  v_lab <- sd_study^2 + sd_within^2
  covariance <- b * v_lab
  v_field <- b^2 * v_lab + sigma_delta^2
  tibble::tibble(
    inquiry = c("b", "sigma_delta", "reverse_slope", "sd_ratio", "correlation", "rank_correlation_sample"),
    estimand = c(b, sigma_delta, if (covariance == 0) NA_real_ else v_field / covariance, sign(b) * sqrt(v_field / v_lab),
      if (v_field == 0) NA_real_ else covariance / sqrt(v_lab * v_field),
      stats::cor(data$tau_lab, data$tau_field, method = "spearman")))
}

# Answer strategies ----
estimate_rows <- function(inquiry, estimate, std.error = NA_real_, conf.low = NA_real_, conf.high = NA_real_) {
  tibble::tibble(term = inquiry, inquiry = inquiry, estimate = estimate, std.error = std.error, p.value = NA_real_, conf.low = conf.low, conf.high = conf.high)
}

# The paper's Spearman coefficient, reported as an estimate of the correlation of true effects and of the drawn pairs'
# rank correlation
spearman <- function(data) {
  r <- stats::cor(data$estimate_lab, data$estimate_field, method = "spearman")
  dplyr::bind_rows(estimate_rows("correlation", r), estimate_rows("rank_correlation_sample", r))
}

pearson <- function(data) estimate_rows("correlation", stats::cor(data$estimate_lab, data$estimate_field))

# The paper's disattenuation: reliability is the mean correlation between two draws of every effect around its estimate;
# 1,000 draws here (the paper's 10,000 move the mean by Monte Carlo error alone)
disattenuated <- function(data, squared = FALSE, sims = 1000) {
  reliability <- function(estimate, se) {
    n <- length(estimate)
    x1 <- matrix(stats::rnorm(n * sims, estimate, se), n)
    x2 <- matrix(stats::rnorm(n * sims, estimate, se), n)
    r <- vapply(seq_len(sims), \(s) stats::cor(x1[, s], x2[, s]), numeric(1))
    mean(if (squared) r^2 else r)
  }
  r <- stats::cor(data$estimate_lab, data$estimate_field)
  estimate_rows("correlation", r / sqrt(reliability(data$estimate_lab, data$se_lab) * reliability(data$estimate_field, data$se_field)))
}

deming_slope <- function(data) {
  fit <- tryCatch(deming::deming(estimate_field ~ estimate_lab, ystd = se_field, xstd = se_lab, data = data), error = function(e) NULL)
  if (is.null(fit)) return(estimate_rows("b", NA_real_))
  estimate_rows("b", unname(fit$coefficients[2]), unname(fit$se[2]), fit$ci[2, 1], fit$ci[2, 2])
}

ols_slope <- function(data) {
  fit <- estimatr::lm_robust(estimate_field ~ estimate_lab, data = data, clusters = study, se_type = "CR2")
  estimate_rows("b", unname(fit$coefficients[2]), unname(fit$std.error[2]), fit$conf.low[2], fit$conf.high[2])
}

# Method of moments over all pairs, percentile CI from a cluster bootstrap that resamples whole studies. A net variance at
# or below zero leaves the slopes and correlation undefined, and the draw returns NA for them
moment_fit <- function(d) {
  var_lab <- stats::var(d$estimate_lab) - mean(d$se_lab^2)
  covariance <- stats::cov(d$estimate_lab, d$estimate_field)
  var_field <- stats::var(d$estimate_field) - mean(d$se_field^2)
  ok <- var_lab > 0 && var_field > 0
  c(b = if (var_lab > 0) covariance / var_lab else NA_real_,
    sigma_delta = if (var_lab > 0) sqrt(max(0, var_field - covariance^2 / var_lab)) else NA_real_,
    reverse_slope = if (ok) var_field / covariance else NA_real_,
    sd_ratio = if (ok) sign(covariance) * sqrt(var_field / var_lab) else NA_real_,
    correlation = if (ok) covariance / sqrt(var_lab * var_field) else NA_real_)
}

moments_bootstrap <- function(data, boots = 200) {
  point <- moment_fit(data)
  by_study <- split(data, data$study)
  draws <- replicate(boots, moment_fit(dplyr::bind_rows(sample(by_study, length(by_study), replace = TRUE))))
  purrr::map(names(point), \(q) estimate_rows(q, point[[q]], stats::sd(draws[q, ], na.rm = TRUE),
    stats::quantile(draws[q, ], 0.025, na.rm = TRUE, names = FALSE), stats::quantile(draws[q, ], 0.975, na.rm = TRUE, names = FALSE))) |>
    dplyr::bind_rows()
}

# Diagnosands, over the simulations in which an estimate was made ----
meta_diagnosands <- declare_diagnosands(
  mean_estimand = mean(estimand, na.rm = TRUE), mean_estimate = mean(estimate, na.rm = TRUE), median_estimate = median(estimate, na.rm = TRUE),
  bias = mean(estimate - estimand, na.rm = TRUE), median_error = median(estimate - estimand, na.rm = TRUE), sd_estimate = sd(estimate, na.rm = TRUE),
  rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)), coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
  reject_0 = mean(conf.low > 0 | conf.high < 0, na.rm = TRUE), share_above_0.73 = mean(estimate >= 0.73, na.rm = TRUE),
  mean_ci_width = mean(conf.high - conf.low, na.rm = TRUE), failed = mean(is.na(estimate)), keep_defaults = FALSE)

# Parameters: the published model is the fitted one, with the shared-control errors of the design as run ----
k <- NA_real_
se_scale <- 1
se_scale_lab <- 1
m <- published_pars$m
b <- published_pars$b
a <- 0
sigma_delta <- published_pars$sigma_delta
delta_study_share <- 0
sd_study <- published_pars$sd_study
sd_within <- published_pars$sd_within
error_cor <- 1

design <-
  declare_model(handler = draw_pairs, k = k, se_scale = se_scale, se_scale_lab = se_scale_lab, m = m, b = b, a = a, sigma_delta = sigma_delta, delta_study_share = delta_study_share, sd_study = sd_study, sd_within = sd_within, error_cor = error_cor) +
  declare_inquiry(handler = pair_inquiries, b = b, sigma_delta = sigma_delta, sd_study = sd_study, sd_within = sd_within) +
  declare_estimator(handler = label_estimator(spearman), label = "Spearman (the paper's)") +
  declare_estimator(handler = label_estimator(pearson), label = "Pearson (the paper's)") +
  declare_estimator(handler = label_estimator(\(data) disattenuated(data)), label = "Disattenuated, corrected reliability (the paper's)") +
  declare_estimator(handler = label_estimator(\(data) disattenuated(data, squared = TRUE)), label = "Disattenuated, squared reliability (as published)") +
  declare_estimator(handler = label_estimator(moments_bootstrap), label = "Moments, study bootstrap") +
  declare_estimator(handler = label_estimator(deming_slope), label = "Deming, all pairs") +
  declare_estimator(handler = label_estimator(ols_slope), label = "OLS, all pairs, CR2 by study")

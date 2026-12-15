# Coppock, Leeper, and Mullinix (2018), 27 experiments each run twice, declared as a paired meta-analysis ----
# The unit is a pair: one study's CATE in one respondent subgroup, estimated in the original national sample and in the
# MTurk replication. Each study's true MTurk CATEs are a study effect plus a subgroup departure; each true original CATE is
# a + b * (true MTurk CATE) + delta. Estimates add normal errors at the published SEs (times se_scale). Parameters:
#   b, a: the slope and intercept of true original effects on true MTurk effects (b = 1, a = 0 is correspondence).
#   sigma_delta: the SD of delta, how far true effects depart from the line (0 is Deming's own model).
#   delta_study_share: the share of sigma_delta^2 that is a departure shared by a study's subgroups.
#   sd_study, sd_within: the SDs of true MTurk study effects and of subgroup departures within a study.
#   error_cor: the weight on the measured correlation of sampling errors among one study's subgroups in one sample. The
#     correlation between two subgroups is their respondent overlap |A and B| / sqrt(|A| |B|) in the microdata
#     (error_cov.R), 0 for two subgroups of one covariate; the two samples are independent. 0 is independent errors (the
#     paper's assumption) and 1 the measured overlaps; in between, error_cor times the overlaps.
#   k: the number of studies, resampled whole with their subgroups and SEs (NA is the published 27).
#   se_scale_original: a further multiple of the original sample's SEs alone, which changes the ratio of the two samples'
#     sampling variances (Deming's lambda) and nothing about the true effects.
# Inquiries: b, sigma_delta, and the expected share of pairs whose difference in CATEs is significant at 0.05 given the
# true effects (0.05 when the true effects agree). With equation error the cloud of true effects has more than one slope,
# so three design-free summaries of it are inquiries too, all functions of V = sd_study^2 + sd_within^2, cov = b V, and
# var(tau_original) = b^2 V + sigma_delta^2: the reverse slope var(tau_original) / cov (MTurk on original, inverted), the
# SD ratio sign(b) sd(tau_original) / sd(tau_mt) (the symmetric geometric-mean slope), and the correlation of true effects.
# b, the SD ratio, and the reverse slope coincide when sigma_delta = 0 and otherwise lie in that order. Deming's slope
# targets none of them: its limit is a lambda-weighted principal axis between b and the reverse slope, so it moves with the
# ratio of the samples' sampling variances. Answer strategies: the paper's Deming slope in each subgroup across
# studies (Table 2) and in each study across subgroups (Table 1), both with the jackknife CI; OLS in each subgroup (the
# attenuated foil); a method-of-moments slope pooled over all pairs with a cluster bootstrap on study; and the paper's
# count of significant differences in CATEs. Run from the repository root.

library(tidyverse)
library(DeclareDesign)

pairs <- read_csv("studies/coppock_leeper_mullinix_2018_study_meta/output/pairs.csv", show_col_types = FALSE)

# A square root of each study's measured error correlation matrix in each sample, rows in the order of `pairs` ----
# The original sample is coded "original" in Coppock's studies and "gfk" in Mullinix et al.'s; overlaps of indicator
# vectors form a Gram matrix, which is positive semidefinite but can be singular, so the root comes from the eigensystem.
overlap <- read_csv("studies/coppock_leeper_mullinix_2018_study_meta/output/error_overlap.csv", show_col_types = FALSE)
overlap_root <- function(s, sample_codes) {
  groups <- pairs$group_raw[pairs$study == s]
  code <- intersect(sample_codes, unique(overlap$sample[overlap$study == s]))[1]
  o <- overlap[overlap$study == s & overlap$sample == code, ]
  r <- diag(length(groups))
  dimnames(r) <- list(groups, groups)
  keep <- o$group_a %in% groups & o$group_b %in% groups
  r[cbind(o$group_a[keep], o$group_b[keep])] <- o$overlap[keep]
  r[cbind(o$group_b[keep], o$group_a[keep])] <- o$overlap[keep]
  e <- eigen(r, symmetric = TRUE)
  e$vectors %*% diag(sqrt(pmax(e$values, 0))) %*% t(e$vectors)
}
error_roots <- map(set_names(unique(pairs$study)), \(s) list(mt = overlap_root(s, "mt"), original = overlap_root(s, c("original", "gfk"))))

# Published parameters, by moments of the estimates net of their sampling variances ----
study_means <- pairs |> summarize(mean_mt = mean(estimate_mt), mean_se2 = mean(se_mt^2) / n(), .by = study)
moments <-
  pairs |>
  summarize(
    var_mt = var(estimate_mt) - mean(se_mt^2), var_original = var(estimate_original) - mean(se_original^2),
    cov = cov(estimate_mt, estimate_original), mean_mt = mean(estimate_mt), mean_original = mean(estimate_original))
published_pars <- list(
  b = moments$cov / moments$var_mt,
  sigma_delta = sqrt(moments$var_original - moments$cov^2 / moments$var_mt),
  m = mean(study_means$mean_mt),
  sd_study = sqrt(var(study_means$mean_mt) - mean(study_means$mean_se2)),
  sd_within = sqrt(max(0, pairs |> mutate(x = estimate_mt - mean(estimate_mt), .by = study) |> summarize(v = var(x) - mean(se_mt^2)) |> pull(v))))

# Drawing the pairs ----
# Each study is drawn whole, as its own copy, so a resampled study is a new cluster. Within a copy the true MTurk effects are
# a study effect plus an effect-level departure, each true original effect is a + b * (true MTurk effect) + delta (delta partly
# shared by the study), and each estimate adds the sampling error: the measured overlap correlations among the study's estimates
# in that sample, weighted by error_cor, plus independent noise, all times the published SE (times se_scale).
draw_pairs <- local({
  pairs <- pairs
  error_roots <- error_roots
  function(data = NULL, k, se_scale, se_scale_original = 1, m, b, a, sigma_delta, delta_study_share, sd_study, sd_within, error_cor) {
    studies <- unique(pairs$study)
    if (!is.na(k) && k != length(studies)) studies <- sample(studies, k, replace = TRUE)
    draw_study <- function(from, copy) {
      x <- pairs[pairs$study == from, ]
      n <- nrow(x)
      sampling_error <- function(root) sqrt(error_cor) * as.numeric(root %*% rnorm(n)) + sqrt(1 - error_cor) * rnorm(n)
      x |>
        mutate(
          study = str_c("s", copy),
          tau_mt = m + sd_study * rnorm(1) + sd_within * rnorm(n),
          delta = sigma_delta * (sqrt(delta_study_share) * rnorm(1) + sqrt(1 - delta_study_share) * rnorm(n)),
          tau_original = a + b * tau_mt + delta,
          se_mt = se_mt * se_scale,
          se_original = se_original * se_scale * se_scale_original,
          estimate_mt = tau_mt + se_mt * sampling_error(error_roots[[from]]$mt),
          estimate_original = tau_original + se_original * sampling_error(error_roots[[from]]$original)) |>
        select(study, group, covariate, tau_mt, tau_original, estimate_mt, se_mt, estimate_original, se_original)
    }
    imap(studies, draw_study) |> list_rbind()
  }
})

pair_inquiries <- function(data, b, sigma_delta, sd_study, sd_within) {
  se_diff <- sqrt(data$se_original^2 + data$se_mt^2)
  shift <- (data$tau_original - data$tau_mt) / se_diff
  v_mt <- sd_study^2 + sd_within^2
  covariance <- b * v_mt
  v_original <- b^2 * v_mt + sigma_delta^2
  tibble::tibble(
    inquiry = c("b", "sigma_delta", "share_different", "reverse_slope", "sd_ratio", "correlation"),
    estimand = c(b, sigma_delta, mean(stats::pnorm(-stats::qnorm(0.975) - shift) + stats::pnorm(-stats::qnorm(0.975) + shift)),
      if (covariance == 0) NA_real_ else v_original / covariance, sign(b) * sqrt(v_original / v_mt),
      if (v_original == 0) NA_real_ else covariance / sqrt(v_mt * v_original)))
}

# Answer strategies ----
# Per-unit slopes share one term, so the diagnosands pool over units; the unit is kept in its own column
slope_rows <- function(unit, estimate, std.error, conf.low, conf.high) {
  tibble::tibble(term = "b", unit = unit, inquiry = "b", estimate = estimate, std.error = std.error, p.value = NA_real_, conf.low = conf.low, conf.high = conf.high)
}

# The paper's Deming fit within a unit (a subgroup for Table 2, a study for Table 1), default jackknife CI
deming_by <- function(data, by) {
  purrr::map(split(data, data[[by]]), \(d) {
    fit <- tryCatch(deming::deming(estimate_original ~ estimate_mt, ystd = se_original, xstd = se_mt, data = d), error = function(e) NULL)
    if (is.null(fit)) return(slope_rows(d[[by]][1], NA_real_, NA_real_, NA_real_, NA_real_))
    slope_rows(d[[by]][1], unname(fit$coefficients[2]), unname(fit$se[2]), fit$ci[2, 1], fit$ci[2, 2])
  }) |>
    dplyr::bind_rows()
}

ols_by_group <- function(data) {
  purrr::map(split(data, data$group), \(d) {
    fit <- estimatr::lm_robust(estimate_original ~ estimate_mt, data = d)
    slope_rows(d$group[1], unname(fit$coefficients[2]), unname(fit$std.error[2]), fit$conf.low[2], fit$conf.high[2])
  }) |>
    dplyr::bind_rows()
}

# Method of moments over all pairs: slope = cov / (var of MTurk estimates net of their sampling variance), with sigma_delta
# from the remaining original variance; percentile CI from a cluster bootstrap that resamples whole studies
moment_fit <- function(d) {
  var_mt <- stats::var(d$estimate_mt) - mean(d$se_mt^2)
  covariance <- stats::cov(d$estimate_mt, d$estimate_original)
  var_original <- stats::var(d$estimate_original) - mean(d$se_original^2)
  c(b = covariance / var_mt, sigma_delta = sqrt(max(0, var_original - covariance^2 / var_mt)),
    reverse_slope = var_original / covariance, sd_ratio = sign(covariance) * sqrt(max(0, var_original) / var_mt),
    correlation = if (var_original > 0 && var_mt > 0) covariance / sqrt(var_mt * var_original) else NA_real_)
}

moment_slope <- function(data, boots = 200) {
  point <- moment_fit(data)
  by_study <- split(data, data$study)
  draws <- replicate(boots, moment_fit(dplyr::bind_rows(sample(by_study, length(by_study), replace = TRUE))))
  others <- c("sigma_delta", "reverse_slope", "sd_ratio", "correlation")
  dplyr::bind_rows(
    slope_rows("All pairs", point[["b"]], stats::sd(draws["b", ]), stats::quantile(draws["b", ], 0.025), stats::quantile(draws["b", ], 0.975)),
    purrr::map(others, \(q) tibble::tibble(term = q, inquiry = q, estimate = point[[q]], std.error = stats::sd(draws[q, ], na.rm = TRUE), p.value = NA_real_,
      conf.low = stats::quantile(draws[q, ], 0.025, na.rm = TRUE), conf.high = stats::quantile(draws[q, ], 0.975, na.rm = TRUE))) |>
      dplyr::bind_rows())
}

share_different <- function(data) {
  z <- (data$estimate_original - data$estimate_mt) / sqrt(data$se_original^2 + data$se_mt^2)
  tibble::tibble(term = "share_different", inquiry = "share_different", estimate = mean(abs(z) > stats::qnorm(0.975)), std.error = NA_real_, p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)
}

# Diagnosands, over the simulations (and, for the per-unit estimators, the units) in which a slope was estimated ----
meta_diagnosands <- declare_diagnosands(
  mean_estimand = mean(estimand), mean_estimate = mean(estimate, na.rm = TRUE), median_estimate = median(estimate, na.rm = TRUE),
  bias = mean(estimate - estimand, na.rm = TRUE), sd_estimate = sd(estimate, na.rm = TRUE),
  rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)), coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
  reject_b_1 = mean(conf.low > 1 | conf.high < 1, na.rm = TRUE), mean_ci_width = mean(conf.high - conf.low, na.rm = TRUE), failed = mean(is.na(estimate)), keep_defaults = FALSE)

# Parameters: the published model is exact correspondence with the published spread of effects ----
k <- NA_real_
se_scale <- 1
se_scale_original <- 1
m <- published_pars$m
b <- 1
a <- 0
sigma_delta <- 0
delta_study_share <- 0
sd_study <- published_pars$sd_study
sd_within <- published_pars$sd_within
error_cor <- 0

design <-
  declare_model(handler = draw_pairs, k = k, se_scale = se_scale, se_scale_original = se_scale_original, m = m, b = b, a = a, sigma_delta = sigma_delta, delta_study_share = delta_study_share, sd_study = sd_study, sd_within = sd_within, error_cor = error_cor) +
  declare_inquiry(handler = pair_inquiries, b = b, sigma_delta = sigma_delta, sd_study = sd_study, sd_within = sd_within) +
  declare_estimator(handler = label_estimator(\(data) deming_by(data, "group")), label = "Deming by subgroup (Table 2, the paper's)") +
  declare_estimator(handler = label_estimator(\(data) deming_by(data, "study")), label = "Deming by study (Table 1, the paper's)") +
  declare_estimator(handler = label_estimator(ols_by_group), label = "OLS by subgroup") +
  declare_estimator(handler = label_estimator(moment_slope), label = "Moments, all pairs, study bootstrap") +
  declare_estimator(handler = label_estimator(share_different), label = "Significant differences in CATEs (the paper's)")

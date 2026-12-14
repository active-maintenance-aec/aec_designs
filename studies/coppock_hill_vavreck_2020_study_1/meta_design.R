# Coppock, Hill, and Vavreck (2020), Study 1, declared as a meta-analysis ----
# The main design. The unit is the experiment, not the respondent: K advertisement-by-week experiments, each
# with a true effect drawn from a normal distribution with mean `mu` and standard deviation `tau`, and each
# estimate drawn around its true effect. The inquiries are `mu` and `tau`, the parameters of the distribution the
# effects come from (a superpopulation), not the mean and SD of the realized effects. Each week's two or three
# advertisements share one placebo group, so the week's sampling errors are drawn jointly from its covariance block
# (output/shared_control_cov.rds, from shared_control_cov.R: the cross-fit analogue of the published HC2 variance,
# whose diagonal is the published SEs). `se_scale` multiplies the blocks' SDs (an n multiplier m gives
# se_scale = 1 / sqrt(m)), and a K other than the cell's own resamples whole weeks with their blocks, with
# replacement, keeping the first rows of the last week drawn so that K is exact. The answer strategy is the
# published DerSimonian-Laird random-effects model, REML, and the plain mean of the estimates, whose tau is the
# moment estimate sqrt(max(0, var(estimates) - mean(se^2))); all three treat the estimates as independent, as the
# paper does, so the diagnosis reports what ignoring the shared placebo groups costs. The respondent-level design in
# design.R checks the normal approximation this design rests on. `outcome` is the cell: "favorability" (59
# experiments in 29 weeks) or "vote_choice" (34 experiments in the 17 general-election weeks). The model grid is
# crossed within each cell, since the published mu and tau differ by cell. Run from the repository root.

library(tidyverse)
library(DeclareDesign)

# The covariance blocks of each cell, one per week ----
cell_blocks <-
  read_rds("studies/coppock_hill_vavreck_2020_study_1/output/shared_control_cov.rds") |>
  split(~cell) |>
  map(\(d) set_names(d$v, d$date))

# The experiments' sampling errors: whole weeks, each drawn jointly from its block ----
draw_errors <- function(cell, k, scale) {
  blocks <- cell_blocks[[cell]]
  if (k != sum(map_int(blocks, nrow))) {
    blocks <- sample(blocks, k, replace = TRUE)
    blocks <- blocks[seq_len(which(cumsum(map_int(blocks, nrow)) >= k)[1])]
  }
  errors <-
    imap(blocks, \(v, week) {
      v <- v * scale^2
      tibble(week = week, se = sqrt(diag(v)), error = as.numeric(t(chol(v)) %*% stats::rnorm(nrow(v))))
    }) |>
    list_rbind()
  errors[seq_len(k), ]
}

# Pooling the K estimates; returns one row for mu and one for tau ----
# DL and REML confidence intervals for tau are metafor's Q-profile intervals. The plain mean's SE is
# sd(estimates) / sqrt(K), which is the SE of the mean for mu when effects vary; it has no interval for tau.
pool_meta <- function(data, method) {
  if (method == "mean") {
    k <- nrow(data)
    se_mean <- stats::sd(data$estimate) / sqrt(k)
    return(tibble::tibble(
      term = c("mu", "tau"), inquiry = c("mu", "tau"),
      estimate = c(mean(data$estimate), sqrt(max(0, stats::var(data$estimate) - mean(data$se^2)))),
      std.error = c(se_mean, NA_real_),
      p.value = c(2 * stats::pt(-abs(mean(data$estimate) / se_mean), k - 1), NA_real_),
      conf.low = c(mean(data$estimate) - stats::qt(0.975, k - 1) * se_mean, NA_real_),
      conf.high = c(mean(data$estimate) + stats::qt(0.975, k - 1) * se_mean, NA_real_)))
  }
  fit <- tryCatch(
    metafor::rma(yi = data$estimate, sei = data$se, method = method, control = list(stepadj = 0.5, maxiter = 1000)),
    error = \(e) NULL)
  if (is.null(fit)) {
    return(tibble::tibble(term = c("mu", "tau"), inquiry = c("mu", "tau"), estimate = NA_real_, std.error = NA_real_, p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_))
  }
  tau_ci <- tryCatch(stats::confint(fit)$random["tau", c("ci.lb", "ci.ub")], error = \(e) c(NA_real_, NA_real_))
  tibble::tibble(
    term = c("mu", "tau"), inquiry = c("mu", "tau"),
    estimate = c(as.numeric(fit$beta), sqrt(fit$tau2)),
    std.error = c(fit$se, NA_real_),
    p.value = c(fit$pval, fit$QEp),
    conf.low = c(fit$ci.lb, tau_ci[[1]]),
    conf.high = c(fit$ci.ub, tau_ci[[2]]))
}

# Parameters: the cell, the published DL estimates of mu and tau, the experiments, the published SEs ----
# Favorability is the default; vote choice is redesign(meta_design, outcome = "vote_choice", k_experiments = 34, ...).
outcome <- "favorability"
mu <- 0.049
tau <- 0.068
k_experiments <- 59
se_scale <- 1

meta_design <-
  declare_model(handler = draw_errors, cell = outcome, k = k_experiments, scale = se_scale) +
  declare_model(theta = rnorm(N, mean = mu, sd = tau)) +
  declare_inquiry(mu = mu, tau = tau) +
  declare_measurement(estimate = theta + error) +
  declare_estimator(handler = label_estimator(pool_meta), method = "DL", label = "DL") +
  declare_estimator(handler = label_estimator(pool_meta), method = "REML", label = "REML") +
  declare_estimator(handler = label_estimator(pool_meta), method = "mean", label = "Plain mean")

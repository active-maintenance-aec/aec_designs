# Green et al. (2016), four lawn-sign experiments, declared as a meta-analysis ----
# The unit is the experiment. A cell is an effect: the direct effect (Treated against Control) or the spillover effect
# (Adjacent against Control), each meta-analysed on its own as in the paper's Table 7. In a cell, each experiment's true
# effect is drawn from N(mu, tau); each estimate is drawn around its true effect with the experiment's published SE
# (the four experiments are in different places and years, so their errors are independent). The inquiries are mu and
# tau, the parameters of the distribution the effects come from (a superpopulation), not the finite-population mean
# of the four realized effects. `se_scale` multiplies the SEs (an n multiplier m gives se_scale = 1 / sqrt(m)); `k`
# other than the real four resamples experiments with replacement, with their SEs. The design takes the published SEs
# as the truth. The answer strategy is the paper's fixed-effects estimator (inverse-variance weights, normal-quantile
# interval, no tau), then DerSimonian-Laird and REML random-effects estimators and the plain mean of the estimates.
# Run from the repository root.

library(tidyverse)
library(DeclareDesign)

# The real data: one table of four experiments per cell ----
estimates <- read_csv("studies/green_etal_2016_study_meta/output/estimates.csv", show_col_types = FALSE)
cell_data <- split(estimates, estimates$cell)

# Drawing one cell's experiments: true effects and sampling errors ----
draw_experiments <- local({
  cell_data <- cell_data
  function(data = NULL, cell, k, se_scale, mu, tau) {
    cd <- cell_data[[cell]]
    real <- is.na(k) || k == nrow(cd)
    rows <- if (real) cd else cd[sample.int(nrow(cd), k, replace = TRUE), ]
    n <- nrow(rows)
    tibble::tibble(
      experiment = if (real) rows$experiment else paste0("copy", seq_len(n)), se = rows$se * se_scale,
      theta = stats::rnorm(n, mean = mu, sd = tau), error = rows$se * se_scale * stats::rnorm(n))
  }
})

# Pooling one cell's estimates; returns one row for mu and one for tau ----
# "FE" is the paper's estimator: inverse-variance weights, a z interval, and no tau (its tau row is NA). "DL" and "REML"
# are random-effects fits on the SEs, with z intervals for mu and the Q test's p-value for tau. "mean" is the plain mean
# with the t interval on k - 1 degrees of freedom and the moment estimate of tau, sqrt(max(0, var(estimates) - mean(se^2))).
# Pooling: every method returns the mean (mu) with its SE, p value, and interval, and tau ----
meta_rows <- function(mu = NA_real_, se = NA_real_, p = NA_real_, lo = NA_real_, hi = NA_real_, tau = NA_real_, p_tau = NA_real_, tau_ci = c(NA_real_, NA_real_)) {
  tibble::tibble(term = c("mu", "tau"), inquiry = term, estimate = c(mu, tau), std.error = c(se, NA), p.value = c(p, p_tau), conf.low = c(lo, tau_ci[[1]]), conf.high = c(hi, tau_ci[[2]]))
}

pool_meta <- function(data, method) {
  if (method == "mean") {
    # The plain mean, with the SD of the estimates over sqrt(k) as its SE
    k <- nrow(data)
    m <- mean(data$estimate)
    se <- stats::sd(data$estimate) / sqrt(k)
    return(meta_rows(m, se, 2 * stats::pt(-abs(m / se), k - 1), m - stats::qt(0.975, k - 1) * se, m + stats::qt(0.975, k - 1) * se, sqrt(max(0, stats::var(data$estimate) - mean(data$se^2)))))
  }
  # A fit that fails in one simulation returns NA rather than stopping the run; fixed effects has no tau
  fit <- tryCatch(metafor::rma(yi = data$estimate, sei = data$se, method = method), error = \(e) NULL)
  if (is.null(fit)) return(meta_rows())
  meta_rows(as.numeric(fit$beta), fit$se, fit$pval, fit$ci.lb, fit$ci.ub, if (method == "FE") NA_real_ else sqrt(fit$tau2), fit$QEp)
}

# Parameters: a cell, the published fixed-effects mean, and a tau ----
parameters <- read_csv("studies/green_etal_2016_study_meta/output/parameters.csv", show_col_types = FALSE)
cell <- "direct"
mu <- parameters$mu_fe[parameters$cell == cell]
tau <- 0
k <- NA_real_
se_scale <- 1

meta_design <-
  declare_model(handler = draw_experiments, cell = cell, k = k, se_scale = se_scale, mu = mu, tau = tau) +
  declare_inquiry(mu = mu, tau = tau) +
  declare_measurement(estimate = theta + error) +
  declare_estimator(handler = label_estimator(pool_meta), method = "FE", label = "Fixed effects (the paper's)") +
  declare_estimator(handler = label_estimator(pool_meta), method = "DL", label = "DerSimonian-Laird") +
  declare_estimator(handler = label_estimator(pool_meta), method = "REML", label = "REML") +
  declare_estimator(handler = label_estimator(pool_meta), method = "mean", label = "Plain mean")

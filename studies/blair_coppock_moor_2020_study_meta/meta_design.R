# Blair, Coppock, and Moor (2020), the meta-analysis of 264 list experiments, declared as a meta-analysis ----
# The unit is a list experiment's published estimate of sensitivity bias (direct estimate minus list estimate), not a
# respondent. A cell is one of the paper's ten Table 4 rows (a domain by predicted polarity, plus all results by polarity),
# each meta-analysed on its own. In a cell, the true effects come from a distribution with mean mu and total SD tau
# (the inquiries: a superpopulation). `icc` is the share of tau^2 that sits between papers (0 is the paper's model, in
# which every experiment is an independent draw; above 0 the effects of one paper's experiments share a paper effect).
# Each estimate is its true effect plus a normal error at the published SE (`se_scale` multiplies it; an n multiplier m
# is se_scale = 1 / sqrt(m)). `error_cor` correlates the sampling errors of estimates from one paper (one survey often
# holds several list experiments; the microdata are not deposited, so the correlation is hypothesized, not estimated).
# `selection` is the probability that an estimate not significant at 0.05 (two-sided) enters the corpus relative to a
# significant one (1 is no selection). Selection acts on the paper: a paper is accepted with probability equal to the mean of
# its estimates' entry probabilities, and a rejected paper is redrawn whole, its shared effect included, at every icc. A hypothetical, held at the published K, with mu and tau the parameters of the
# distribution before selection. `se_slope` makes the true effect vary with the published SE (effect = mu + se_slope *
# (SE - cell mean SE) + paper and experiment effects). `k` is a number of papers (NA is the published set): other values
# resample whole papers, with all their experiments, with replacement, and give each copy its own paper label.
# The paper's estimator is Bayesian (normal effects, flat priors on mu and tau, a Stan fit, posterior mean and SD
# reported). With the study effects and mu integrated out the posterior is a one-dimensional integral over tau, which
# `bayes_re()` computes by quadrature, so the simulations do not call Stan. The alternatives are DerSimonian-Laird,
# REML, the plain mean with its SE clustered on the paper, and the nested multilevel model with CR2 standard errors.
# Run from the repository root.

library(tidyverse)
library(DeclareDesign)

# The real data: one tibble per cell ----
estimates <- read_csv("studies/blair_coppock_moor_2020_study_meta/output/estimates.csv", show_col_types = FALSE)
cell_data <- split(estimates |> select(cell, paper, study_id, estimate, se), estimates$cell)

# Drawing one cell's corpus ----
# Each paper draws a shared effect and a shared error, and is redrawn whole until it passes selection: it enters with
# probability equal to the mean over its estimates of 1 (significant at 0.05) or `selection`.
draw_corpus <- local({
  cell_data <- cell_data
  function(data = NULL, cell, k, se_scale, mu, tau, icc, error_cor, selection, se_slope) {
    cd <- cell_data[[cell]]
    papers <- unique(cd$paper)
    if (!is.na(k)) papers <- sample(papers, k, replace = TRUE)
    draw_paper <- function(paper, copy) {
      rows <- cd[cd$paper == paper, ] |>
        mutate(paper_key = str_c("copy", copy), est_key = str_c("copy", copy, "_", study_id), mean_effect = mu + se_slope * (se - mean(cd$se)), se = se * se_scale)
      repeat {
        rows <- rows |>
          mutate(
            theta = mean_effect + tau * (sqrt(icc) * rnorm(1) + sqrt(1 - icc) * rnorm(n())),
            error = se * (sqrt(error_cor) * rnorm(1) + sqrt(1 - error_cor) * rnorm(n())))
        entry <- if_else(abs(rows$theta + rows$error) / rows$se > qnorm(0.975), 1, selection)
        if (runif(1) < mean(entry)) return(select(rows, paper_key, est_key, se, theta, error))
      }
    }
    imap(papers, draw_paper) |> list_rbind()
  }
})

# Pooling one cell's estimates; returns one row for mu and one for tau ----
# "Bayesian (paper)" is the paper's model with the quadrature posterior: the posterior mean and SD of mu, the 95 percent
# equal-tailed credible interval, and the posterior mean of tau; its p.value is 0 when the interval excludes zero and 1
# otherwise, so `power` is the share of simulations whose credible interval excludes zero. Everything the estimators
# read is a column of `data` (paper_key, est_key, se, estimate), and every function is called as pkg::fun().
# The paper's Bayesian estimator by quadrature: with mu integrated out, the posterior is one-dimensional in tau ----
bayes_re <- function(y, s, n_grid = 400) {
  conditional <- function(t) {
    w <- 1 / (s^2 + t^2)
    v <- 1 / sum(w)
    m <- v * sum(w * y)
    c(0.5 * log(v) + 0.5 * sum(log(w)) - 0.5 * sum(w * (y - m)^2), m, v)
  }
  # Widen or narrow the tau grid until the posterior's support fills at least a third of it
  upper <- 10 * max(sd(y), median(s))
  repeat {
    tau <- seq(0, upper, length.out = n_grid)
    r <- vapply(tau, conditional, numeric(3))
    p <- exp(r[1, ] - max(r[1, ]))
    last <- max(which(p > 1e-8))
    if (last >= n_grid / 3) break
    upper <- tau[last + 2]
  }
  p <- p / sum(p)
  mu <- sum(p * r[2, ])
  sd_mu <- sqrt(sum(p * (r[3, ] + r[2, ]^2)) - mu^2)
  cdf <- function(x) sum(p * pnorm(x, r[2, ], sqrt(r[3, ])))
  limits <- mu + c(-12, 12) * sd_mu
  list(mu = mu, se = sd_mu, lo = uniroot(\(x) cdf(x) - 0.025, limits)$root, hi = uniroot(\(x) cdf(x) - 0.975, limits)$root, tau = sum(p * tau))
}

# Pooling one corpus: every method returns the mean (mu) with its SE, p value, and interval, and tau ----
meta_rows <- function(mu = NA_real_, se = NA_real_, p = NA_real_, lo = NA_real_, hi = NA_real_, tau = NA_real_, p_tau = NA_real_) {
  tibble(term = c("mu", "tau"), inquiry = term, estimate = c(mu, tau), std.error = c(se, NA), p.value = c(p, p_tau), conf.low = c(lo, NA), conf.high = c(hi, NA))
}

pool_meta <- function(data, method) {
  # A fit that fails in one simulation returns NA rather than stopping the run
  if (method == "Bayes") {
    fit <- tryCatch(bayes_re(data$estimate, data$se), error = \(e) NULL)
    if (is.null(fit)) return(meta_rows())
    # No p value: 1 if the 95 percent interval covers zero, else 0, so p <= 0.05 marks an interval that excludes zero
    return(meta_rows(fit$mu, fit$se, as.numeric(fit$lo <= 0 & fit$hi >= 0), fit$lo, fit$hi, fit$tau))
  }
  if (method == "mean") {
    # The plain mean, with its SE clustered on the paper and k - 1 degrees of freedom
    k <- n_distinct(data$paper_key)
    if (k < 2) return(meta_rows())
    m <- mean(data$estimate)
    se <- sqrt(k / (k - 1) * sum(tapply(data$estimate - m, data$paper_key, sum)^2)) / nrow(data)
    return(meta_rows(m, se, 2 * pt(-abs(m / se), k - 1), m - qt(0.975, k - 1) * se, m + qt(0.975, k - 1) * se, sqrt(max(0, var(data$estimate) - mean(data$se^2)))))
  }
  if (method == "MV") {
    mv <- tryCatch(metafor::rma.mv(yi = estimate, V = se^2, random = ~ 1 | paper_key / est_key, data = data), error = \(e) NULL, warning = \(w) NULL)
    fit <- if (!is.null(mv)) tryCatch(metafor::robust(mv, cluster = data$paper_key, clubSandwich = TRUE), error = \(e) NULL, warning = \(w) NULL)
    if (is.null(fit)) return(meta_rows())
    return(meta_rows(as.numeric(fit$beta), fit$se, fit$pval, fit$ci.lb, fit$ci.ub, sqrt(sum(mv$sigma2))))
  }
  fit <- tryCatch(metafor::rma(yi = data$estimate, sei = data$se, method = method, control = list(stepadj = 0.5, maxiter = 1000)), error = \(e) NULL)
  if (is.null(fit)) return(meta_rows())
  meta_rows(as.numeric(fit$beta), fit$se, fit$pval, fit$ci.lb, fit$ci.ub, sqrt(fit$tau2), fit$QEp)
}

# Parameters: a cell, the published mu and tau (a flat-prior posterior), the cell's own papers ----
cell <- "All results, underreporting"
mu <- -0.04
tau <- 0.08
icc <- 0
k <- NA_real_
se_scale <- 1
error_cor <- 0
selection <- 1
se_slope <- 0

meta_design <-
  declare_model(handler = draw_corpus, cell = cell, k = k, se_scale = se_scale, mu = mu, tau = tau, icc = icc, error_cor = error_cor, selection = selection, se_slope = se_slope) +
  declare_inquiry(mu = mu, tau = tau) +
  declare_measurement(estimate = theta + error) +
  declare_estimator(handler = label_estimator(pool_meta), method = "Bayes", label = "Bayesian (paper)") +
  declare_estimator(handler = label_estimator(pool_meta), method = "DL", label = "DL") +
  declare_estimator(handler = label_estimator(pool_meta), method = "REML", label = "REML") +
  declare_estimator(handler = label_estimator(pool_meta), method = "mean", label = "Plain mean") +
  declare_estimator(handler = label_estimator(pool_meta), method = "MV", label = "Nested multilevel, CR2")

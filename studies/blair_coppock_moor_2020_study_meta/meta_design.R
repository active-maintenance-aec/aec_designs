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

# Drawing one cell's corpus: true effects, then sampling errors, then (optionally) selection ----
draw_corpus <- local({
  cell_data <- cell_data
  function(data = NULL, cell, k, se_scale, mu, tau, icc, error_cor, selection, se_slope) {
    cd <- cell_data[[cell]]
    papers <- unique(cd$paper)
    real <- is.na(k) || k == length(papers)
    drawn <- if (real) papers else sample(papers, k, replace = TRUE)
    rows <- purrr::imap(drawn, \(p, copy) {
      cd[cd$paper == p, ] |>
        dplyr::mutate(paper_key = paste0("copy", copy), est_key = paste0("copy", copy, "_", study_id), published_se = se, se = se * se_scale)
    }) |>
      dplyr::bind_rows()
    paper_effect <- stats::rnorm(length(drawn), 0, tau * sqrt(icc))
    paper_error <- stats::rnorm(length(drawn), 0, 1)
    p <- match(rows$paper_key, paste0("copy", seq_along(drawn)))
    n <- nrow(rows)
    center <- se_slope * (rows$published_se - mean(cd$se))
    within_effect <- stats::rnorm(n, 0, tau * sqrt(1 - icc))
    z <- sqrt(error_cor) * paper_error[p] + sqrt(1 - error_cor) * stats::rnorm(n)
    if (selection < 1) {
      stopifnot(error_cor == 0)
      open <- seq_along(drawn)
      repeat {
        entry <- ifelse(abs((mu + center + paper_effect[p] + within_effect + rows$se * z) / rows$se) > stats::qnorm(0.975), 1, selection)
        accept_prob <- tapply(entry, p, mean)
        rejected <- open[stats::runif(length(open)) >= accept_prob[as.character(open)]]
        if (length(rejected) == 0) break
        redraw <- p %in% rejected
        paper_effect[rejected] <- stats::rnorm(length(rejected), 0, tau * sqrt(icc))
        within_effect[redraw] <- stats::rnorm(sum(redraw), 0, tau * sqrt(1 - icc))
        z[redraw] <- stats::rnorm(sum(redraw))
        open <- rejected
      }
    }
    rows |>
      dplyr::mutate(theta = mu + center + paper_effect[p] + within_effect, error = se * z) |>
      dplyr::select(paper_key, est_key, se, theta, error)
  }
})

# Pooling one cell's estimates; returns one row for mu and one for tau ----
# "Bayesian (paper)" is the paper's model with the quadrature posterior: the posterior mean and SD of mu, the 95 percent
# equal-tailed credible interval, and the posterior mean of tau; its p.value is 0 when the interval excludes zero and 1
# otherwise, so `power` is the share of simulations whose credible interval excludes zero. Everything the estimators
# read is a column of `data` (paper_key, est_key, se, estimate), and every function is called as pkg::fun().
pool_meta <- function(data, method) {
  na_rows <- tibble::tibble(term = c("mu", "tau"), inquiry = c("mu", "tau"), estimate = NA_real_, std.error = NA_real_, p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)
  bayes_re <- function(y, s, n_grid = 400) {
    conditional <- function(t) {
      w <- 1 / (s^2 + t^2)
      v <- 1 / sum(w)
      m <- v * sum(w * y)
      c(0.5 * log(v) + 0.5 * sum(log(w)) - 0.5 * sum(w * (y - m)^2), m, v)
    }
    upper <- 10 * max(stats::sd(y), stats::median(s))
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
    cdf <- function(x) sum(p * stats::pnorm(x, r[2, ], sqrt(r[3, ])))
    limits <- mu + c(-12, 12) * sd_mu
    c(mu = mu, std.error = sd_mu, conf.low = stats::uniroot(\(x) cdf(x) - 0.025, limits)$root, conf.high = stats::uniroot(\(x) cdf(x) - 0.975, limits)$root, tau = sum(p * tau))
  }
  if (method == "Bayes") {
    fit <- tryCatch(bayes_re(data$estimate, data$se), error = \(e) NULL)
    if (is.null(fit)) return(na_rows)
    return(tibble::tibble(
      term = c("mu", "tau"), inquiry = c("mu", "tau"),
      estimate = c(fit[["mu"]], fit[["tau"]]), std.error = c(fit[["std.error"]], NA_real_),
      p.value = c(as.numeric(fit[["conf.low"]] <= 0 & fit[["conf.high"]] >= 0), NA_real_),
      conf.low = c(fit[["conf.low"]], NA_real_), conf.high = c(fit[["conf.high"]], NA_real_)))
  }
  if (method == "mean") {
    papers <- split(data$estimate - mean(data$estimate), data$paper_key)
    k <- length(papers)
    if (k < 2) return(na_rows)
    se_mean <- sqrt(k / (k - 1) * sum(purrr::map_dbl(papers, sum)^2)) / nrow(data)
    return(tibble::tibble(
      term = c("mu", "tau"), inquiry = c("mu", "tau"),
      estimate = c(mean(data$estimate), sqrt(max(0, stats::var(data$estimate) - mean(data$se^2)))),
      std.error = c(se_mean, NA_real_),
      p.value = c(2 * stats::pt(-abs(mean(data$estimate) / se_mean), k - 1), NA_real_),
      conf.low = c(mean(data$estimate) - stats::qt(0.975, k - 1) * se_mean, NA_real_),
      conf.high = c(mean(data$estimate) + stats::qt(0.975, k - 1) * se_mean, NA_real_)))
  }
  if (method == "MV") {
    fit <- tryCatch({
      mv <- metafor::rma.mv(yi = estimate, V = se^2, random = ~ 1 | paper_key / est_key, data = data)
      list(mv = mv, robust = metafor::robust(mv, cluster = data$paper_key, clubSandwich = TRUE))
    }, error = \(e) NULL, warning = \(w) NULL)
    if (is.null(fit)) return(na_rows)
    return(tibble::tibble(
      term = c("mu", "tau"), inquiry = c("mu", "tau"),
      estimate = c(as.numeric(fit$robust$beta), sqrt(sum(fit$mv$sigma2))),
      std.error = c(fit$robust$se, NA_real_),
      p.value = c(fit$robust$pval, NA_real_),
      conf.low = c(fit$robust$ci.lb, NA_real_), conf.high = c(fit$robust$ci.ub, NA_real_)))
  }
  fit <- tryCatch(
    metafor::rma(yi = data$estimate, sei = data$se, method = method, control = list(stepadj = 0.5, maxiter = 1000)),
    error = \(e) NULL)
  if (is.null(fit)) return(na_rows)
  tibble::tibble(
    term = c("mu", "tau"), inquiry = c("mu", "tau"),
    estimate = c(as.numeric(fit$beta), sqrt(fit$tau2)),
    std.error = c(fit$se, NA_real_),
    p.value = c(fit$pval, fit$QEp),
    conf.low = c(fit$ci.lb, NA_real_), conf.high = c(fit$ci.ub, NA_real_))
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

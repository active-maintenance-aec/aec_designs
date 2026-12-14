# Coppock et al. (2026), the working-paper meta-analysis of candidate-choice conjoint experiments, declared as a meta-analysis ----
# The main design. The unit is a published estimate: one study's average feature choice probability (AFCP) for a
# matchup (in-party against out-party, young against middle-aged, and so on), a number between 0 and 1 whose null
# is 0.5 (two profiles, each attribute level shown half the time). A cell is a matchup, meta-analysed on its own,
# as in the paper's Table 1. In a cell, each estimate's true effect is drawn around mu with total SD tau; each
# estimate is its true effect plus a normal error at the published SE (times `se_scale`). Two versions of the
# distribution of true effects share the same total tau. `icc = 0` is the paper's model: every estimate has its own
# independent true effect. `icc > 0` is the nested model: a share `icc` of tau^2 is a paper-level effect shared by
# the estimates of one paper (the paper's REML ignores that nesting, though 187 studies sit in 105 papers). The
# inquiries are mu and tau, the parameters of the superpopulation the effects come from. `k` counts papers: a k
# other than the cell's own number resamples whole papers with all their estimates, with replacement, each copy
# its own paper. `error_cor` correlates the sampling errors of estimates within a paper (0 is the published
# model; the deposit has no microdata, so the true correlation cannot be recovered). `selection` is the relative
# probability that an estimate not significant at 0.05 (two-sided, against 0.5) enters the corpus, applied to the
# paper (accepted with the mean of its estimates' entry probabilities, redrawn whole if rejected), holding the
# number of estimates at the published value (1 is none; a hypothetical, not an estimate). `se_slope` makes the
# true effect vary with the published SE (effect = mu + se_slope * (se - mean se) + noise), the model used where
# the real estimates and SEs correlate above 0.3 in absolute value.
# The answer strategy is the paper's REML (metafor::rma.uni on the SEs, normal quantiles), then DerSimonian-Laird,
# the plain mean with its SE clustered on the paper, and the nested multilevel model
# (rma.mv, random = ~ 1 | paper / estimate) with CR2 robust inference clustered on the paper. Run from the repository root.

library(tidyverse)
library(DeclareDesign)

# The real data: one tibble per cell, with the paper, the estimate, and the published SE ----
conjoint <- read_csv("studies/coppock_etal_2026_study_meta/output/conjoint_estimates.csv", show_col_types = FALSE)
cell_data <- conjoint |> select(cell, paper, estimate, se) |> split(conjoint$cell)

# Drawing one cell's estimates: true effects, (possibly selected) sampling errors ----
# Every row carries its paper copy (`paper_key`), its own key (`est_key`), and its SE after `se_scale` (`se`), so the
# estimators need nothing outside their data argument.
draw_conjoint <- local({
  cell_data <- cell_data
  function(data = NULL, cell, k, se_scale, mu, tau, icc, error_cor, selection, se_slope) {
    cd <- cell_data[[cell]]
    papers <- unique(cd$paper)
    drawn <- if (is.na(k) || k == length(papers)) papers else sample(papers, k, replace = TRUE)
    rows <- purrr::imap(drawn, \(p, copy) {
      x <- cd[cd$paper == p, ]
      tibble::tibble(paper_key = paste0("paper", copy), est_key = paste0("paper", copy, "_", seq_len(nrow(x))), se_published = x$se, se = x$se * se_scale)
    }) |>
      dplyr::bind_rows()
    n <- nrow(rows)
    paper_effect <- stats::rnorm(length(drawn), 0, sqrt(icc) * tau)[match(rows$paper_key, paste0("paper", seq_along(drawn)))]
    mean_se <- mean(cd$se)
    draw_theta <- function(i) mu + se_slope * (rows$se_published[i] - mean_se) + paper_effect[i] + stats::rnorm(length(i), 0, sqrt(1 - icc) * tau)
    if (error_cor == 0) {
      theta <- draw_theta(seq_len(n))
      error <- stats::rnorm(n, 0, rows$se)
      # Selection acts on the paper: each estimate has an entry probability (1 if significant against 0.5, `selection`
      # if not), a paper is accepted with the mean of its estimates' probabilities, and a rejected paper is redrawn
      # whole, its shared effect included. Papers are drawn one at a time.
      if (selection < 1) {
        for (p in unique(rows$paper_key)) {
          i <- which(rows$paper_key == p)
          repeat {
            u <- stats::rnorm(1, 0, sqrt(icc) * tau)
            th <- mu + se_slope * (rows$se_published[i] - mean_se) + u + stats::rnorm(length(i), 0, sqrt(1 - icc) * tau)
            er <- stats::rnorm(length(i), 0, rows$se[i])
            entry <- ifelse(abs(th + er - 0.5) / rows$se[i] > stats::qnorm(0.975), 1, selection)
            if (stats::runif(1) < mean(entry)) break
          }
          theta[i] <- th
          error[i] <- er
        }
      }
    } else {
      stopifnot(selection == 1)
      theta <- draw_theta(seq_len(n))
      error <- numeric(n)
      for (p in unique(rows$paper_key)) {
        i <- which(rows$paper_key == p)
        s <- rows$se[i]
        block <- error_cor * outer(s, s) + (1 - error_cor) * diag(s^2, length(s))
        error[i] <- as.numeric(t(chol(block)) %*% stats::rnorm(length(i)))
      }
    }
    dplyr::mutate(rows, theta = theta, error = error)
  }
})

# Pooling one cell's estimates against the null 0.5; returns one row for mu and one for tau ----
# "REML" is the paper's estimator: rma.uni(estimate ~ 1, sei = se, control = list(maxiter = 1000)), normal quantiles,
# tau's interval from the paper's tidy_mr() (tau^2 plus or minus 1.96 SEs, floored at 0) and Q's p-value as tau's
# p-value. A fit that fails returns NA rows, which the diagnosis counts. "mean" is the plain mean with its SE
# clustered on the paper (t, papers - 1 df) and the moment estimate of tau. "MV" is the nested multilevel model with
# CR2 inference clustered on the paper (Satterthwaite df); its tau is the root of the summed variance components.
# Every p-value tests mu = 0.5.
pool_conjoint <- function(data, method) {
  na_rows <- tibble::tibble(term = c("mu", "tau"), inquiry = c("mu", "tau"), estimate = NA_real_, std.error = NA_real_, p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)
  null <- 0.5
  if (method == "mean") {
    papers <- split(data$estimate - mean(data$estimate), data$paper_key)
    k <- length(papers)
    se_mean <- sqrt(k / (k - 1) * sum(purrr::map_dbl(papers, sum)^2)) / nrow(data)
    return(tibble::tibble(
      term = c("mu", "tau"), inquiry = c("mu", "tau"),
      estimate = c(mean(data$estimate), sqrt(max(0, stats::var(data$estimate) - mean(data$se^2)))),
      std.error = c(se_mean, NA_real_),
      p.value = c(2 * stats::pt(-abs(mean(data$estimate) - null) / se_mean, k - 1), NA_real_),
      conf.low = c(mean(data$estimate) - stats::qt(0.975, k - 1) * se_mean, NA_real_),
      conf.high = c(mean(data$estimate) + stats::qt(0.975, k - 1) * se_mean, NA_real_)))
  }
  if (method == "MV") {
    fit <- tryCatch(
      suppressWarnings(metafor::rma.mv(yi = data$estimate, V = data$se^2, random = ~ 1 | paper_key / est_key, data = data, sparse = TRUE)),
      error = \(e) NULL)
    if (is.null(fit)) return(na_rows)
    fit <- tryCatch(suppressWarnings(metafor::robust(fit, cluster = data$paper_key, clubSandwich = TRUE)), error = \(e) NULL)
    if (is.null(fit)) return(na_rows)
    return(tibble::tibble(
      term = c("mu", "tau"), inquiry = c("mu", "tau"),
      estimate = c(as.numeric(fit$beta), sqrt(sum(fit$sigma2))),
      std.error = c(fit$se, NA_real_),
      p.value = c(2 * stats::pt(-abs(as.numeric(fit$beta) - null) / fit$se, fit$dfs), NA_real_),
      conf.low = c(fit$ci.lb, NA_real_), conf.high = c(fit$ci.ub, NA_real_)))
  }
  fit <- tryCatch(
    suppressWarnings(metafor::rma.uni(yi = data$estimate, sei = data$se, method = method, control = list(maxiter = 1000))),
    error = \(e) NULL)
  if (is.null(fit)) return(na_rows)
  tau_ci <- c(
    if (fit$tau2 + stats::qnorm(0.025) * fit$se.tau2 > 0) sqrt(max(0, fit$tau2 + stats::qnorm(0.025) * fit$se.tau2)) else 0,
    sqrt(max(0, fit$tau2 + stats::qnorm(0.975) * fit$se.tau2)))
  tibble::tibble(
    term = c("mu", "tau"), inquiry = c("mu", "tau"),
    estimate = c(as.numeric(fit$beta), sqrt(fit$tau2)),
    std.error = c(fit$se, NA_real_),
    p.value = c(2 * stats::pnorm(-abs(as.numeric(fit$beta) - null) / fit$se), fit$QEp),
    conf.low = c(fit$ci.lb, tau_ci[[1]]),
    conf.high = c(fit$ci.ub, tau_ci[[2]]))
}

# The real data as the design's data frame (used by real_data_check.R) ----
real_data <- function(cell_name) {
  cd <- cell_data[[cell_name]]
  cd |>
    mutate(paper_key = paper, est_key = str_c(paper, "_", row_number()), se_published = se) |>
    select(paper_key, est_key, estimate, se, se_published)
}

# Parameters: a cell, the published mu and tau, the cell's own papers, the paper's model ----
cell <- "inparty_vs_outparty"
mu <- 0.7255
tau <- 0.081
k <- NA_real_
se_scale <- 1
icc <- 0
error_cor <- 0
selection <- 1
se_slope <- 0

meta_design <-
  declare_model(handler = draw_conjoint, cell = cell, k = k, se_scale = se_scale, mu = mu, tau = tau, icc = icc, error_cor = error_cor, selection = selection, se_slope = se_slope) +
  declare_inquiry(mu = mu, tau = tau) +
  declare_measurement(estimate = theta + error) +
  declare_estimator(handler = label_estimator(pool_conjoint), method = "REML", label = "REML (the paper's)") +
  declare_estimator(handler = label_estimator(pool_conjoint), method = "DL", label = "DL") +
  declare_estimator(handler = label_estimator(pool_conjoint), method = "mean", label = "Plain mean, paper-clustered SE") +
  declare_estimator(handler = label_estimator(pool_conjoint), method = "MV", label = "Nested multilevel, CR2")

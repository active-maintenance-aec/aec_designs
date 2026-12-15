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

# Drawing one cell's estimates ----
# Each paper (or copy of a paper) draws a shared effect for its estimates and a shared error component, and is redrawn
# whole until it passes selection: it enters with probability equal to the mean over its estimates of 1 (significant
# against 0.5) or `selection`. Every row carries its paper copy (`paper_key`), its own key (`est_key`), and its SE
# after `se_scale` (`se`), so the estimators need nothing outside their data argument.
draw_conjoint <- local({
  cell_data <- cell_data
  function(data = NULL, cell, k, se_scale, mu, tau, icc, error_cor, selection, se_slope) {
    corpus <- cell_data[[cell]]
    papers <- unique(corpus$paper)
    if (!is.na(k) && k != length(papers)) papers <- sample(papers, k, replace = TRUE)
    stopifnot(selection == 1 || error_cor == 0)
    draw_paper <- function(paper, copy) {
      rows <- corpus[corpus$paper == paper, ]
      rows <- tibble::tibble(paper_key = paste0("paper", copy), est_key = paste0("paper", copy, "_", seq_len(nrow(rows))), se_published = rows$se, se = rows$se * se_scale)
      repeat {
        rows$theta <- mu + se_slope * (rows$se_published - mean(corpus$se)) + tau * (sqrt(icc) * rnorm(1) + sqrt(1 - icc) * rnorm(nrow(rows)))
        rows$error <- rows$se * (sqrt(error_cor) * rnorm(1) + sqrt(1 - error_cor) * rnorm(nrow(rows)))
        entry <- ifelse(abs(rows$theta + rows$error - 0.5) / rows$se > qnorm(0.975), 1, selection)
        if (selection == 1 || runif(1) < mean(entry)) return(rows)
      }
    }
    dplyr::bind_rows(purrr::imap(papers, draw_paper))
  }
})

# Pooling one cell's estimates against the null 0.5; returns one row for mu and one for tau ----
# "REML" is the paper's estimator: rma.uni(estimate ~ 1, sei = se, control = list(maxiter = 1000)), normal quantiles,
# tau's interval from the paper's tidy_mr() (tau^2 plus or minus 1.96 SEs, floored at 0) and Q's p-value as tau's
# p-value. A fit that fails returns NA rows, which the diagnosis counts. "mean" is the plain mean with its SE
# clustered on the paper (t, papers - 1 df) and the moment estimate of tau. "MV" is the nested multilevel model with
# CR2 inference clustered on the paper (Satterthwaite df); its tau is the root of the summed variance components.
# Every p-value tests mu = 0.5.
meta_rows <- function(mu = NA_real_, se = NA_real_, p = NA_real_, lo = NA_real_, hi = NA_real_, tau = NA_real_, p_tau = NA_real_, tau_ci = c(NA_real_, NA_real_)) {
  tibble::tibble(term = c("mu", "tau"), inquiry = term, estimate = c(mu, tau), std.error = c(se, NA), p.value = c(p, p_tau), conf.low = c(lo, tau_ci[[1]]), conf.high = c(hi, tau_ci[[2]]))
}

pool_conjoint <- function(data, method) {
  null <- 0.5
  if (method == "mean") {
    # The plain mean, with its SE clustered on the paper and papers - 1 degrees of freedom
    k <- dplyr::n_distinct(data$paper_key)
    m <- mean(data$estimate)
    se <- sqrt(k / (k - 1) * sum(tapply(data$estimate - m, data$paper_key, sum)^2)) / nrow(data)
    return(meta_rows(m, se, 2 * stats::pt(-abs(m - null) / se, k - 1), m - stats::qt(0.975, k - 1) * se, m + stats::qt(0.975, k - 1) * se, sqrt(max(0, stats::var(data$estimate) - mean(data$se^2)))))
  }
  if (method == "MV") {
    # Estimates nested in papers, CR2 standard errors clustered on the paper
    fit <- tryCatch(suppressWarnings(metafor::rma.mv(yi = data$estimate, V = data$se^2, random = ~ 1 | paper_key / est_key, data = data, sparse = TRUE) |> metafor::robust(cluster = data$paper_key, clubSandwich = TRUE)), error = \(e) NULL)
    if (is.null(fit)) return(meta_rows())
    return(meta_rows(as.numeric(fit$beta), fit$se, 2 * stats::pt(-abs(as.numeric(fit$beta) - null) / fit$se, fit$dfs), fit$ci.lb, fit$ci.ub, sqrt(sum(fit$sigma2))))
  }
  # A fit that fails in one simulation returns NA rather than stopping the run; tau's interval is Wald on tau^2
  fit <- tryCatch(suppressWarnings(metafor::rma.uni(yi = data$estimate, sei = data$se, method = method, control = list(maxiter = 1000))), error = \(e) NULL)
  if (is.null(fit)) return(meta_rows())
  tau_ci <- sqrt(pmax(0, fit$tau2 + stats::qnorm(c(0.025, 0.975)) * fit$se.tau2))
  meta_rows(as.numeric(fit$beta), fit$se, 2 * stats::pnorm(-abs(as.numeric(fit$beta) - null) / fit$se), fit$ci.lb, fit$ci.ub, sqrt(fit$tau2), fit$QEp, tau_ci)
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

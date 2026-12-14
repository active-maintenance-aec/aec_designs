# Sarkar and Coppock (2026), religious messages, declared as a meta-analysis ----
# The unit is a study's published estimate. A cell is a message type (religious message against pure control, religious
# gloss against a secular message, religious endorsement against the same message without it) by estimand (the study's
# average effect, or the difference in conditional average effects by religiosity or by affiliation), each pooled on
# its own as in the paper's Table 4. In a cell, the true effects of K studies come from one distribution with mean mu
# and SD tau; the inquiries are mu and tau, the parameters of that superpopulation. Each estimate is its true effect
# plus a normal error at the study's published SE (times `se_scale`; an n multiplier m is se_scale = 1 / sqrt(m)).
# Parameters beyond the published model:
#   icc          share of tau^2 that sits between papers (0 is the published model: every estimate its own draw).
#                A paper's studies then share a paper-level effect, and the total SD of true effects stays tau.
#   k            number of PAPERS; NA is the published set. Otherwise whole papers are resampled with replacement with all
#                their estimates in the cell, each copy with its own paper label. The estimates that go with k papers
#                vary with the draw.
#   error_cor    correlation of sampling errors among a paper's estimates (0 is the published model). The deposit's
#                estimates do not carry a covariance; the microdata show that some studies of one paper share a control group.
#   selection    probability, relative to a significant one, that an estimate not significant at 0.05 (two-sided) enters the
#                corpus. 1 is none. A hypothetical, with K held at the published value. Selection acts on the paper: a paper
#                is accepted with probability equal to the mean of its estimates' entry probabilities, and a rejected paper is
#                redrawn whole, shared effect included.
#   se_slope     slope of the true effect on the published SE (centred at the cell's mean SE); 0 is the published model.
# Answer strategy: the paper's own estimator (REML, `robust(cluster = study, clubSandwich = TRUE)`: with one estimate per
# study the clusters are single estimates, so the correction does not address nesting within papers), then REML and DL on
# the SEs alone, the plain mean with its SE clustered on the paper, and the nested multilevel model
# (`rma.mv(random = ~ 1 | paper / estimate)`, CR2 clustered on the paper). Run from the repository root.

library(tidyverse)
library(DeclareDesign)

# The real data: one list per cell ----
corpus <- read_csv("studies/sarkar_coppock_2026_study_meta/output/corpus.csv", show_col_types = FALSE)
cell_data <- split(corpus, as.character(corpus$cell))

# Cell labels used by the real-data check ----
cell_labels <- function(message) str_c(c(rm = "Religious message", rg = "Religious gloss", re = "Religious endorsement")[[message]], " | ", c("Average effect", "Difference by religiosity", "Difference by affiliation"))

# Drawing one cell's estimates: papers, true effects, errors ----
# Carries the paper label, the SE, and the study key as columns, so the estimators read nothing outside their data.
draw_estimates <- local({
  cell_data <- cell_data
  function(data = NULL, cell, k, mu, tau, icc, se_scale, error_cor, selection, se_slope) {
    cd <- cell_data[[cell]]
    papers <- unique(cd$paper)
    real <- is.na(k) || k == length(papers)
    drawn <- if (real) papers else sample(papers, k, replace = TRUE)
    rows <- purrr::imap(drawn, \(p, copy) {
      d <- cd[cd$paper == p, ]
      tibble::tibble(paper_key = if (real) p else paste0("copy", copy), study_key = paste0(paper_key, "_", seq_len(nrow(d))), se_real = d$std.error, se = d$std.error * se_scale)
    }) |>
      dplyr::bind_rows()
    paper_effect <- stats::setNames(stats::rnorm(length(unique(rows$paper_key))), unique(rows$paper_key))
    paper_error <- stats::setNames(stats::rnorm(length(unique(rows$paper_key))), unique(rows$paper_key))
    draw_theta <- function(i) mu + se_slope * (rows$se_real[i] - mean(cd$std.error)) + tau * (sqrt(icc) * paper_effect[rows$paper_key[i]] + sqrt(1 - icc) * stats::rnorm(length(i)))
    draw_error <- function(i) rows$se[i] * (sqrt(error_cor) * paper_error[rows$paper_key[i]] + sqrt(1 - error_cor) * stats::rnorm(length(i)))
    all_rows <- seq_len(nrow(rows))
    theta <- draw_theta(all_rows)
    error <- draw_error(all_rows)
    if (selection < 1) {
      # Selection acts on the paper: each estimate enters with probability 1 if significant at 0.05 and `selection` if not; the
      # paper is accepted with probability equal to the mean of its estimates' entry probabilities; a rejected paper is
      # redrawn whole (its shared effect, its within-paper effects, and its errors).
      stopifnot(error_cor == 0)
      pending <- names(paper_effect)
      repeat {
        in_pending <- rows$paper_key %in% pending
        entry <- ifelse(abs(theta + error) / rows$se > stats::qnorm(0.975), 1, selection)
        accept_prob <- tapply(entry[in_pending], rows$paper_key[in_pending], mean)
        pending <- names(accept_prob)[stats::runif(length(accept_prob)) >= accept_prob]
        if (length(pending) == 0) break
        paper_effect[pending] <- stats::rnorm(length(pending))
        redraw <- which(rows$paper_key %in% pending)
        theta[redraw] <- draw_theta(redraw)
        error[redraw] <- draw_error(redraw)
      }
    }
    rows$theta <- unname(theta)
    rows$error <- unname(error)
    rows
  }
})

# Pooling one cell's estimates; one row for mu and one for tau ----
# The paper's fit uses metafor's default optimizer settings (the step-halving control used for the others moves a REML tau near zero by a few thousandths). Failure to fit returns NA rows, so the share of failed fits is a diagnosand.
pool_meta <- function(data, method) {
  na_rows <- tibble::tibble(term = c("mu", "tau"), inquiry = c("mu", "tau"), estimate = NA_real_, std.error = NA_real_, p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)
  if (method == "mean") {
    centred <- split(data$estimate - mean(data$estimate), data$paper_key)
    k <- length(centred)
    se_mean <- sqrt(k / (k - 1) * sum(purrr::map_dbl(centred, sum)^2)) / nrow(data)
    return(tibble::tibble(
      term = c("mu", "tau"), inquiry = c("mu", "tau"),
      estimate = c(mean(data$estimate), sqrt(max(0, stats::var(data$estimate) - mean(data$se^2)))),
      std.error = c(se_mean, NA_real_),
      p.value = c(2 * stats::pt(-abs(mean(data$estimate) / se_mean), k - 1), NA_real_),
      conf.low = c(mean(data$estimate) - stats::qt(0.975, k - 1) * se_mean, NA_real_),
      conf.high = c(mean(data$estimate) + stats::qt(0.975, k - 1) * se_mean, NA_real_)))
  }
  if (method == "MV") {
    fit <- tryCatch(
      metafor::rma.mv(yi = data$estimate, V = data$se^2, random = ~ 1 | paper_key / study_key, data = data, method = "REML") |>
        metafor::robust(cluster = data$paper_key, clubSandwich = TRUE),
      error = \(e) NULL)
    if (is.null(fit) || !is.finite(fit$se)) return(na_rows)
    return(tibble::tibble(
      term = c("mu", "tau"), inquiry = c("mu", "tau"),
      estimate = c(as.numeric(fit$beta), sqrt(sum(fit$sigma2))),
      std.error = c(fit$se, NA_real_), p.value = c(fit$pval, NA_real_),
      conf.low = c(fit$ci.lb, NA_real_), conf.high = c(fit$ci.ub, NA_real_)))
  }
  fit <- tryCatch(metafor::rma(yi = data$estimate, sei = data$se, method = if (method == "paper") "REML" else method, control = if (method == "paper") list() else list(stepadj = 0.5, maxiter = 1000)), error = \(e) NULL)
  if (is.null(fit)) return(na_rows)
  if (method == "paper") {
    fit <- tryCatch(metafor::robust(fit, cluster = data$study_key, clubSandwich = TRUE), error = \(e) NULL)
    if (is.null(fit)) return(na_rows)
  }
  tibble::tibble(
    term = c("mu", "tau"), inquiry = c("mu", "tau"),
    estimate = c(as.numeric(fit$beta), sqrt(fit$tau2)),
    std.error = c(fit$se, NA_real_), p.value = c(fit$pval, fit$QEp),
    conf.low = c(fit$ci.lb, NA_real_), conf.high = c(fit$ci.ub, NA_real_))
}

# Diagnosands: failures are counted, not dropped silently ----
meta_diagnosands <- declare_diagnosands(
  bias = mean(estimate - estimand, na.rm = TRUE),
  sd_estimate = sd(estimate, na.rm = TRUE),
  rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)),
  mean_se = mean(std.error, na.rm = TRUE),
  power = mean(p.value <= 0.05, na.rm = TRUE),
  coverage = mean(estimand >= conf.low & estimand <= conf.high, na.rm = TRUE),
  fail_share = mean(is.na(estimate)),
  mean_estimate = mean(estimate, na.rm = TRUE),
  mean_estimand = mean(estimand, na.rm = TRUE))

# Parameters: the first cell, the published mu and tau, the published set of papers ----
cell <- "Religious message | Average effect"
mu <- 0.01174511
tau <- 0.0357
icc <- 0
k <- NA_real_
se_scale <- 1
error_cor <- 0
selection <- 1
se_slope <- 0

meta_design <-
  declare_model(handler = draw_estimates, cell = cell, k = k, mu = mu, tau = tau, icc = icc, se_scale = se_scale, error_cor = error_cor, selection = selection, se_slope = se_slope) +
  declare_inquiry(mu = mu, tau = tau) +
  declare_measurement(estimate = theta + error) +
  declare_estimator(handler = label_estimator(pool_meta), method = "paper", label = "REML, CR2 on study (the paper's)") +
  declare_estimator(handler = label_estimator(pool_meta), method = "REML", label = "REML, SEs only") +
  declare_estimator(handler = label_estimator(pool_meta), method = "DL", label = "DL, SEs only") +
  declare_estimator(handler = label_estimator(pool_meta), method = "mean", label = "Plain mean, SE clustered on paper") +
  declare_estimator(handler = label_estimator(pool_meta), method = "MV", label = "Nested multilevel, CR2 on paper")

# Schwarz and Coppock (2022), 67 candidate-choice experiments, declared as a meta-analysis ----
# The unit is an experiment's published estimate. A cell is the paper's own cut of the 67 experiments: "all" (the average
# effect of a female candidate, in proportions), or the subgroup effects by respondent gender, respondent party, and
# candidate race, each analysed as a contrast between pooled subgroup estimates. In a cell, each experiment's true effect
# (for each subgroup it reports) is drawn from a normal distribution whose mean and SD are the pooled values; each
# estimate is its true effect plus a normal error at the published SE. Three features of the real corpus are parameters:
#   icc: the share of tau^2 that sits between papers (a paper effect shared by its experiments); 0 is the published model.
#   rho: the correlation of an experiment's true effects across subgroups (the contrasts' two sides come from the same
#        experiments, so the paper's z test on two independent pooled estimates is not independent).
#   error_cor: the correlation of sampling errors among estimates of the same paper (a shared survey), and in the race
#        cell also between the two subgroups of one experiment (the same respondents rated both candidate races).
#        The deposit has no microdata, so the correlation is hypothesized, never estimated.
#   selection: the probability, relative to a significant estimate, that an estimate not significant at 0.05 enters the
#        corpus (1 is no selection); selection acts on the paper (accepted with probability equal to the mean of its
#        estimates' entry probabilities, a rejected paper redrawn whole); holding K at the published value. Average effects only.
#   se_slope: in cells where estimates correlate with SEs (|r| > 0.3 within a subgroup), the true effect varies with the SE
#        at the fitted within-subgroup slope; 0 is the published model.
# `mu` is the mean true effect of the cell's reference subgroup (the average effect in "all"); `effect_mult` multiplies the
# published offsets of the other subgroups from the reference (so 0 is no contrast); `tau_mult` multiplies the published
# SD of true effects. `k` resamples whole papers with all their experiments until k papers are drawn (NA is the published
# set). `se_scale` multiplies the published SEs (n times m respondents is se_scale = 1 / sqrt(m)).
# The answer strategy is the paper's (DL with normal quantiles; for contrasts, two pooled estimates and a z test on their
# difference), then estimators that differ from it. Run from the repository root.

library(tidyverse)
library(DeclareDesign)

# The real data (horiuchi_1 corrected from its microdata; see data.R) and the pooled values ----
estimates <- read_csv("studies/schwarz_coppock_2022_study_meta/output/estimates.csv", show_col_types = FALSE)

reference_group <- c(all = "All experiments", gender = "Male respondents", party = "Republican respondents", race = "Black candidate")
contrast_groups <- list(all = character(0), gender = "Female respondents", party = c("Democratic respondents", "Independent respondents"), race = "White candidate")

# Published parameters by cell and group: the DL mean and tau, and the within-group slope of estimates on SEs ----
published_pars <-
  estimates |>
  summarize(
    k = n(), median_se = median(std.error),
    mu = as.numeric(metafor::rma(yi = estimate, sei = std.error, method = "DL", data = pick(everything()))$b),
    tau = sqrt(metafor::rma(yi = estimate, sei = std.error, method = "DL", data = pick(everything()))$tau2),
    slope = unname(stats::coef(stats::lm(estimate ~ I(std.error - median(std.error))))[2]),
    .by = c(cell, group))

# Hypothesized or estimated correlation of true effects by cell (output/true_correlation.csv) ----
true_correlation <- read_csv("studies/schwarz_coppock_2022_study_meta/output/true_correlation.csv", show_col_types = FALSE)
rho_published <- c(all = 0, gender = true_correlation$rho_used[true_correlation$cell == "gender"], party = 0.5, race = 0.5)
paper_share_published <- read_csv("studies/schwarz_coppock_2022_study_meta/output/paper_share.csv", show_col_types = FALSE) |> filter(sample == "corrected") |> pull(paper_share)

cell_data <-
  split(estimates, estimates$cell) |>
  map(\(x) {
    x |>
      mutate(group = factor(group, levels = c(reference_group[[x$cell[[1]]]], contrast_groups[[x$cell[[1]]]]))) |>
      arrange(paper, experiment, group)
  })

# Drawing one cell ----
# Each paper draws a shared effect and shared errors for its experiments, and is redrawn whole until it passes selection:
# it enters with probability equal to the mean over its estimates of 1 (significant) or `selection`. Effects are
# correlated by `rho` across the subgroups of a paper, and of an experiment. Errors share a paper factor (the same survey)
# within a subgroup, or across both subgroups in the race cell (the same respondents rated both candidate races).
draw_cell <- local({
  cell_data <- cell_data
  published_pars <- published_pars
  function(data = NULL, cell, k, se_scale, mu, effect_mult, tau_mult, icc, rho, error_cor, selection, se_slope) {
    corpus <- cell_data[[cell]]
    pars <- published_pars[published_pars$cell == cell, ]
    pars <- pars[match(levels(corpus$group), pars$group), ]
    mu_group <- mu + effect_mult * (pars$mu - pars$mu[1])
    tau_group <- tau_mult * pars$tau
    slope_group <- se_slope * pars$slope
    n_group <- length(mu_group)
    corr <- matrix(rho, n_group, n_group)
    diag(corr) <- 1
    correlated <- function(n) matrix(rnorm(n * n_group), n, n_group) %*% chol(corr)
    stopifnot(selection == 1 || cell == "all")
    draw_paper <- function(paper_id, copy) {
      rows <- corpus |>
        filter(paper == !!paper_id) |>
        transmute(
          paper = str_c("p", copy), experiment = str_c("p", copy, "_", experiment), g = as.integer(group), group = as.character(group),
          se = std.error * se_scale, mean_effect = mu_group[g] + slope_group[g] * (std.error - median(corpus$std.error)))
      experiments <- unique(rows$experiment)
      repeat {
        paper_effect <- correlated(1)
        experiment_effect <- correlated(length(experiments))[match(rows$experiment, experiments), , drop = FALSE]
        shared_error <- if (cell == "race") rnorm(1) else rnorm(n_group)[rows$g]
        rows <- rows |>
          mutate(
            theta = mean_effect + tau_group[g] * (sqrt(icc) * paper_effect[g] + sqrt(1 - icc) * experiment_effect[cbind(row_number(), g)]),
            error = se * (sqrt(error_cor) * shared_error + sqrt(1 - error_cor) * rnorm(n())))
        entry <- if_else(abs(rows$theta + rows$error) / rows$se > qnorm(0.975), 1, selection)
        if (runif(1) < mean(entry)) return(select(rows, paper, experiment, group, se, theta, error))
      }
    }
    papers <- unique(corpus$paper)
    if (!is.na(k) && k != length(papers)) papers <- sample(papers, k, replace = TRUE)
    imap(papers, draw_paper) |> list_rbind()
  }
})

# The inquiries: the cell's mu and tau, or its contrasts ----
cell_inquiries <- local({
  published_pars <- published_pars
  function(data = NULL, cell, mu, effect_mult, tau_mult) {
    pars <- published_pars[published_pars$cell == cell, ]
    ref <- pars[pars$group == reference_group[[cell]], ]
    others <- pars[pars$group %in% contrast_groups[[cell]], ]
    others <- others[match(contrast_groups[[cell]], others$group), ]
    if (cell == "all") return(tibble::tibble(inquiry = c("mu", "tau"), estimand = c(mu, tau_mult * ref$tau)))
    tibble::tibble(inquiry = c("contrast", "contrast_2")[seq_len(nrow(others))], estimand = effect_mult * (others$mu - ref$mu))
  }
})

# Pooling: returns rows named by inquiry; every estimator reads only its data argument ----
na_rows <- function(inquiries) {
  tibble::tibble(term = inquiries, inquiry = inquiries, estimate = NA_real_, std.error = NA_real_, p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)
}

pool_rows <- function(inquiry, estimate, std.error, p.value, df = Inf) {
  tibble::tibble(term = inquiry, inquiry = inquiry, estimate, std.error, p.value,
    conf.low = estimate - stats::qt(0.975, df) * std.error, conf.high = estimate + stats::qt(0.975, df) * std.error)
}

# The paper's pooling of one subgroup: rmeta::meta.summaries(method = "random") is DerSimonian-Laird with normal quantiles
dl_pool <- function(estimate, se) {
  fit <- metafor::rma(yi = estimate, sei = se, method = "DL")
  list(mean = as.numeric(fit$b), se = fit$se, tau = sqrt(fit$tau2), q_p = fit$QEp)
}

# Subgroup experiments with both sides of a contrast, differenced within experiment (disjoint respondents: errors
# independent; in the race cell the real errors are correlated, which the paired SE here ignores, as the paper's does)
paired_differences <- function(data, group_a, group_b) {
  a <- data[data$group == group_a, c("paper", "experiment", "estimate", "se")]
  b <- data[data$group == group_b, c("paper", "experiment", "estimate", "se")]
  m <- merge(a, b, by = c("paper", "experiment"), suffixes = c("_a", "_b"))
  data.frame(paper = m$paper, experiment = m$experiment, d = m$estimate_a - m$estimate_b, se = sqrt(m$se_a^2 + m$se_b^2))
}

# A fit that fails in one simulation returns NULL, and its rows NA, rather than stopping the run
try_fit <- function(expr) tryCatch(expr, error = \(e) NULL)
fit_row <- function(inquiry, fit) {
  tibble::tibble(term = inquiry, inquiry = inquiry, estimate = as.numeric(fit$beta), std.error = fit$se, p.value = fit$pval, conf.low = fit$ci.lb, conf.high = fit$ci.ub)
}
tau_row <- function(tau, p.value = NA_real_) {
  tibble::tibble(term = "tau", inquiry = "tau", estimate = tau, std.error = NA_real_, p.value = p.value, conf.low = NA_real_, conf.high = NA_real_)
}
# The nested multilevel model (experiments within papers) with CR2 standard errors clustered on the paper
nested_cr2 <- function(yi, se, data) {
  fit <- try_fit(metafor::rma.mv(yi = yi, V = se^2, random = ~ 1 | paper / experiment, data = data))
  robust <- if (!is.null(fit)) try_fit(metafor::robust(fit, cluster = data$paper, clubSandwich = TRUE))
  if (!is.null(robust)) list(fit = fit, robust = robust)
}

# Pooling the all-experiments cell: the mean (mu) and tau ----
pool_all <- function(data, method) {
  if (method == "mean") {
    # The plain mean, with its SE clustered on the paper and k - 1 degrees of freedom
    k <- dplyr::n_distinct(data$paper)
    m <- mean(data$estimate)
    se <- sqrt(k / (k - 1) * sum(tapply(data$estimate - m, data$paper, sum)^2)) / nrow(data)
    return(dplyr::bind_rows(pool_rows("mu", m, se, 2 * stats::pt(-abs(m / se), k - 1), k - 1), tau_row(sqrt(max(0, stats::var(data$estimate) - mean(data$se^2))))))
  }
  if (method == "nested") {
    nested <- nested_cr2(data$estimate, data$se, data)
    if (is.null(nested)) return(na_rows(c("mu", "tau")))
    return(dplyr::bind_rows(fit_row("mu", nested$robust), tau_row(sqrt(sum(nested$fit$sigma2)))))
  }
  fit <- try_fit(metafor::rma(yi = data$estimate, sei = data$se, method = method, control = list(stepadj = 0.5, maxiter = 1000)))
  if (is.null(fit)) return(na_rows(c("mu", "tau")))
  dplyr::bind_rows(fit_row("mu", fit), tau_row(sqrt(fit$tau2), fit$QEp))
}

# Pooling a contrast cell: each group's difference from the reference group ----
pool_meta <- function(data, method, cell) {
  if (cell == "all") return(pool_all(data, method))
  contrasts <- list(gender = c(contrast = "Female respondents"), party = c(contrast = "Democratic respondents", contrast_2 = "Independent respondents"), race = c(contrast = "White candidate"))[[cell]]
  reference <- c(gender = "Male respondents", party = "Republican respondents", race = "Black candidate")[[cell]]
  # The paper's method: pool each group separately by DL and difference the two pooled means
  if (method == "paper") {
    ref <- try_fit(dl_pool(data$estimate[data$group == reference], data$se[data$group == reference]))
    if (is.null(ref)) return(na_rows(names(contrasts)))
    return(purrr::imap(contrasts, \(g, name) {
      other <- try_fit(dl_pool(data$estimate[data$group == g], data$se[data$group == g]))
      if (is.null(other)) return(na_rows(name))
      d <- other$mean - ref$mean
      se <- sqrt(other$se^2 + ref$se^2)
      pool_rows(name, d, se, 2 * stats::pnorm(-abs(d / se)))
    }) |>
      dplyr::bind_rows())
  }
  # The alternatives pool the within-experiment differences, by DL or by the nested model
  purrr::imap(contrasts, \(g, name) {
    pd <- paired_differences(data, g, reference)
    if (nrow(pd) < 4) return(na_rows(name))
    fit <- if (method == "paired_dl") try_fit(metafor::rma(yi = pd$d, sei = pd$se, method = "DL")) else nested_cr2(pd$d, pd$se, pd)$robust
    if (is.null(fit)) na_rows(name) else fit_row(name, fit)
  }) |>
    dplyr::bind_rows()
}

# Diagnosands: the standard ones, computed over the simulations in which the estimator returned an estimate, plus the share that failed ----
meta_diagnosands <- declare_diagnosands(
  mean_estimand = mean(estimand), mean_estimate = mean(estimate, na.rm = TRUE), bias = mean(estimate - estimand, na.rm = TRUE),
  sd_estimate = sd(estimate, na.rm = TRUE), rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)),
  power = mean(p.value < 0.05, na.rm = TRUE), coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
  failed = mean(is.na(estimate)), keep_defaults = FALSE)

# Parameters: the cell, the published mean of the reference group, and the published model (independent, no selection) ----
cell <- "all"
mu <- published_pars$mu[published_pars$cell == "all"]
effect_mult <- 1
tau_mult <- 1
icc <- 0
rho <- 0
k <- NA_real_
se_scale <- 1
error_cor <- 0
selection <- 1
se_slope <- 0

estimators_for <- function(cell) {
  if (cell == "all") {
    list(c("DL (the paper's)", "DL"), c("REML", "REML"), c("Plain mean, clustered on paper", "mean"), c("Nested multilevel, CR2", "nested"))
  } else {
    list(c("Two DL pools, z test (the paper's)", "paper"), c("Paired DL", "paired_dl"), c("Paired nested multilevel, CR2", "paired_nested"))
  }
}

make_design <- function(cell) {
  d <- declare_model(handler = draw_cell, cell = cell, k = k, se_scale = se_scale, mu = mu, effect_mult = effect_mult, tau_mult = tau_mult, icc = icc, rho = rho, error_cor = error_cor, selection = selection, se_slope = se_slope) +
    declare_inquiry(handler = cell_inquiries, cell = cell, mu = mu, effect_mult = effect_mult, tau_mult = tau_mult) +
    declare_measurement(estimate = theta + error)
  for (e in estimators_for(cell)) {
    d <- d + declare_estimator(handler = label_estimator(pool_meta), method = e[[2]], cell = cell, label = e[[1]])
  }
  d
}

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

# Drawing one cell: true effects, then errors, with whole papers resampled when k differs from the published set ----
draw_cell <- local({
  cell_data <- cell_data
  published_pars <- published_pars
  function(data = NULL, cell, k, se_scale, mu, effect_mult, tau_mult, icc, rho, error_cor, selection, se_slope) {
    cd <- cell_data[[cell]]
    pars <- published_pars[published_pars$cell == cell, ]
    pars <- pars[match(levels(cd$group), pars$group), ]
    ref_mu <- pars$mu[1]
    mu_g <- mu + effect_mult * (pars$mu - ref_mu)
    tau_g <- tau_mult * pars$tau
    slope_g <- se_slope * pars$slope
    n_g <- length(mu_g)
    corr <- matrix(rho, n_g, n_g)
    diag(corr) <- 1
    chol_corr <- chol(corr)
    papers <- unique(cd$paper)
    drawn <- if (is.na(k) || k == length(papers)) papers else sample(papers, k, replace = TRUE)
    rows <- purrr::imap(drawn, \(p, copy) {
      x <- cd[cd$paper == p, ]
      x$paper_key <- paste0("p", copy)
      x$experiment_key <- paste0("p", copy, "_", x$experiment)
      x
    }) |>
      dplyr::bind_rows()
    rows$se <- rows$std.error * se_scale
    g <- as.integer(rows$group)
    paper_keys <- unique(rows$paper_key)
    experiment_keys <- unique(rows$experiment_key)
    # Correlated draws across the subgroups of a paper or experiment: one row per key, one column per subgroup
    correlated <- function(keys) matrix(stats::rnorm(length(keys) * n_g), length(keys), n_g) %*% chol_corr
    paper_effect <- correlated(paper_keys)
    experiment_effect <- correlated(experiment_keys)
    pe <- paper_effect[cbind(match(rows$paper_key, paper_keys), g)]
    ee <- experiment_effect[cbind(match(rows$experiment_key, experiment_keys), g)]
    se_centered <- rows$se / se_scale - stats::median(cd$std.error)
    rows$theta <- mu_g[g] + slope_g[g] * se_centered + tau_g[g] * (sqrt(icc) * pe + sqrt(1 - icc) * ee)
    # Sampling errors: independent unless error_cor > 0, then correlated within a paper
    z <- stats::rnorm(nrow(rows))
    if (error_cor > 0) {
      z <- unlist(lapply(unname(split(seq_len(nrow(rows)), rows$paper_key)), \(i) {
        same_experiment <- outer(rows$experiment_key[i], rows$experiment_key[i], "==")
        same_group <- outer(g[i], g[i], "==")
        shared <- if (cell == "race") matrix(TRUE, length(i), length(i)) else !same_experiment & same_group
        r <- ifelse(shared, error_cor, 0)
        diag(r) <- 1
        stats::setNames(as.numeric(stats::rnorm(length(i)) %*% chol(r)), i)
      }))
      z <- z[order(as.integer(names(z)))]
    }
    rows$error <- rows$se * z
    # Selection acts on the paper, not the estimate: each estimate has an entry probability (1 if significant at 0.05,
    # `selection` if not), a paper is accepted with probability equal to the mean of its estimates' entry probabilities, and
    # a rejected paper is redrawn entirely (its shared effect, its experiments' effects, and its errors). The same rule
    # applies at every icc, so the between-paper variance is selected on too. Holding K at the published value.
    if (selection < 1) {
      stopifnot(cell == "all", error_cor == 0, se_slope == 0)
      for (iter in 1:500) {
        entry <- ifelse(abs(rows$theta + rows$error) / rows$se > stats::qnorm(0.975), 1, selection)
        accept_prob <- tapply(entry, rows$paper_key, mean)
        rejected <- names(accept_prob)[stats::runif(length(accept_prob)) >= accept_prob]
        if (length(rejected) == 0) break
        redraw <- rows$paper_key %in% rejected
        new_pe <- stats::setNames(stats::rnorm(length(rejected)), rejected)
        experiments <- unique(rows$experiment_key[redraw])
        new_ee <- stats::setNames(stats::rnorm(length(experiments)), experiments)
        rows$theta[redraw] <- mu_g[g[redraw]] + tau_g[g[redraw]] * (sqrt(icc) * new_pe[rows$paper_key[redraw]] + sqrt(1 - icc) * new_ee[rows$experiment_key[redraw]])
        rows$error[redraw] <- rows$se[redraw] * stats::rnorm(sum(redraw))
      }
    }
    rows |>
      dplyr::transmute(paper = paper_key, experiment = experiment_key, group = as.character(group), se, theta, error)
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

pool_meta <- function(data, method, cell) {
  contrasts <- list(all = character(0), gender = c(contrast = "Female respondents"), party = c(contrast = "Democratic respondents", contrast_2 = "Independent respondents"), race = c(contrast = "White candidate"))[[cell]]
  reference <- c(all = "All experiments", gender = "Male respondents", party = "Republican respondents", race = "Black candidate")[[cell]]
  inquiries <- if (cell == "all") c("mu", "tau") else names(contrasts)
  if (cell == "all") {
    if (method == "mean") {
      by_paper <- split(data$estimate - mean(data$estimate), data$paper)
      k <- length(by_paper)
      se_mean <- sqrt(k / (k - 1) * sum(vapply(by_paper, sum, numeric(1))^2)) / nrow(data)
      p <- 2 * stats::pt(-abs(mean(data$estimate) / se_mean), k - 1)
      return(dplyr::bind_rows(
        pool_rows("mu", mean(data$estimate), se_mean, p, k - 1),
        tibble::tibble(term = "tau", inquiry = "tau", estimate = sqrt(max(0, stats::var(data$estimate) - mean(data$se^2))), std.error = NA_real_, p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)))
    }
    if (method == "nested") {
      fit <- tryCatch(metafor::rma.mv(yi = data$estimate, V = data$se^2, random = ~ 1 | paper / experiment, data = data), error = function(e) NULL)
      if (is.null(fit)) return(na_rows(inquiries))
      rob <- tryCatch(metafor::robust(fit, cluster = data$paper, clubSandwich = TRUE), error = function(e) NULL)
      if (is.null(rob)) return(na_rows(inquiries))
      return(dplyr::bind_rows(
        tibble::tibble(term = "mu", inquiry = "mu", estimate = as.numeric(rob$beta), std.error = rob$se, p.value = rob$pval, conf.low = rob$ci.lb, conf.high = rob$ci.ub),
        tibble::tibble(term = "tau", inquiry = "tau", estimate = sqrt(sum(fit$sigma2)), std.error = NA_real_, p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)))
    }
    fit <- tryCatch(metafor::rma(yi = data$estimate, sei = data$se, method = method, control = list(stepadj = 0.5, maxiter = 1000)), error = function(e) NULL)
    if (is.null(fit)) return(na_rows(inquiries))
    return(dplyr::bind_rows(
      pool_rows("mu", as.numeric(fit$b), fit$se, fit$pval),
      tibble::tibble(term = "tau", inquiry = "tau", estimate = sqrt(fit$tau2), std.error = NA_real_, p.value = fit$QEp, conf.low = NA_real_, conf.high = NA_real_)))
  }
  # Contrast cells
  if (method == "paper") {
    ref <- tryCatch(dl_pool(data$estimate[data$group == reference], data$se[data$group == reference]), error = function(e) NULL)
    if (is.null(ref)) return(na_rows(inquiries))
    return(purrr::imap(contrasts, \(g, name) {
      other <- tryCatch(dl_pool(data$estimate[data$group == g], data$se[data$group == g]), error = function(e) NULL)
      if (is.null(other)) return(na_rows(name))
      d <- other$mean - ref$mean
      se <- sqrt(other$se^2 + ref$se^2)
      pool_rows(name, d, se, 2 * stats::pnorm(-abs(d / se)))
    }) |>
      dplyr::bind_rows())
  }
  purrr::imap(contrasts, \(g, name) {
    pd <- paired_differences(data, g, reference)
    if (nrow(pd) < 4) return(na_rows(name))
    if (method == "paired_dl") {
      fit <- tryCatch(metafor::rma(yi = pd$d, sei = pd$se, method = "DL"), error = function(e) NULL)
      if (is.null(fit)) return(na_rows(name))
      return(pool_rows(name, as.numeric(fit$b), fit$se, fit$pval))
    }
    fit <- tryCatch(metafor::rma.mv(yi = pd$d, V = pd$se^2, random = ~ 1 | paper / experiment, data = pd), error = function(e) NULL)
    if (is.null(fit)) return(na_rows(name))
    rob <- tryCatch(metafor::robust(fit, cluster = pd$paper, clubSandwich = TRUE), error = function(e) NULL)
    if (is.null(rob)) return(na_rows(name))
    tibble::tibble(term = name, inquiry = name, estimate = as.numeric(rob$beta), std.error = rob$se, p.value = rob$pval, conf.low = rob$ci.lb, conf.high = rob$ci.ub)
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

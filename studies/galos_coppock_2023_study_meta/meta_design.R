# Galos and Coppock (2023), a meta-regression of hiring audit experiments, declared ----
# The unit is a published estimate: one occupation's effect of a female applicant on callbacks, in percentage points,
# in one study. A cell is a corpus: the 298 field occupation CATEs of 57 audit studies (Table 1), the 31 survey
# CATEs of 12 experiments (Figure S3.3), or the 187 field CATEs by applicant ethnicity of 14 studies (Table 2).
# In a cell, estimate i in study s has true effect theta_i = a + b * x_i + shift * maj_i + gap * x_i * maj_i + u_i, where x
# is the occupation's fraction female (measured outside the studies and fixed), maj is 1 for the majority-status
# group (ethnicity cell only), and u_i = tau * (sqrt(icc) * z_s + sqrt(1 - icc) * z_i) with z standard normal: icc is
# the share of tau^2 that sits between studies (0 is the published model, which has no study effect). Each estimate
# is its true effect plus a normal error with the published SE times `se_scale` (an n multiplier m gives
# se_scale = 1 / sqrt(m)); errors within a study share a common factor at correlation `error_cor`. `k` is the number
# of studies: other than the cell's own, whole studies are resampled with all their estimates, each copy its own
# study. `selection` is the probability that an estimate that is not significant at 0.05 (two-sided) enters the
# corpus relative to a significant one; selection acts on the study (a study is
# accepted with probability equal to the mean of its estimates' entry probabilities; a rejected study is redrawn whole). a, b, tau, and icc describe the
# distribution before selection. `funnel` makes the true effect rise with the experiment's published SE at that slope
# (0 is the published model; used where the real estimates and SEs correlate above 0.3).
# The answer strategy is the paper's rma.uni (REML, normal-quantile tests, no study effect), then the same fit with
# CR2 standard errors clustered on the study, the nested multilevel model with CR2, and the paper's fixed-effects
# models (study; country and year) as alternative estimators. Run from the repository root.

library(tidyverse)
library(DeclareDesign)

# The real data: one table per cell ----
real_estimates <- read_csv("studies/galos_coppock_2023_study_meta/output/estimates.csv", show_col_types = FALSE)
cell_data <- split(real_estimates, real_estimates$cell)

# Drawing one cell's estimates: true effects, selection, and correlated sampling errors ----
# Carries the study label (`paper`), the SE, and the covariates as columns so every estimator reads only its data.
draw_estimates <- local({
  cell_data <- cell_data
  function(data = NULL, cell, a, b, shift, gap, tau, icc, k, se_scale, error_cor, selection, funnel) {
    cd <- cell_data[[cell]]
    studies <- unique(cd$study_id)
    drawn <- if (is.na(k) || k == length(studies)) studies else sample(studies, k, replace = TRUE)
    rows <- purrr::imap(drawn, \(s, copy) {
      d_s <- cd[cd$study_id == s, ]
      tibble::tibble(cell = cell, paper = paste0("copy", copy), est = paste0("copy", copy, "_", seq_len(nrow(d_s))), x = d_s$x, maj = d_s$maj,
        se = d_s$se * se_scale, se_published = d_s$se, country = paste0("copy", copy, "_", d_s$country), year = d_s$year, real_year = d_s$year)
    }) |>
      dplyr::bind_rows()
    rows$country <- sub("^copy[0-9]+_", "", rows$country)
    n <- nrow(rows)
    paper_index <- match(rows$paper, unique(rows$paper))
    n_papers <- max(paper_index)
    z_paper <- stats::rnorm(n_papers)
    e_paper <- stats::rnorm(n_papers)
    mean_effect <- a + b * rows$x + shift * rows$maj + gap * rows$x * rows$maj + funnel * (rows$se_published - mean(cd$se))
    u <- tau * (sqrt(icc) * z_paper[paper_index] + sqrt(1 - icc) * stats::rnorm(n))
    e <- rows$se * (sqrt(error_cor) * e_paper[paper_index] + sqrt(1 - error_cor) * stats::rnorm(n))
    # Selection acts on the study: each estimate's entry probability is 1 if significant at 0.05 and `selection` if
    # not; a study is accepted with probability equal to the mean of its estimates' entry probabilities, and a
    # rejected study is redrawn whole (shared effect, within-study effects, and errors); moderator values stay fixed.
    if (selection < 1) {
      pending <- seq_len(n_papers)
      for (attempt in 1:2000) {
        rows_pending <- which(paper_index %in% pending)
        entry <- ifelse(abs(mean_effect[rows_pending] + u[rows_pending] + e[rows_pending]) / rows$se[rows_pending] > 1.96, 1, selection)
        accept_prob <- tapply(entry, paper_index[rows_pending], mean)
        pending <- as.integer(names(accept_prob))[stats::runif(length(accept_prob)) > accept_prob]
        if (length(pending) == 0) break
        z_paper[pending] <- stats::rnorm(length(pending))
        e_paper[pending] <- stats::rnorm(length(pending))
        redraw <- which(paper_index %in% pending)
        u[redraw] <- tau * (sqrt(icc) * z_paper[paper_index[redraw]] + sqrt(1 - icc) * stats::rnorm(length(redraw)))
        e[redraw] <- rows$se[redraw] * (sqrt(error_cor) * e_paper[paper_index[redraw]] + sqrt(1 - error_cor) * stats::rnorm(length(redraw)))
      }
    }
    rows$theta <- mean_effect + u
    rows$error <- e
    rows
  }
})

# Estimating one cell's meta-regression ----
# Returns the slope on the fraction female (and, in the ethnicity cell, the majority group's slope and the difference
# in slopes), with tau. "published" is the paper's rma.uni (REML; z tests; no study effect). "clustered" is the same
# fit with robust(clubSandwich = TRUE) by study. "nested" is rma.mv with a random effect for the study and one for
# the estimate, then CR2 by study. "study_fe" and "country_year_fe" are the paper's Models 5 and 4.
estimate_gradient <- function(data, method) {
  ethnicity <- data$cell[1] == "ethnicity"
  terms <- c("slope", "tau", if (ethnicity) c("slope_majority", "difference"))
  na_rows <- tibble::tibble(term = terms, inquiry = terms, estimate = NA_real_, std.error = NA_real_, p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)
  base <- if (ethnicity) "x * maj" else "x"
  data <- as.data.frame(data)
  data$paper <- factor(data$paper)
  data$country <- factor(data$country)
  data$year <- factor(data$year)
  data$minority <- 1 - data$maj
  # Fixed effects need a factor with two levels; the survey cell has no country or year, so those estimators are undefined there
  extra <- switch(method,
    study_fe = if (nlevels(data$paper) > 1) " + paper" else "",
    country_year_fe = stringr::str_flatten(c(if (nlevels(data$year) > 1) " + year", if (nlevels(data$country) > 1) " + country")),
    "")
  if (method == "country_year_fe" && data$cell[1] == "survey") return(na_rows)
  # The matrix interface: metafor's formula interface re-evaluates the model frame and costs 20 times as much
  fit_one <- function(formula_text) {
    mods <- stats::model.matrix(stats::as.formula(formula_text), data = data)[, -1, drop = FALSE]
    fit <- tryCatch(suppressWarnings(
      if (method == "nested") {
        metafor::rma.mv(yi = data$estimate, V = data$se^2, mods = mods, random = ~ 1 | paper / est, data = data.frame(paper = data$paper, est = data$est), test = "t")
      } else {
        metafor::rma.uni(yi = data$estimate, sei = data$se, mods = mods, method = "REML")
      }), error = \(e) NULL)
    if (is.null(fit)) return(NULL)
    if (method %in% c("clustered", "nested")) {
      fit <- tryCatch(suppressWarnings(metafor::robust(fit, cluster = data$paper, clubSandwich = TRUE)), error = \(e) NULL)
    }
    fit
  }
  pick <- function(fit, name) {
    i <- match(name, rownames(fit$beta))
    if (is.na(i)) return(rep(NA_real_, 5))
    c(fit$beta[i], fit$se[i], fit$pval[i], fit$ci.lb[i], fit$ci.ub[i])
  }
  fit <- fit_one(paste("~", base, extra))
  if (is.null(fit)) return(na_rows)
  tau <- if (method == "nested") sqrt(sum(fit$sigma2)) else sqrt(fit$tau2)
  rows <- list(slope = pick(fit, "x"), tau = c(tau, NA, NA, NA, NA))
  if (ethnicity) {
    fit_min <- fit_one(paste("~ x * minority", extra))
    rows$slope_majority <- if (is.null(fit_min)) rep(NA_real_, 5) else pick(fit_min, "x")
    rows$difference <- pick(fit, "x:maj")
  }
  rows <- do.call(rbind, rows)
  tibble::tibble(term = rownames(rows), inquiry = rownames(rows), estimate = rows[, 1], std.error = rows[, 2], p.value = rows[, 3], conf.low = rows[, 4], conf.high = rows[, 5])
}

# The real data as the design's data frame (used by real_data_check.R) ----
real_data <- function(cell) {
  cell_data[[cell]] |>
    transmute(cell, paper = study_id, est = str_c(study_id, "_", occupation), x, maj, se, estimate, country, year)
}

# Parameters: the field cell's published fit, with the mean effect held at its published value when the slope changes ----
cell <- "field"
a <- -3.0238
b <- 8.1532
shift <- 0
gap <- 0
tau <- 3.546
icc <- 0
k <- NA_real_
se_scale <- 1
error_cor <- 0
selection <- 1
funnel <- 0

meta_design <-
  declare_model(handler = draw_estimates, cell = cell, a = a, b = b, shift = shift, gap = gap, tau = tau, icc = icc, k = k, se_scale = se_scale, error_cor = error_cor, selection = selection, funnel = funnel) +
  declare_inquiry(slope = b, tau = tau, slope_majority = b + gap, difference = gap) +
  declare_measurement(estimate = theta + error) +
  declare_estimator(handler = label_estimator(estimate_gradient), method = "published", label = "rma.uni, REML (paper)") +
  declare_estimator(handler = label_estimator(estimate_gradient), method = "clustered", label = "rma.uni, CR2 by study") +
  declare_estimator(handler = label_estimator(estimate_gradient), method = "nested", label = "rma.mv nested, CR2 by study") +
  declare_estimator(handler = label_estimator(estimate_gradient), method = "study_fe", label = "rma.uni, study fixed effects") +
  declare_estimator(handler = label_estimator(estimate_gradient), method = "country_year_fe", label = "rma.uni, country and year fixed effects")

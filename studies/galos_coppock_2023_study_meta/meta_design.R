# Galos and Coppock (2023), a meta-regression of hiring audit experiments, declared ----
# The unit is a published estimate: one occupation's effect of a female applicant on callbacks, in one study. True
# effects lie around a line in the occupation's fraction female x (slope b) with SD tau, of which a share icc is a
# study effect; each estimate adds a normal error at its published SE. The question is what the paper's estimator,
# which treats the occupations as independent, does when occupations from one study are not. Run from the repository
# root; the page's bullets define every parameter.

library(tidyverse)
library(DeclareDesign)
library(metafor)

# The real data: one table per cell ----
real_estimates <- read_csv("studies/galos_coppock_2023_study_meta/output/estimates.csv", show_col_types = FALSE)
cell_data <- split(real_estimates, real_estimates$cell)

# Drawing a literature ----
# Each study draws a shared effect for its occupations and a shared error, and is redrawn whole until it passes
# selection: it enters with probability equal to the mean over its estimates of 1 (significant) or `selection`.
draw_estimates <- local({
  cell_data <- cell_data
  function(data = NULL, cell, a, b, shift, gap, tau, icc, k, se_scale, error_cor, selection, funnel) {
    corpus <- cell_data[[cell]]
    study_ids <- unique(corpus$study_id)
    if (!is.na(k)) study_ids <- sample(study_ids, k, replace = TRUE)
    draw_study <- function(study_id, copy) {
      study <- corpus |>
        filter(study_id == !!study_id) |>
        transmute(cell, paper = str_c("copy", copy), est = str_c(paper, "_", row_number()), x, maj, country, year,
          mean_effect = a + b * x + shift * maj + gap * x * maj + funnel * (se - mean(corpus$se)), se = se * se_scale)
      repeat {
        study <- study |>
          mutate(
            theta = mean_effect + tau * (sqrt(icc) * rnorm(1) + sqrt(1 - icc) * rnorm(n())),
            error = se * (sqrt(error_cor) * rnorm(1) + sqrt(1 - error_cor) * rnorm(n())))
        entry <- if_else(abs(study$theta + study$error) / study$se > 1.96, 1, selection)
        if (runif(1) < mean(entry)) return(study)
      }
    }
    imap(study_ids, draw_study) |> list_rbind()
  }
})

# Estimating the slope ----
# "published" is the paper's rma.uni (REML, z tests, no study effect); "clustered" adds CR2 standard errors by study;
# "nested" is rma.mv with a study and an estimate random effect, then CR2 by study; "study_fe" and "country_year_fe"
# are the paper's Models 5 and 4. In the ethnicity cell the model is x * maj: the slope on x is the minority slope,
# x:maj is the difference, and a refit with the groups swapped gives the majority slope.
fit_slope <- function(data, rhs, method) {
  mods <- model.matrix(reformulate(rhs), data)[, -1, drop = FALSE]
  fit <- if (method == "nested") {
    rma.mv(yi = data$estimate, V = data$se^2, mods = mods, random = ~ 1 | paper / est, data = data, test = "t")
  } else {
    rma.uni(yi = data$estimate, sei = data$se, mods = mods, method = "REML")
  }
  if (method %in% c("clustered", "nested")) fit <- robust(fit, cluster = data$paper, clubSandwich = TRUE)
  fit
}

tidy_term <- function(fit, name, inquiry) {
  s <- coef(summary(fit))[name, ]
  tibble(term = inquiry, inquiry, estimate = s$estimate, std.error = s$se, p.value = s$pval, conf.low = s$ci.lb, conf.high = s$ci.ub)
}

estimate_gradient <- function(data, method) {
  ethnicity <- data$cell[1] == "ethnicity"
  data <- data |> mutate(minority = 1 - maj, across(c(paper, country, year), as.factor))
  fixed_effects <- switch(method, study_fe = "paper", country_year_fe = c("year", "country"), character(0))
  fixed_effects <- keep(fixed_effects, \(v) nlevels(data[[v]]) > 1)
  if (method == "country_year_fe" && data$cell[1] == "survey") return(tibble(term = "slope", inquiry = "slope", estimate = NA_real_))
  # A fit that fails to converge in one simulation returns NA rather than stopping the run
  fit <- tryCatch(suppressWarnings(fit_slope(data, c(if (ethnicity) "x * maj" else "x", fixed_effects), method)), error = \(e) NULL)
  if (is.null(fit)) return(tibble(term = "slope", inquiry = "slope", estimate = NA_real_))
  tau <- if (method == "nested") sqrt(sum(fit$sigma2)) else sqrt(fit$tau2)
  bind_rows(
    tidy_term(fit, "x", "slope"),
    tibble(term = "tau", inquiry = "tau", estimate = tau),
    if (ethnicity) tidy_term(suppressWarnings(fit_slope(data, c("x * minority", fixed_effects), method)), "x", "slope_majority"),
    if (ethnicity) tidy_term(fit, "x:maj", "difference"))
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

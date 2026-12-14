# Galos and Coppock (2023): variations for a future literature, and what one new experiment should expect ----
# Run from the repository root after meta_diagnose.R has written output/meta_diagnosands.csv and output/parameters.csv.
# A second declaration with the varied parameters as arguments; meta_design.R stays the literal design as run. All
# runs are in the field cell under the nested model (icc estimated from the data, tau published, selection none,
# independent errors), the world the paper's published estimator was not built for. Stages (GC_STAGE): curve (power of
# the slope test across slopes in multiples of the design's SD of the estimate), grid (number of studies K, half to
# double, by respondents per estimate, 0.5 to 4 times, at the meaningful slope), new (the new-experiment integrals,
# no simulation but one check row). `K` counts studies: whole studies are resampled with all their estimates.
# Four times the studies (about 1,200 estimates; one nested fit takes 40 seconds) is not simulated. GC_SMOKE=1 runs
# 3 simulations on two models and writes nothing. Two workers.

smoke <- identical(Sys.getenv("GC_SMOKE"), "1")
stage <- Sys.getenv("GC_STAGE", "all")
grid_sims <- as.integer(Sys.getenv("GC_SIMS", "300"))
source("studies/galos_coppock_2023_study_meta/meta_design.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)
set.seed(343)
output_dir <- "studies/galos_coppock_2023_study_meta/output"

save_cell <- function(diagnosands, stage, name) {
  if (!smoke) {
    cell_dir <- file.path(output_dir, "cells", stage)
    dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)
    write_csv(diagnosands, file.path(cell_dir, str_c(str_replace_all(name, "[^A-Za-z0-9]+", "_"), ".csv")))
  }
  print(str_glue("{format(Sys.time(), '%H:%M:%S')} {stage}: {name} done"))
  diagnosands
}

gradient_diagnosands <- declare_diagnosands(
  mean_estimand = mean(estimand), mean_estimate = mean(estimate, na.rm = TRUE), bias = mean(estimate - estimand, na.rm = TRUE),
  sd_estimate = sd(estimate, na.rm = TRUE), rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)), mean_se = mean(std.error, na.rm = TRUE),
  power = mean(p.value <= 0.05, na.rm = TRUE), coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
  failed = mean(is.na(estimate)))

p <- read_csv(file.path(output_dir, "parameters.csv"), show_col_types = FALSE) |> filter(cell == "field")
icc_nested <- p$icc_estimated

# The meaningful slope, named in advance: 3 points of callback between the 5th and 95th percentile occupations ----
# 3 points is about 2.7 times the average effect of a female applicant in the corpus (1.1 points), so a gradient that
# large moves the sign of the bias, not only its size; the paper's own slope is 5.7 points across the same range.
meaningful_points <- 3
meaningful_slope <- meaningful_points / (p$x_p95 - p$x_p5)

# The second declaration: the nested model at the published tau, with the estimators the variations need ----
cell <- "field"
a <- p$a
b <- p$b
shift <- 0
gap <- 0
tau <- p$tau
icc <- icc_nested
k <- NA_real_
se_scale <- 1
error_cor <- 0
selection <- 1
funnel <- 0
variation_design <-
  declare_model(handler = draw_estimates, cell = cell, a = a, b = b, shift = shift, gap = gap, tau = tau, icc = icc, k = k, se_scale = se_scale, error_cor = error_cor, selection = selection, funnel = funnel) +
  declare_inquiry(slope = b) +
  declare_measurement(estimate = theta + error) +
  declare_estimator(handler = label_estimator(estimate_gradient), method = "published", label = "rma.uni, REML (paper)") +
  declare_estimator(handler = label_estimator(estimate_gradient), method = "clustered", label = "rma.uni, CR2 by study")
curve_design <- variation_design + declare_estimator(handler = label_estimator(estimate_gradient), method = "nested", label = "rma.mv nested, CR2 by study")
at_slope <- \(slope) p$a + p$b * p$x_mean - slope * p$x_mean

run_models <- function(design, args, stage, sims) {
  args |>
    mutate(model_id = row_number()) |>
    pmap(\(model_id, b, k, se_scale, ...) {
      d <- redesign(design, a = at_slope(b), b = b, k = k, se_scale = se_scale)
      diagnose_design(d, sims = sims, diagnosands = gradient_diagnosands)$diagnosands_df |>
        filter(!is.na(estimator), inquiry == "slope") |>
        mutate(b = b, k = k, se_scale = se_scale, tau = p$tau, icc = icc_nested, sims = sims) |>
        save_cell(stage, str_c("m", model_id, "_b", round(b, 2), "_k", if_else(is.na(k), "published", as.character(k)), "_s", round(se_scale, 2)))
    }) |>
    list_rbind()
}

if (smoke) {
  out <- run_models(curve_design, tibble(b = c(0, meaningful_slope), k = c(NA, 28), se_scale = 1), "smoke", 3)
  print(out |> count(estimator))
  quit(save = "no")
}

# Power curve: slopes in multiples of the SD of the paper's estimator at a zero slope under the nested model ----
if (stage %in% c("all", "curve")) {
  sd_reference <-
    read_csv(file.path(output_dir, "meta_diagnosands.csv"), show_col_types = FALSE) |>
    filter(cell == "field", inquiry == "slope", estimator == "rma.uni, REML (paper)", b == 0, tau == p$tau, abs(icc - icc_nested) < 1e-9, selection == 1, error_cor == 0) |>
    pull(sd_estimate)
  stopifnot(length(sd_reference) == 1)
  multiples <- c(1, 2, 2.5, 3, 3.5, 4, 5)
  curve_out <- run_models(curve_design, tibble(b = multiples * sd_reference, k = NA_real_, se_scale = 1), "curve", grid_sims) |>
    mutate(sd_reference = sd_reference, sd_multiple = b / sd_reference, meaningful_slope = meaningful_slope)
  write_csv(curve_out, file.path(output_dir, "meta_power_curve.csv"))
}

# Variations: studies K (half, as run, double) by respondents per estimate (0.5, 1, 2, 4 times), at the meaningful slope ----
if (stage %in% c("all", "grid")) {
  n_multipliers <- c(0.5, 1, 2, 4)
  ks <- round(p$studies * c(0.5, 1, 2))
  grid <- expand_grid(k = ks, n_multiplier = n_multipliers) |> mutate(b = meaningful_slope, se_scale = 1 / sqrt(n_multiplier), k = if_else(k == p$studies, NA_real_, as.numeric(k))) |>
    arrange(desc(is.na(k)), k)
  grid_out <- run_models(variation_design, grid |> select(b, k, se_scale), "grid", grid_sims) |>
    mutate(n_multiplier = round(1 / se_scale^2, 2), k_studies = if_else(is.na(k), p$studies, k), k_multiple = k_studies / p$studies, meaningful_slope = meaningful_slope)
  write_csv(grid_out, file.path(output_dir, "meta_variations.csv"))
}

# One new experiment: its true effect is a draw from N(a + b x, tau); power by integration over that distribution ----
# An audit study of one occupation at fraction female x, with a published-corpus SE at the corpus's 25th, 50th, or
# 75th percentile. Power of the two-sided 0.05 test of its own estimate (normal quantile); the average-effect power
# plugs in the mean; the distribution-averaged power integrates over the draw of the true effect; the share is the
# probability that the true effect is at least 2.8 SEs from zero. tau at the ends of its interval (profile likelihood).
if (stage %in% c("all", "new")) {
  field <- real_data("field")
  # rma.uni's confint is the Q-profile interval, which here (13.2 to 27.0 for tau^2) excludes the REML estimate (12.6); rma.mv gives the profile-likelihood interval
  fit <- metafor::rma.mv(yi = field$estimate, V = field$se^2, mods = cbind(x = field$x), random = ~ 1 | est, data = data.frame(est = field$est))
  tau_ci <- sqrt(stats::confint(fit, sigma2 = 1)$random["sigma^2", ])
  taus <- tibble(tau_label = c("lower end", "published", "upper end"), tau = c(tau_ci[["ci.lb"]], tau_ci[["estimate"]], tau_ci[["ci.ub"]]))
  power_at <- \(theta, se) stats::pnorm(theta / se - 1.96) + stats::pnorm(-theta / se - 1.96)
  new_experiment <-
    expand_grid(
      occupation = c("5th percentile of fraction female", "average fraction female", "95th percentile of fraction female"),
      se_label = c("25th percentile", "median", "75th percentile"), taus) |>
    mutate(
      x = case_when(occupation == "5th percentile of fraction female" ~ p$x_p5, occupation == "average fraction female" ~ p$x_mean, .default = p$x_p95),
      se = case_when(se_label == "25th percentile" ~ p$se_p25, se_label == "median" ~ p$se_p50, .default = p$se_p75),
      mu = p$a + p$b * x) |>
    mutate(power_at_mean = power_at(mu, se))
  integrate_power <- \(mu, tau, se) stats::integrate(\(u) power_at(mu + tau * u, se) * stats::dnorm(u), -8, 8)$value
  new_experiment <- new_experiment |>
    mutate(
      power_over_effects = pmap_dbl(list(mu, tau, se), integrate_power),
      share_beyond = stats::pnorm((mu - 2.8 * se) / tau) + stats::pnorm((-mu - 2.8 * se) / tau))
  # One row checked by simulation: effects drawn from N(mu, tau), estimates drawn at the SE, 0.05 test
  check_row <- new_experiment |> filter(occupation == "average fraction female", se_label == "median", tau_label == "published")
  set.seed(343)
  sim_theta <- stats::rnorm(1e6, check_row$mu, check_row$tau)
  sim_estimate <- sim_theta + stats::rnorm(1e6, 0, check_row$se)
  new_experiment <- new_experiment |>
    mutate(simulated_power_over_effects = if_else(row_number() == which(occupation == "average fraction female" & se_label == "median" & tau_label == "published"), mean(abs(sim_estimate / check_row$se) > 1.96), NA_real_),
      simulated_share_beyond = if_else(!is.na(simulated_power_over_effects), mean(abs(sim_theta) >= 2.8 * check_row$se), NA_real_))
  write_csv(new_experiment, file.path(output_dir, "new_experiment.csv"))
  print(new_experiment, width = Inf, n = Inf)
}

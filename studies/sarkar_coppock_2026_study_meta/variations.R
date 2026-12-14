# Sarkar and Coppock (2026): Stage 5 variations ----
# Run from the repository root. Three parts, chosen with SARKAR_STAGE (new_experiment, curve, grid; default all).
#  new_experiment: what one new experiment should expect. Its true effect is a draw from N(mu, tau), so at the corpus's
#    25th, 50th, and 75th percentile SEs the script integrates numerically over that distribution (the power at the average
#    effect, the power averaged over the distribution of effects, and the share of true effects at least 2.8 SEs from zero),
#    at the published tau and at the ends of its 95 percent profile-likelihood interval; one row is checked by simulation.
#    Writes output/new_experiment.csv and output/new_experiment_check.csv.
#  curve: the smallest mean each of the nine cells could have detected. Under the nested model at the published K, tau, and
#    the cell's intraclass share, power for mu in multiples of the design's own SD of the paper's estimator (taken from
#    output/meta_diagnosands.csv); 500 simulations. Writes output/meta_curve.csv.
#  grid: the four headline cells under the nested model, the number of papers K (half, published, double, four times) by the
#    respondents per experiment (0.5, 1, 2, 4 times, through se_scale), at the published mu and at a meaningful mu named in
#    advance on the cell's own scale (0.02, two points of the 0 to 1 scale, for an average effect; 0.04 for a difference
#    in conditional average effects); published tau; 500 simulations. Writes output/meta_variations.csv.
# `SARKAR_SMOKE=1` runs a few simulations and writes nothing. Two workers.

smoke <- identical(Sys.getenv("SARKAR_SMOKE"), "1")
stage <- Sys.getenv("SARKAR_STAGE", "all")
source("studies/sarkar_coppock_2026_study_meta/meta_design.R")
library(future)
plan(multisession, workers = 2)
set.seed(343)
output_dir <- "studies/sarkar_coppock_2026_study_meta/output"

check <- read_csv(file.path(output_dir, "real_data_check.csv"), show_col_types = FALSE) |> select(cell, k, papers, declared_mu, declared_tau)
facts <- read_csv(file.path(output_dir, "cell_facts.csv"), show_col_types = FALSE) |> select(cell, icc_used, icc_is_hypothesized)
cells <- left_join(check, facts, by = "cell") |> arrange(cell)
headline <- c("Religious message | Average effect", "Religious gloss | Average effect", "Religious endorsement | Average effect", "Religious message | Difference by religiosity")

# New experiment: numerical integration over the distribution of true effects ----
if (stage %in% c("all", "new_experiment")) {
  power_at <- function(theta, se) stats::pnorm(theta / se - qnorm(0.975)) + stats::pnorm(-theta / se - qnorm(0.975))
  tau_intervals <-
    cells |>
    pmap(\(cell, ...) {
      d <- cell_data[[cell]]
      fit <- metafor::rma(d$estimate, sei = d$std.error, method = "REML")
      ci <- tryCatch(confint(fit)$random["tau", c("ci.lb", "ci.ub")], error = \(e) c(NA_real_, NA_real_))
      tibble(cell = cell, tau_lower = ci[[1]], tau_upper = ci[[2]])
    }) |>
    list_rbind()
  new_experiment <-
    cells |>
    left_join(tau_intervals, by = "cell") |>
    mutate(se_quantiles = map(cell, \(c) tibble(se_quantile = c(0.25, 0.5, 0.75), se = quantile(cell_data[[c]]$std.error, c(0.25, 0.5, 0.75))))) |>
    unnest(se_quantiles) |>
    pivot_longer(c(declared_tau, tau_lower, tau_upper), names_to = "tau_which", values_to = "tau_value", names_prefix = "tau_|declared_") |>
    mutate(tau_which = c(tau = "published", lower = "lower end", upper = "upper end")[tau_which]) |>
    mutate(
      power_at_mu = power_at(declared_mu, se),
      power_averaged = pmap_dbl(list(declared_mu, tau_value, se), \(mu, tau, se) if (tau == 0) power_at(mu, se) else integrate(\(theta) power_at(theta, se) * dnorm(theta, mu, tau), mu - 8 * tau, mu + 8 * tau, rel.tol = 1e-10)$value),
      share_2.8_se = pmap_dbl(list(declared_mu, tau_value, se), \(mu, tau, se) if (tau == 0) as.numeric(abs(mu) >= 2.8 * se) else integrate(\(theta) as.numeric(abs(theta) >= 2.8 * se) * dnorm(theta, mu, tau), mu - 8 * tau, mu + 8 * tau, rel.tol = 1e-10, subdivisions = 1000)$value)) |>
    select(cell, mu = declared_mu, tau_which, tau = tau_value, se_quantile, se, power_at_mu, power_averaged, share_2.8_se)
  if (!smoke) write_csv(new_experiment, file.path(output_dir, "new_experiment.csv"))
  print(new_experiment |> filter(cell %in% headline, tau_which == "published"), n = Inf, width = Inf)
  # One row checked by simulation: the rm average effect cell, its median SE, the published tau
  row <- new_experiment |> filter(cell == "Religious message | Average effect", tau_which == "published", se_quantile == 0.5)
  draws <- if (smoke) 1e4 else 2e6
  theta <- rnorm(draws, row$mu, row$tau)
  estimate <- theta + rnorm(draws, 0, row$se)
  simulated <- tibble(cell = row$cell, se = row$se, power_at_mu_integrated = row$power_at_mu, power_at_mu_simulated = mean(abs(rnorm(draws, row$mu, row$se)) / row$se > qnorm(0.975)), power_averaged_integrated = row$power_averaged, power_averaged_simulated = mean(abs(estimate) / row$se > qnorm(0.975)), share_integrated = row$share_2.8_se, share_simulated = mean(abs(theta) >= 2.8 * row$se), draws = draws)
  if (!smoke) write_csv(simulated, file.path(output_dir, "new_experiment_check.csv"))
  print(simulated, width = Inf)
}

# Power curve: the smallest mean each cell could have detected ----
if (stage %in% c("all", "curve")) {
  diag_df <- if (smoke) NULL else read_csv(file.path(output_dir, "meta_diagnosands.csv"), show_col_types = FALSE)
  curve <-
    cells |>
    pmap(\(cell, k, papers, declared_mu, declared_tau, icc_used, ...) {
      own_sd <- if (smoke) 0.01 else diag_df |> filter(cell == !!cell, model == "nested", mu == declared_mu, tau == declared_tau, str_starts(estimator, "REML, CR2"), inquiry == "mu") |> pull(sd_estimate)
      multiples <- c(1, 2, 2.8, 3.5)
      sims <- if (smoke) 4 else 500
      diagnose_design(redesign(meta_design, cell = cell, mu = own_sd * multiples, tau = declared_tau, icc = icc_used), sims = sims, diagnosands = meta_diagnosands)$diagnosands_df |>
        filter(inquiry == "mu") |>
        mutate(design_sd = own_sd, multiple = mu / own_sd, sims = sims, icc_hypothesized = icc_used) |>
        select(cell, mu, tau, icc, design_sd, multiple, estimator, bias, sd_estimate, power, coverage, fail_share, sims)
    }) |>
    list_rbind()
  if (!smoke) write_csv(curve, file.path(output_dir, "meta_curve.csv"))
  print(curve |> filter(str_starts(estimator, "REML, CR2")), n = 40)
}

# Grid: papers by respondents per experiment, in the four headline cells ----
if (stage %in% c("all", "grid")) {
  grid <-
    cells |>
    filter(cell %in% headline) |>
    pmap(\(cell, k, papers, declared_mu, declared_tau, icc_used, ...) {
      meaningful <- if (str_detect(cell, "Difference")) 0.04 else 0.02
      sims <- if (smoke) 4 else 500
      n_multipliers <- c(0.5, 1, 2, 4)
      out <-
        diagnose_design(redesign(meta_design, cell = cell, mu = c(declared_mu, meaningful), tau = declared_tau, icc = icc_used, k = round(papers * c(0.5, 1, 2, 4)), se_scale = 1 / sqrt(n_multipliers)), sims = sims, diagnosands = meta_diagnosands)$diagnosands_df |>
        mutate(n_multiplier = round(1 / se_scale^2, 2), k_multiple = k / papers, published_papers = papers, estimates_per_paper = !!k / papers, published_mu = declared_mu, meaningful_mu = meaningful, sims = sims)
      if (!smoke) write_csv(out, file.path(output_dir, "cells", str_c("grid_", str_replace_all(cell, "[^A-Za-z0-9]+", "_"), ".csv")))
      print(str_glue("{format(Sys.time(), '%H:%M:%S')} {cell} grid done"))
      out
    }) |>
    list_rbind()
  if (!smoke) write_csv(grid, file.path(output_dir, "meta_variations.csv"))
  print(grid |> filter(str_starts(estimator, "Nested"), inquiry == "mu") |> select(cell, mu, k, n_multiplier, sd_estimate, power, coverage, fail_share), n = 40)
}

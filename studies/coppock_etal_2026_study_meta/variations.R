# Coppock et al. (2026): the redesign ----
# Run from the repository root. Two questions, both under the nested model.
# 1. How large a literature? In the four figure cells, power for mu, the SD of its estimate, and the error in tau, by
#    the number of papers K (half, as published, double, and four times where the nested fit allows: cells with at
#    most 40 papers) and the respondents per experiment (0.5, 1, 2, and 4 times, through `se_scale` = 1 / sqrt(multiplier)).
#    mu is the meaningful mean named in advance from the corpus's own scale (output/meaningful_mu.csv: the median
#    distance of the 26 pooled means from 0.5 is 0.025, so mu = 0.525), tau is the published value, and icc is the
#    nested model's estimate. 300 simulations a model (the nested fit with CR2 is the cost). CONJOINT_VARIATIONS = smoke
#    runs three simulations of two models and writes nothing.
# 2. What should one new experiment expect? For each of the 26 cells, at the corpus's 25th, 50th, and 75th percentile
#    SEs, by numerical integration over N(mu, tau): the power at the average effect, the power averaged over the
#    distribution of true effects, and the share of true effects at least 2.8 SEs from 0.5 (all tests two-sided at
#    0.05 against 0.5). Written to output/new_experiment.csv, with one row checked by simulation
#    (output/new_experiment_check.csv). Run at the published tau and at the ends of its interval.

source("studies/coppock_etal_2026_study_meta/meta_design.R")
output_dir <- "studies/coppock_etal_2026_study_meta/output"
check <- read_csv(file.path(output_dir, "real_data_check.csv"), show_col_types = FALSE)
smoke <- identical(Sys.getenv("CONJOINT_VARIATIONS"), "smoke")

# Question 2: one new experiment, by integration ----
test_power <- function(effect, se) pnorm(-qnorm(0.975) + (effect - 0.5) / se) + pnorm(-qnorm(0.975) - (effect - 0.5) / se)
avg_power <- function(mu, tau, se) {
  if (tau == 0) return(test_power(mu, se))
  integrate(\(theta) test_power(theta, se) * dnorm(theta, mu, tau), mu - 8 * tau, mu + 8 * tau, subdivisions = 1000, rel.tol = 1e-9)$value
}
share_2_8 <- function(mu, tau, se) {
  if (tau == 0) return(as.numeric(abs(mu - 0.5) >= 2.8 * se))
  pnorm(0.5 - 2.8 * se, mu, tau) + pnorm(0.5 + 2.8 * se, mu, tau, lower.tail = FALSE)
}
published <- read_csv(file.path(output_dir, "published_pooled.csv"), show_col_types = FALSE) |> select(cell, tau_conf.low, tau_conf.high)
new_experiment <-
  check |>
  select(cell, label, published_mu, published_tau, se_p25, se_p50, se_p75) |>
  left_join(published, by = "cell") |>
  pivot_longer(c(published_tau, tau_conf.low, tau_conf.high), names_to = "tau_which", values_to = "tau") |>
  mutate(tau_which = recode(tau_which, published_tau = "published", tau_conf.low = "low end", tau_conf.high = "high end")) |>
  pivot_longer(c(se_p25, se_p50, se_p75), names_to = "se_percentile", values_to = "se") |>
  mutate(se_percentile = recode(se_percentile, se_p25 = "25th", se_p50 = "50th", se_p75 = "75th")) |>
  rowwise() |>
  mutate(
    power_at_mean = test_power(published_mu, se),
    power_over_effects = avg_power(published_mu, tau, se),
    share_2_8_se = share_2_8(published_mu, tau, se)) |>
  ungroup()
write_csv(new_experiment, file.path(output_dir, "new_experiment.csv"))

# One row checked by simulation: the in-party cell is too easy, so check the young against middle-aged cell at the median SE ----
set.seed(343)
row <- new_experiment |> filter(cell == "young_vs_middle", tau_which == "published", se_percentile == "50th")
theta <- rnorm(2e6, row$published_mu, row$tau)
estimate <- rnorm(2e6, theta, row$se)
new_experiment_check <- tibble(
  cell = row$cell, se = row$se, tau = row$tau, sims = 2e6,
  power_at_mean_integral = row$power_at_mean, power_at_mean_simulated = mean(abs(rnorm(2e6, row$published_mu, row$se) - 0.5) / row$se > qnorm(0.975)),
  power_over_effects_integral = row$power_over_effects, power_over_effects_simulated = mean(abs(estimate - 0.5) / row$se > qnorm(0.975)),
  share_2_8_integral = row$share_2_8_se, share_2_8_simulated = mean(abs(theta - 0.5) >= 2.8 * row$se))
write_csv(new_experiment_check, file.path(output_dir, "new_experiment_check.csv"))
print(new_experiment_check, width = Inf)

# Question 1: the size of the literature, by simulation ----
if (identical(Sys.getenv("CONJOINT_VARIATIONS"), "grid") || smoke) {
  library(future)
  plan(multisession, workers = 2)
  options(future.globals.maxSize = 2 * 1024^3)
  set.seed(343)
  meaningful_mu <- read_csv(file.path(output_dir, "meaningful_mu.csv"), show_col_types = FALSE)$meaningful_mu
  diagnosands <- declare_diagnosands(
    mean_estimand = mean(estimand), mean_estimate = mean(estimate, na.rm = TRUE), bias = mean(estimate - estimand, na.rm = TRUE),
    sd_estimate = sd(estimate, na.rm = TRUE), rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)),
    power = mean(p.value <= 0.05, na.rm = TRUE), coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
    mean_se = mean(std.error, na.rm = TRUE), failed = mean(is.na(estimate)), bootstrap_sims = FALSE)
  n_multipliers <- c(0.5, 1, 2, 4)
  figure_cells <- c("inparty_vs_outparty", "young_vs_middle", "ba_vs_no_ba", "military_vs_prof")
  sims <- if (smoke) 3 else 300
  dir.create(file.path(output_dir, "cells"), showWarnings = FALSE)
  meta_variations <-
    check |>
    filter(cell %in% figure_cells) |>
    arrange(match(cell, figure_cells)) |>
    pmap(\(cell, k_papers, published_tau, icc_used, ...) {
      k_multiples <- if (k_papers <= 40) c(0.5, 1, 2, 4) else c(0.5, 1, 2)
      grid <- expand_grid(k_multiple = k_multiples, n_multiplier = n_multipliers) |> mutate(k = round(k_multiple * k_papers), se_scale = 1 / sqrt(n_multiplier))
      if (smoke) grid <- grid |> filter(k_multiple == 1, n_multiplier %in% c(1, 2))
      out <-
        grid |>
        pmap(\(k, se_scale, ...) {
          design <- redesign(meta_design, cell = cell, mu = meaningful_mu, tau = published_tau, icc = icc_used, k = k, se_scale = se_scale)
          diagnose_design(design, sims = sims, diagnosands = diagnosands)$diagnosands_df |>
            mutate(k_papers = k, se_scale = se_scale)
        }) |>
        list_rbind() |>
        left_join(grid |> select(k, se_scale, k_multiple, n_multiplier), by = c("k_papers" = "k", "se_scale"))
      out <- out |> mutate(cell = cell, published_tau = published_tau, icc = icc_used, sims = sims)
      print(str_glue("{format(Sys.time(), '%H:%M:%S')} {cell} done"))
      if (!smoke) write_csv(out, file.path(output_dir, "cells", str_c("variations_", cell, ".csv")))
      out
    }) |>
    list_rbind()
  if (!smoke) write_csv(meta_variations, file.path(output_dir, "meta_variations.csv"))
  print(meta_variations |> filter(inquiry == "mu") |> select(cell, k_papers, n_multiplier, estimator, power, sd_estimate, failed), n = Inf)
}

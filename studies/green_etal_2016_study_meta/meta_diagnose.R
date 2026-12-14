# Green et al. (2016), the meta-analysis: diagnosis ----
# Run from the repository root. Each cell (direct, spillover) crosses mu (0, and the published fixed-effects mean) with
# tau (0, 0.5, 1, and 2 points of vote share). The published tau is 0 for the direct effect and 0.52 points (DL) for the
# spillover, so the grid has no model with the published tau in the direct cell and tau = 0.5 points is the published
# one in the spillover cell, to within 0.02 points; twice it is 1 point. The models run 2,000 simulations each (K = 4, so a
# simulation is milliseconds). The variations hold mu at the published value and vary the number of experiments K (4,
# 8, 16, and 32, resampling experiments with their SEs) and the respondents per experiment (through the SEs, an n multiplier
# of 1, 2, 4, and 8), at tau = 0 and 1 point; 500 simulations. Writes output/meta_diagnosands.csv and output/meta_variations.csv.
# `smoke <- TRUE` runs a few simulations and writes nothing. Every output carries a `sims` column.

smoke <- identical(Sys.getenv("GREEN_META_SMOKE"), "1")
source("studies/green_etal_2016_study_meta/meta_design.R")

library(future)
plan(multisession, workers = 2)
set.seed(343)
output_dir <- "studies/green_etal_2016_study_meta/output"

# Models ----
sims <- if (smoke) 4 else 2000
tau_grid <- c(0, 0.005, 0.01, 0.02)
meta_diagnosands <-
  parameters |>
  pmap(\(cell, mu_fe, tau_dl, ...) {
    designs <- redesign(meta_design, cell = cell, mu = c(0, mu_fe), tau = tau_grid)
    diagnose_design(designs, sims = sims)$diagnosands_df |>
      mutate(published_mu = mu_fe, published_tau = tau_dl, sims = sims)
  }) |>
  list_rbind() |>
  select(cell, mu, tau, published_mu, published_tau, estimator, inquiry, mean_estimand, mean_estimate, bias, sd_estimate, rmse, power, coverage, sims)
print(meta_diagnosands, n = Inf, width = Inf)
if (smoke) quit(save = "no")
write_csv(meta_diagnosands, file.path(output_dir, "meta_diagnosands.csv"))

# Variations: the number of experiments and the respondents per experiment ----
n_multipliers <- c(1, 2, 4, 8)
k_grid <- c(4, 8, 16, 32)
vsims <- 500
meta_variations <-
  parameters |>
  pmap(\(cell, mu_fe, tau_dl, ...) {
    designs <- redesign(meta_design, cell = cell, mu = mu_fe, tau = c(0, 0.01), k = k_grid, se_scale = 1 / sqrt(n_multipliers))
    diagnose_design(designs, sims = vsims)$diagnosands_df |>
      mutate(n_multiplier = round(1 / se_scale^2, 2), published_mu = mu_fe, sims = vsims)
  }) |>
  list_rbind() |>
  select(cell, mu, tau, published_mu, k, n_multiplier, estimator, inquiry, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(meta_variations, file.path(output_dir, "meta_variations.csv"))
print(meta_variations, n = 20, width = Inf)

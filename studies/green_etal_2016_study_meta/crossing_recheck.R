# Green et al. (2016), the meta-analysis: recheck of the number-of-experiments crossing at 4,000 simulations ----
# Run from the repository root. The page says the fixed-effects estimator first has power above 0.8 at K = 8
# experiments at the published sizes (direct 0.810 and spillover 0.928 at tau = 0; 0.812 and 0.820 at tau = 1 point;
# 500 simulations). This reruns the cells K = 4 and 8, n multiplier 1, tau 0 and 1 point, both cells, with
# meta_design.R as in meta_diagnose.R (the same redesign call, mu at the published value), at 4,000 simulations.
# Writes output/crossing_recheck.csv with the old and new power.

source("studies/green_etal_2016_study_meta/meta_design.R")
library(future)
plan(multisession, workers = 2)
set.seed(343)
output_dir <- "studies/green_etal_2016_study_meta/output"
sims <- as.numeric(Sys.getenv("GREEN_META_SIMS", "4000"))

new <-
  parameters |>
  pmap(\(cell, mu_fe, tau_dl, ...) {
    designs <- redesign(meta_design, cell = cell, mu = mu_fe, tau = c(0, 0.01), k = c(4, 8), se_scale = 1)
    diagnose_design(designs, sims = sims)$diagnosands_df |>
      mutate(n_multiplier = 1, published_mu = mu_fe, sims_new = sims)
  }) |>
  list_rbind() |>
  filter(inquiry == "mu") |>
  transmute(cell, mu, tau, k, n_multiplier, estimator, power_new = power, coverage_new = coverage, sims_new, se_new = sqrt(power * (1 - power) / sims_new))
old <-
  read_csv(file.path(output_dir, "meta_variations.csv"), show_col_types = FALSE) |>
  filter(inquiry == "mu", n_multiplier == 1) |>
  select(cell, mu, tau, k, n_multiplier, estimator, power_old = power, coverage_old = coverage, sims_old = sims)
result <- left_join(new, old, by = c("cell", "mu", "tau", "k", "n_multiplier", "estimator"))
print(result, n = Inf, width = Inf)
if (sims >= 1000) write_csv(result, file.path(output_dir, "crossing_recheck.csv"))

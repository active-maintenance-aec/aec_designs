# Coppock, Hill, and Vavreck (2020), Study 1: diagnosis of the meta-analysis design ----
# Run from the repository root after shared_control_cov.R. The models cross mu (0, the published 0.049) with tau (0, the published 0.068,
# and twice it); tau = 0 is homogeneity, under which the Q test's rejection rate is its size. The variations hold
# mu at 0.049 and tau at 0 and 0.068 and vary the number of experiments K (15 to 240) and the respondents per
# experiment (half to four times the weekly samples, through the SEs). Writes output/meta_diagnosands.csv and
# output/meta_variations.csv.

source("studies/coppock_hill_vavreck_2020_study_1/meta_design.R")

library(future)
plan(multisession, workers = 4)
set.seed(343)

# Models ----
meta_models <- redesign(meta_design, mu = c(0, 0.049), tau = c(0, 0.068, 0.136))
meta_diagnosis <- diagnose_design(meta_models, sims = 2000)
meta_diagnosands <-
  meta_diagnosis$diagnosands_df |>
  mutate(sims = 2000) |>
  select(mu, tau, estimator, inquiry, mean_estimand, mean_estimate, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(meta_diagnosands, "studies/coppock_hill_vavreck_2020_study_1/output/meta_diagnosands.csv")
print(meta_diagnosands, n = Inf)

# Variations: K and respondents per experiment ----
n_multipliers <- c(0.5, 1, 2, 4)
meta_variation_designs <- redesign(meta_design, mu = 0.049, tau = c(0, 0.068), k_experiments = c(15, 30, 59, 120, 240), se_scale = 1 / sqrt(n_multipliers))
meta_variations <-
  diagnose_design(meta_variation_designs, sims = 1000)$diagnosands_df |>
  mutate(n_multiplier = round(1 / se_scale^2, 2), sims = 1000) |>
  select(mu, tau, k_experiments, n_multiplier, estimator, inquiry, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(meta_variations, "studies/coppock_hill_vavreck_2020_study_1/output/meta_variations.csv")

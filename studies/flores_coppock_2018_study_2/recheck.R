# Flores and Coppock (2018), Experiment 2: coverage recheck at 2,000 simulations ----
# Four cells of diagnose.R's 500-simulation run fall below 0.93 coverage (0.916 to 0.928). Stage 4 reruns a
# cell below nominal at 2,000 simulations before reporting it. Writes output/coverage_recheck.csv.

source("studies/flores_coppock_2018_study_2/data.R")

library(future)
plan(multisession, workers = 2)
library(rlang)

source("studies/flores_coppock_2018_study_2/schedules.R")
source("studies/flores_coppock_2018_study_2/design.R")

recheck_models <- c("Sharp null", "Ex ante, effect = 0.15, slope = 0.05", "Ex ante, effect = 0.15, slope = 0.1")
schedules <- schedules[recheck_models]
recheck <-
  diagnose_design(redesign(design, model = recheck_models), sims = 2000, bootstrap_sims = FALSE)$diagnosands_df |>
  as_tibble() |>
  select(model, inquiry, estimator, mean_estimand, bias, sd_estimate, power, coverage, sims = n_sims)
write_csv(recheck, file.path(output_dir, "coverage_recheck.csv"))
print(recheck, n = Inf, width = Inf)

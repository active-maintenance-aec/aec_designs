# Graham and Coppock (2021), Study 1: coverage recheck at 2,000 simulations ----
# diagnose.R ran 500 simulations per model. The lowest coverage among the 1,408 rows is 0.918 (Lin, ate_charters_democrat,
# Forest rho = 1), with 0.919 (ate_blocked_republican, Ex ante 0.25) next; Monte Carlo SE of a coverage near 0.95 is 0.010
# at 500 simulations and 0.005 at 2,000. Reruns those two models at 2,000 and writes output/coverage_recheck.csv.
# Run from the repository root.

source("studies/graham_coppock_2021_study_1/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/graham_coppock_2021_study_1/schedules.R")

recheck_models <- c("Forest, rho = 1", "Ex ante, effect = 0.25, slope = 0")
set.seed(343)
recheck <-
  diagnose_each("studies/graham_coppock_2021_study_1/design.R", schedules[recheck_models], sims = 2000)$diagnosands_df |>
  as_tibble() |>
  filter(str_detect(estimator, "Lin$")) |>
  select(model, inquiry, estimator, mean_estimand, bias, sd_estimate, power, coverage, sims = n_sims)
write_csv(recheck, file.path(output_dir, "coverage_recheck.csv"))
print(recheck |> arrange(coverage), n = 12, width = Inf)

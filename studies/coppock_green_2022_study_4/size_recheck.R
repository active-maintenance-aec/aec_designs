# Coppock and Green (2022), Study 4: size gate at 2,000 simulations ----
# diagnose.R ran 500 simulations per model (CG22_SIMS default; the column is `n_sims`). Stage 4 gate: the rejection rate
# under the sharp null (all effects zero) is near 0.05. Writes output/size_recheck.csv. Run from the repository root.

source("studies/coppock_green_2022_study_4/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_green_2022_study_4/schedules.R")
source("studies/coppock_green_2022_study_4/design.R")

set.seed(343)
size_recheck <-
  diagnose_design(redesign(design, model = "Sharp null"), sims = 2000, bootstrap_sims = FALSE)$diagnosands_df |>
  as_tibble() |>
  select(model, inquiry, estimator, mean_estimand, bias, sd_estimate, power, coverage, sims = n_sims)
write_csv(size_recheck, file.path(output_dir, "size_recheck.csv"))
print(size_recheck, n = Inf, width = Inf)

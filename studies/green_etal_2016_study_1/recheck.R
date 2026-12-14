# Green et al. (2016), Experiment 1: the 2,000-simulation recheck ----
# A cell below nominal coverage in 500 simulations is rerun with 2,000 before it is reported as a
# failure (guide outline, Stage 4). Reruns the sharp null, the constant-effect model, and the
# rho = 0 copula, the models under which size and coverage are judged, and writes
# output/size_recheck.csv.

source("studies/green_etal_2016_study_1/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/green_etal_2016_study_1/schedules.R")

recheck_models <- c("Sharp null", "Constant, observed DIM", "Copula OLS, rho = 0")
sims <- 2000
parts <- diagnose_each("studies/green_etal_2016_study_1/design.R", schedules[recheck_models], sims)
size_recheck <-
  as_tibble(parts$diagnosands_df) |>
  select(design = model, inquiry, estimator, n_sims, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(size_recheck, file.path(output_dir, "size_recheck.csv"))
print(size_recheck, n = Inf, width = Inf)

# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment E-2: coverage recheck ----
# The lowest coverage in the 500-simulation diagnosis is the weighted Lin estimate of the Trump-and-Fauci effect under the
# ex ante model with effect 0.1 (0.906). A cell below nominal coverage in 500 simulations is rerun with 2,000 before it is
# reported as a failure. Run from the repository root after diagnose.R; writes output/coverage_recheck.csv.

source("studies/baxter-king_etal_2025_study_e2/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/baxter-king_etal_2025_study_e2/schedules.R")
source("studies/baxter-king_etal_2025_study_e2/design.R")

recheck_model <- "Ex ante, effect = 0.1, slope = 0"
recheck_label <- "Lin, trumpfauci"
steps <- unclass(design)
k <- which(map_lgl(steps, \(step) identical(attr(step, "step_type"), "estimator") && identical(attr(step, "label"), recheck_label)))
stopifnot(length(k) == 1)
one_estimator <- declare_model(data = schedules[[recheck_model]]) + steps[[2]] + steps[[3]] + steps[[4]] + steps[[k]]
sims <- 2000
recheck <-
  diagnose_design(one_estimator, sims = sims, bootstrap_sims = FALSE)$diagnosands_df |>
  as_tibble() |>
  filter(!is.na(coverage)) |>
  mutate(model = recheck_model, sims = sims) |>
  select(model, inquiry, estimator, mean_estimand, bias, sd_estimate, power, coverage, sims)
write_csv(recheck, file.path(output_dir, "coverage_recheck.csv"))
print(recheck, width = Inf)

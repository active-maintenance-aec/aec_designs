# Baxter-King et al. (2025), Experiment G-2: coverage recheck ----
# Reruns the effect-zero ex ante model and the sharp null at 2,000 simulations (a cell below
# nominal coverage in 500 is rerun before it is reported) and writes output/coverage_recheck.csv.
source("studies/baxter-king_etal_2025_study_g2/data.R")
library(future)
plan(multisession, workers = 3)
options(future.globals.maxSize = 2 * 1024^3)
source("studies/baxter-king_etal_2025_study_g2/schedules.R")
source("studies/baxter-king_etal_2025_study_g2/design.R")
keep <- c("Sharp null", "Ex ante, effect = 0, slope = 0")
diagnosis <- diagnose_each("studies/baxter-king_etal_2025_study_g2/design.R", schedules[keep], 2000)
recheck <-
  as_tibble(diagnosis$diagnosands_df) |>
  mutate(estimator = str_c(inquiry, " ", str_remove(estimator, ",.*")), sims = 2000) |>
  select(model, inquiry, estimator, mean_estimand, bias, sd_estimate, power, coverage, sims)
write_csv(recheck, file.path(output_dir, "coverage_recheck.csv"))
print(recheck, n = Inf)

# Green et al. (2016), Experiment 4: does the spatial structure of the outcomes explain the size failure? ----
# Under the sharp null with the observed outcomes, the HC2 tests of every estimator reject a true null
# about 19 percent of the time. The conditions are functions of the graph: the control districts are
# those with no treated neighbour, so they are clustered in space, and the observed outcomes are
# spatially correlated. This script keeps the sharp null and the assignment but shuffles the observed
# vote shares across districts, once per model (five shuffles), which removes the spatial and covariate
# structure of the outcomes and leaves everything else as run. If the rejection rate returns to about
# 0.05, the failure comes from the outcomes' dependence across neighbouring districts, not from the
# weights or the restricted randomization. Writes output/spatial_check.csv.

source("studies/green_etal_2016_study_4/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/green_etal_2016_study_4/schedules.R")

set.seed(343)
shuffled <- map(set_names(1:5, str_c("Sharp null, shuffled outcomes ", 1:5)), \(k) {
  s <- schedules[["Sharp null"]]
  s$share_arm_Control <- s$share_arm_Treated <- s$share_arm_Adjacent <- sample(s$share_arm_Control)
  s
})

sims <- as.numeric(Sys.getenv("GREEN4_SIMS", "500"))
parts <- diagnose_each("studies/green_etal_2016_study_4/design.R", shuffled, sims)
spatial_check <-
  as_tibble(parts$diagnosands_df) |>
  select(design = model, inquiry, estimator, n_sims, bias, sd_estimate, power, coverage) |>
  mutate(sims = sims)
write_csv(spatial_check, file.path(output_dir, "spatial_check.csv"))
print(spatial_check, n = Inf, width = Inf)

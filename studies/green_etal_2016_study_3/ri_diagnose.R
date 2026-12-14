# Green et al. (2016), Experiment 3: diagnosis of the paper's randomization inference test ----
# Run from the repository root. The test re-fits two weighted regressions at each of the 10,000
# columns (about 1 s a test), so it is diagnosed apart from the estimators, with fewer simulations and
# a subset of the models. Its inquiry is the mean absolute unit effect, direct plus spillover,
# which is zero exactly when the sharp null of no effect on any precinct holds, so the rejection
# rate is size at zero and power elsewhere. Writes output/ri_diagnosands.csv and output/ri_real_data_check.csv.

source("studies/green_etal_2016_study_3/data.R")
source("studies/green_etal_2016_study_3/ri_test.R")

library(future)
plan(multisession, workers = 2)

source("studies/green_etal_2016_study_3/schedules.R")

# Real data: the observed F and the p-value over all 10,000 columns against the maintained reproduction ----
ri_real <- ri_f_test(dat, z_matrix, adjacency, seq_len(ncol(z_matrix)))
published_p <-
  read_csv("~/git_projects/active_maintenance/green_etal_2016/maintained/output/ri_all_experiments.csv", show_col_types = FALSE) |>
  filter(experiment == "Experiment 3", outcome == "share") |>
  pull(p_value)
ri_real_data_check <- tibble(f_observed = ri_real[["f_observed"]], declared_p = ri_real[["p_value"]], published_p = published_p, reproduces = abs(declared_p - published_p) < 1e-12)
write_csv(ri_real_data_check, file.path(output_dir, "ri_real_data_check.csv"))
print(ri_real_data_check)
stopifnot(ri_real_data_check$reproduces)

# The design: the main design's data and measurement steps, plus the test ----
ri_diagnose_design <- "studies/green_etal_2016_study_3/ri_design.R"
sims <- as.numeric(Sys.getenv("GREEN3_RI_SIMS", "300"))
ri_models <- c("Sharp null", "Constant, observed DIM", "Ex ante, effect = 0.5, slope = 0", "Ex ante, effect = 1, slope = 0")
ri <- diagnose_each(ri_diagnose_design, schedules[ri_models], sims)
ri_diagnosands <-
  as_tibble(ri$diagnosands_df) |>
  filter(estimator == "RI F test") |>
  select(design = model, inquiry, estimator, n_sims, mean_estimand, power) |>
  mutate(sims = sims)
write_csv(ri_diagnosands, file.path(output_dir, "ri_diagnosands.csv"))
print(ri_diagnosands, n = Inf, width = Inf)

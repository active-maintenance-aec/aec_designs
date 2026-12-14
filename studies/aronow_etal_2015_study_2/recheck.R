# Aronow et al. (2015), Study 2: coverage recheck at 2,000 simulations ----
# Run from the repository root after diagnose.R. In the 500-simulation diagnosis, three Lin cells
# sat below 0.93 (0.922 under the constant-effect model for Spanish-speaking, 0.928 for public
# transportation under the ex ante model with withholding 0.05, and 0.928 for CNN under the
# rho = 1 forest). With 500 simulations the standard error of a coverage is about 0.01, so each
# model is rerun at 2,000 before any cell is reported as a failure. Writes output/coverage_recheck.csv.

source("studies/aronow_etal_2015_study_2/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/aronow_etal_2015_study_2/schedules.R")
source("studies/aronow_etal_2015_study_2/design.R")

recheck_models <- c("Constant, observed DIM", "Ex ante, withholding = 0.05", "Forest, rho = 1")
designs <- redesign(design, model = recheck_models)
diagnosis <- diagnose_design(designs, sims = 2000, bootstrap_sims = FALSE)
coverage_recheck <-
  as_tibble(diagnosis$diagnosands_df) |>
  filter(str_detect(estimator, "(DIM|Lin)$")) |>
  select(design = model, inquiry, estimator, n_sims, bias, sd_estimate, power, coverage)
write_csv(coverage_recheck, file.path(output_dir, "coverage_recheck.csv"))
print(coverage_recheck, n = Inf)

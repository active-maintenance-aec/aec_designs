# Offer-Westort, Coppock, and Green (2021), Study 2: coverage recheck ----
# Run from the repository root after diagnose.R. Five cells fell below 0.93 coverage in 500
# simulations (all Democrats' IPW arm effects, under the copula at rho = 1 and the lottery-only ex
# ante model at 0.1). Each of the two models is rerun with 2,000 simulations and the two coverages are
# written side by side to output/coverage_recheck.csv. Cells go to output/recheck_cells/.
source("studies/offer-westort_coppock_green_2021_study_2/data.R")
library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)
source("studies/offer-westort_coppock_green_2021_study_2/schedules.R")
design_file <- "studies/offer-westort_coppock_green_2021_study_2/design.R"
rechecked <- c("Copula OLS, rho = 1", "Ex ante, lottery arm, effect = 0.1, slope = 0")
long <- diagnose_each(design_file, schedules[rechecked], 2000, file.path(output_dir, "recheck_dir"))
first <- read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE)
coverage_recheck <-
  as_tibble(long$diagnosands_df) |>
  mutate(design = model) |>
  select(design, inquiry, estimator, sims_2000 = n_sims, coverage_2000 = coverage, bias_2000 = bias) |>
  left_join(select(first, design, inquiry, estimator, sims_500 = n_sims, coverage_500 = coverage, bias_500 = bias), by = c("design", "inquiry", "estimator"))
write_csv(coverage_recheck, file.path(output_dir, "coverage_recheck.csv"))
print(filter(coverage_recheck, coverage_500 < 0.93 | coverage_2000 < 0.93), n = Inf, width = Inf)

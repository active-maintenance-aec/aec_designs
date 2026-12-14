# Coppock (2017), Study 1: variations for a future design ----
# Run from the repository root. Holds the ex ante models fixed and varies the sample size and
# whether assignment is blocked on the direct answer. The realized sample is a finite
# population, so every variation (the original N included) resamples respondents from the
# completed schedule with replacement; standard errors are therefore a little larger than in
# the diagnosis of the design as run. Writes output/variations.csv.

source("studies/coppock_2017a_study_1/data.R")

library(future)
plan(multisession, workers = 8)

source("studies/coppock_2017a_study_1/schedules.R")

# Models: no shy supporters, and shy shares of 5 and 10 points ----
variation_models <-
  models |>
  filter(family == "Ex ante", slope == 0, shy %in% c(0, 0.05, 0.1)) |>
  select(design, shy)
schedules <- schedules[variation_models$design]

# The design, with sample size and blocking as parameters ----
model <- variation_models$design[1]
n <- 5290
blocked <- FALSE

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(direct_minus_list = weighted.mean(direct_Y, WEIGHTS) - weighted.mean(list_Y_Z_treatment - list_Y_Z_control, WEIGHTS)) +
  declare_assignment(Z = if (blocked) {
    block_ra(blocks = direct_Y, conditions = c("control", "treatment"))
  } else {
    complete_ra(N, conditions = c("control", "treatment"))
  }) +
  declare_measurement(list_Y = reveal_outcomes(list_Y ~ Z)) +
  declare_estimator(handler = label_estimator(direct_minus_list), covariates = covariates, adjust = FALSE,
    inquiry = "direct_minus_list", label = "Difference") +
  declare_estimator(handler = label_estimator(direct_minus_list), covariates = covariates, adjust = TRUE,
    inquiry = "direct_minus_list", label = "Adjusted difference")

# Diagnosis ----
designs <- redesign(variation, model = variation_models$design, n = c(5290, 10000, 20000, 40000), blocked = c(FALSE, TRUE))
diagnosis <- diagnose_design(designs, sims = 500, bootstrap_sims = FALSE)

variations <-
  as_tibble(diagnosis$diagnosands_df) |>
  left_join(variation_models, by = c("model" = "design")) |>
  select(shy, n, blocked, estimator, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

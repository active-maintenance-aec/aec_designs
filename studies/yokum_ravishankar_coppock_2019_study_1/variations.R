# Yokum, Ravishankar and Coppock (2019), Study 1: variations for a future design ----
# Run from the repository root. Holds four ex ante models fixed (proportional effects of 0,
# -10, -20, and -30 percent) and the rho = 0 copula, and varies the number of officers, as a
# multi-department trial would. Both estimators rely only on random assignment, so the ex post
# model checks the standard errors rather than an estimator's assumption. Blocking is not
# varied: in the diagnosis, adjusting for the pre-period rates cut the SD of the estimates by
# at most 18 percent (disorderly conduct; under 5 for the other two), so blocking on them would
# buy no more. The realized officers are a
# finite population, so every variation (the original N included) resamples officers from the
# completed schedule with replacement and assigns half to cameras by complete random
# assignment; the as-run pair blocks and IPW weights do not survive resampling. Writes
# output/variations.csv.

source("studies/yokum_ravishankar_coppock_2019_study_1/data.R")

library(future)
plan(multisession, workers = 8)

source("studies/yokum_ravishankar_coppock_2019_study_1/schedules.R")
print(check_schedules(schedules, output_dir, "_Z_(control|treatment)$"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0, multiplicative", "Ex ante, effect = -0.1, slope = 0, multiplicative",
  "Ex ante, effect = -0.2, slope = 0, multiplicative", "Ex ante, effect = -0.3, slope = 0, multiplicative", "Copula OLS, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, ends_with("_pre"), matches("_Z_(control|treatment)$")))

# The design, with the number of officers as a parameter ----
model <- variation_models[1]
n <- 1922

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ATE_use_of_force = mean(use_of_force_Z_treatment - use_of_force_Z_control),
    ATE_complaints = mean(complaints_Z_treatment - complaints_Z_control),
    ATE_disorderly_conduct = mean(disorderly_conduct_Z_treatment - disorderly_conduct_Z_control)
  ) +
  declare_assignment(Z = complete_ra(N, conditions = c("control", "treatment"))) +
  declare_measurement(
    use_of_force = reveal_outcomes(use_of_force ~ Z),
    complaints = reveal_outcomes(complaints ~ Z),
    disorderly_conduct = reveal_outcomes(disorderly_conduct ~ Z)
  ) +
  declare_estimator(use_of_force ~ Z, inquiry = "ATE_use_of_force", label = "DIM use_of_force") +
  declare_estimator(use_of_force ~ Z + use_of_force_pre, inquiry = "ATE_use_of_force", label = "OLS pre use_of_force") +
  declare_estimator(complaints ~ Z, inquiry = "ATE_complaints", label = "DIM complaints") +
  declare_estimator(complaints ~ Z + complaints_pre, inquiry = "ATE_complaints", label = "OLS pre complaints") +
  declare_estimator(disorderly_conduct ~ Z, inquiry = "ATE_disorderly_conduct", label = "DIM disorderly_conduct") +
  declare_estimator(disorderly_conduct ~ Z + disorderly_conduct_pre, inquiry = "ATE_disorderly_conduct", label = "OLS pre disorderly_conduct")

# Diagnosis ----
designs <- redesign(variation, model = variation_models, n = c(1922, 4000, 8000, 16000))
diagnosis <- diagnose_design(designs, sims = 500, bootstrap_sims = FALSE)

variations <-
  as_tibble(diagnosis$diagnosands_df) |>
  mutate(method = str_remove(estimator, " \\w+$")) |>
  select(model, n, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

# Peyton, Huber, and Coppock (2022), Study 4: variations for a future design ----
# Run from the repository root. Holds four models fixed: ex ante wording effects of 0 and 0.1 on
# the raw [-1, 1] scale (added to the welfare-wording outcome, so no assistance-to-the-poor
# answer enters), which trace out power at a small effect and size at none, and the copula OLS
# model at rho = 0 and 1 (an ordered logit in each wording), under which both wordings keep their three values and the effect
# varies across respondents. The observed effect is 0.32 on the raw scale, 24 standard errors
# from zero, so the realized effect is not a power question and the page plots the standard
# deviation of the estimates. Both estimators (the difference in means blocked on week and Lin's
# adjustment, both on the Glass's delta scale set in measurement) rely only on random assignment, so the copula
# models serve to check standard errors and coverage rather than an estimator's assumption.
# The only parameter varied is the number of respondents (the realized 12,230 included): the
# realized respondents are a finite population, so every variation resamples respondents from
# the completed schedule with replacement. The resampling keeps the ten weeks in their realized
# proportions, so the number of waves and the variation between waves cannot be varied here, and
# neither can the share assigned (the as-run coin flip at 0.5 is the baseline). The as-run
# assignment is defined for any N, so the baseline variation is the design as run.
# Writes output/variations.csv.

source("studies/peyton_huber_coppock_2022_study_4/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/peyton_huber_coppock_2022_study_4/schedules.R")
print(check_schedules(schedules, output_dir, "^Y_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.1, slope = 0", "Copula OLS, rho = 0", "Copula OLS, rho = 1")
schedules <- map(schedules[variation_models], \(s) select(s, week, all_of(covariates), matches("^Y_Z_")))

# The design, with the number of respondents as the argument ----
# design.R supplies the Lin covariate formula; its `design`
# object is replaced below.
source("studies/peyton_huber_coppock_2022_study_4/design.R")
model <- variation_models[1]
n <- 12230

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    wording_effect = mean((Y_Z_poor - Y_Z_welfare) / ave(Y_Z_welfare, week, FUN = \(x) sd(x, na.rm = TRUE)), na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob = 0.5, conditions = c("welfare", "poor"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(Y_glass = Y / ave(ifelse(Z == "welfare", Y, NA), week, FUN = \(x) sd(x, na.rm = TRUE))) +
  declare_estimator(Y_glass ~ Z, .method = difference_in_means, blocks = week, inquiry = "wording_effect", term = "Zpoor", label = "wording_effect DIM") +
  declare_estimator(Y_glass ~ Z, .method = lm_lin, covariates = lin_covariates, inquiry = "wording_effect", term = "Zpoor", label = "wording_effect Lin")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("PHC4_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(1500, 3000, 6000, 12230, 24000))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  as_tibble(diagnose_design(by_n, sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  mutate(method = if_else(str_detect(estimator, "Lin"), "Lin", "DIM")) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

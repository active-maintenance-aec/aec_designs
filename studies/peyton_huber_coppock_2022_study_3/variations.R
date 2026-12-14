# Peyton, Huber, and Coppock (2022), Study 3: variations for a future design ----
# Run from the repository root. Holds four models fixed: ex ante framing effects of 0 and 0.05 on
# the raw 0 to 1 scale (added to the gain-frame answer, so no loss-frame answer enters), which trace
# out size at no effect and power at a third of the effect found (0.147 raw, 0.299 in Glass's delta
# units), and the copula OLS model at rho = 0 and 1 (a logit in each frame), under which both frames
# keep their values 0 and 1 and the effect varies across respondents. The observed effect is 7.9
# standard errors from zero, so power at the realized effect is a size question only at small N and
# the page plots both power at the ex ante effect and the standard deviation of the estimates. The
# three estimators (the difference in means blocked on week, the paper's inverse-variance pooling of
# weekly differences, and Lin's adjustment, all on the Glass's delta scale set in measurement) rely
# only on random assignment, so the copula models serve to check standard errors and coverage
# rather than an estimator's assumption. The only parameter varied is the number of respondents (the
# realized 3,413 included): the realized respondents are a finite population, so every variation
# resamples respondents from the completed schedule with replacement. The resampling keeps the five
# weeks in their realized proportions, so the number of waves and the variation between waves cannot
# be varied here, and neither can the share assigned (the as-run coin flip at 0.5 is the baseline).
# The as-run assignment is defined for any N, so the baseline variation is the design as run.
# Writes output/variations.csv.

source("studies/peyton_huber_coppock_2022_study_3/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/peyton_huber_coppock_2022_study_3/schedules.R")
print(check_schedules(schedules, output_dir, "^Y_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.05, slope = 0", "Copula OLS, rho = 0", "Copula OLS, rho = 1")
schedules <- map(schedules[variation_models], \(s) select(s, week, all_of(covariates), matches("^Y_Z_")))

# The design, with the number of respondents as the argument ----
# design.R supplies the Lin covariate formula and the pooling function; its `design` object is
# replaced below.
source("studies/peyton_huber_coppock_2022_study_3/design.R")
model <- variation_models[1]
n <- 3413

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    framing_effect = mean((Y_Z_loss - Y_Z_gain) / ave(Y_Z_gain, week, FUN = \(x) sd(x, na.rm = TRUE)), na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob = 0.5, conditions = c("gain", "loss"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(Y_glass = Y / ave(ifelse(Z == "gain", Y, NA), week, FUN = \(x) sd(x, na.rm = TRUE))) +
  declare_estimator(Y_glass ~ Z, .method = difference_in_means, blocks = week, inquiry = "framing_effect", term = "Zloss", label = "framing_effect DIM") +
  declare_estimator(handler = label_estimator(pooled_by_weeks), inquiry = "framing_effect", label = "framing_effect Pooled by weeks") +
  declare_estimator(Y_glass ~ Z, .method = lm_lin, covariates = lin_covariates, inquiry = "framing_effect", term = "Zloss", label = "framing_effect Lin")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("PHC3_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(1000, 2000, 3413, 5000, 7500, 12000, 24000))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  as_tibble(diagnose_design(by_n, sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  mutate(method = case_when(str_detect(estimator, "Lin") ~ "Lin", str_detect(estimator, "Pooled") ~ "Pooled by weeks", .default = "DIM")) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage) |>
  mutate(sims = sims)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

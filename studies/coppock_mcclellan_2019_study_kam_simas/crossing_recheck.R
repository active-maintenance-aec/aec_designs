# Coppock and McClellan (2019), the Kam and Simas experiment: recheck of the interaction crossing at 4,000 simulations ----
# Run from the repository root. The page says the interaction estimators under Copula OLS at rho = 0 have power
# 0.20 at 1,629 and 0.81 (published, 0.814 at 500 simulations; adjusted 0.83) at 12,000. This reruns that one cell
# with the study's own declaration (variations.R, copied through the design block) at CM19_SIMS simulations
# (default 4,000) and writes output/crossing_recheck.csv beside the 500-simulation power. The seed is schedules.R's 343.

source("studies/coppock_mcclellan_2019_study_kam_simas/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/coppock_mcclellan_2019_study_kam_simas/schedules.R")
# Gate: the rebuilt schedules equal the saved ones before models.csv is joined below.
print(check_schedules(schedules, output_dir, "^Y_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.05, slope = 0", "Ex ante, effect = 0.1, slope = 0",
  "Ex ante, effect = 0.35, interaction = -0.1", "Ex ante, effect = 0.35, interaction = -0.2", "Ex ante, effect = 0.35, interaction = -0.4",
  "Copula OLS, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, all_of(covariates), matches("^Y_Z_")))
rm(cell_sets)

# The design, with the number of respondents and the mortality-frame share as parameters ----
model <- variation_models[1]
n <- 1629
share <- 0.5

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ATE = mean(Y_Z_mortality - Y_Z_control),
    interaction = cov(Y_Z_mortality - Y_Z_control, ramean) / var(ramean)
  ) +
  declare_assignment(Z = simple_ra(N, prob_each = c(1 - share, share), conditions = c("control", "mortality"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_estimator(Y ~ Z, .method = lm_robust, se_type = "HC2", term = "Zmortality", inquiry = "ATE", label = "ATE DIM") +
  declare_estimator(Y ~ Z + ramean, .method = lm_robust, se_type = "HC2", term = "Zmortality", inquiry = "ATE", label = "ATE Base") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ ramean + female_imp + age01_imp + education01_7_imp + income01_imp + ideology01_imp,
    se_type = "HC2", term = "Zmortality", inquiry = "ATE", label = "ATE Lin") +
  declare_estimator(Y ~ Z * ramean, .method = lm_robust, se_type = "HC2", term = "Zmortality:ramean", inquiry = "interaction", label = "interaction Published") +
  declare_estimator(Y ~ Z * ramean + female_imp + age01_imp + education01_7_imp + income01_imp + ideology01_imp,
    .method = lm_robust, se_type = "HC2", term = "Zmortality:ramean", inquiry = "interaction", label = "interaction Adjusted")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CM19_SIMS", "4000"))
cell <- redesign(variation, model = "Copula OLS, rho = 0", n = 12000)
new <-
  as_tibble(diagnose_design(cell, sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  filter(inquiry == "interaction") |>
  transmute(model, n = 12000, share = 0.5, estimator, inquiry, mean_estimand, power_new = power, sims_new = sims, se_new = sqrt(power * (1 - power) / sims))
old <-
  read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |>
  filter(model == "Copula OLS, rho = 0", n == 12000, abs(share - 0.5) < 1e-9, inquiry == "interaction") |>
  select(estimator, power_old = power, sims_old = sims)
result <- left_join(new, old, by = "estimator")
print(result, width = Inf)
if (sims >= 1000) write_csv(result, file.path(output_dir, "crossing_recheck.csv"))

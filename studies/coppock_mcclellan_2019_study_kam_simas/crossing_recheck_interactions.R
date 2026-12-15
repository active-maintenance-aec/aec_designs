# Coppock and McClellan (2019), the Kam and Simas experiment: recheck of the designed -0.4 interaction at 1,629 respondents at 4,000 simulations (2026-12-14) ----
# Run from the repository root. The page says a designed interaction of -0.4 first reaches power 0.8 at 3,000
# respondents, against 0.778 at 1,629 (500 simulations, 1.2 SE below 0.8). This reruns that 1,629 cell with the
# study's own declaration (variations.R, copied through the design block) and writes
# output/crossing_recheck_interactions.csv. CM19_SIMS sets the simulations (default 4,000); a run under 4,000 writes nothing.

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
m <- "Ex ante, effect = 0.35, interaction = -0.4"
new <-
  as_tibble(diagnose_design(redesign(variation, model = m, n = 1629), sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  filter(inquiry == "interaction") |>
  transmute(model, n = 1629, share = 0.5, estimator, inquiry, mean_estimand, power_new = power, sims_new = sims, se_new = sqrt(power * (1 - power) / sims))
old <-
  read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |>
  filter(model == m, n == 1629, abs(share - 0.5) < 1e-9, inquiry == "interaction") |>
  select(estimator, power_old = power, sims_old = sims)
result <- left_join(new, old, by = "estimator") |> mutate(z_old_vs_new = (power_new - power_old) / sqrt(power_old * (1 - power_old) / sims_old + se_new^2))
print(result, width = Inf)
if (sims >= 4000) write_csv(result, file.path(output_dir, "crossing_recheck_interactions.csv"))

# Aronow et al. (2015), Study 2: variations for a future design ----
# Run from the repository root. Holds five models fixed (three ex ante withholding rates, under
# which the combined estimator's assumption holds, and the rho = 0 copula and forest, under
# which it fails) and varies the sample size and whether each list's assignment is blocked on
# that item's direct answer. Only the two sensitive lists (Spanish-speaking and Muslim
# teachers) are kept; the five assignments are independent, so dropping three lists changes
# nothing about the other two. The realized sample is a finite population, so every variation
# (the original N included) resamples respondents from the completed schedule with
# replacement. Writes output/variations.csv.

source("studies/aronow_etal_2015_study_2/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/aronow_etal_2015_study_2/schedules.R")
smoke <- Sys.getenv("AEC2_SMOKE", "") != ""
sims <- if (smoke) 2 else 500

# The rebuilt schedules against the saved ones ----
# The diagnosis saved a sample of every model's potential outcomes; the schedules rebuilt here from
# the same seed must match every saved value before the variations reuse the diagnosis's models.
schedule_check <- check_schedules(schedules, output_dir, po_pattern = "_Z\\d_(control|treatment)$")
print(schedule_check)
stopifnot(schedule_check$matched == schedule_check$saved, schedule_check$na_mismatch == 0, schedule_check$max_difference < 1e-8)
if (!smoke) write_csv(schedule_check, file.path(output_dir, "schedule_check.csv"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, withholding = 0", "Ex ante, withholding = 0.1", "Ex ante, withholding = 0.2",
  "Copula OLS, rho = 0", "Forest, rho = 0")
schedules <- map(schedules[variation_models], \(s) {
  select(s, direct3, direct4, all_of(demographics), matches("^list[34]N_Z[34]_(control|treatment)$"))
})

# The design, with sample size and blocking as parameters ----
model <- variation_models[1]
n <- 1012
blocked <- FALSE

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    spanish_speaking = mean(list3N_Z3_treatment - list3N_Z3_control),
    muslim_teachers = mean(list4N_Z4_treatment - list4N_Z4_control)
  ) +
  declare_assignment(
    Z3 = if (blocked) block_ra(blocks = direct3, conditions = c("control", "treatment")) else simple_ra(N, prob = 0.5, conditions = c("control", "treatment")),
    Z4 = if (blocked) block_ra(blocks = direct4, conditions = c("control", "treatment")) else simple_ra(N, prob = 0.5, conditions = c("control", "treatment"))
  ) +
  declare_measurement(
    list3N = reveal_outcomes(list3N ~ Z3),
    list4N = reveal_outcomes(list4N ~ Z4)
  ) +
  declare_estimator(list3N ~ Z3, inquiry = "spanish_speaking", label = "spanish_speaking DIM") +
  declare_estimator(list3N ~ Z3, .method = lm_lin, covariates = ~ direct3 + age_n + female + liberal + conservative + educ_n + white + listsfirst,
    inquiry = "spanish_speaking", label = "spanish_speaking Lin") +
  declare_estimator(handler = label_estimator(tidy_combined), formula = list3N ~ 1, treat = "Z3", direct = "direct3",
    inquiry = "spanish_speaking", label = "spanish_speaking Combined") +
  declare_estimator(list4N ~ Z4, inquiry = "muslim_teachers", label = "muslim_teachers DIM") +
  declare_estimator(list4N ~ Z4, .method = lm_lin, covariates = ~ direct4 + age_n + female + liberal + conservative + educ_n + white + listsfirst,
    inquiry = "muslim_teachers", label = "muslim_teachers Lin") +
  declare_estimator(handler = label_estimator(tidy_combined), formula = list4N ~ 1, treat = "Z4", direct = "direct4",
    inquiry = "muslim_teachers", label = "muslim_teachers Combined")

# Diagnosis ----
designs <- redesign(variation, model = variation_models, n = c(1012, 2000, 3000, 4000, 8000), blocked = c(FALSE, TRUE))
diagnosis <- diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)

variations <-
  as_tibble(diagnosis$diagnosands_df) |>
  mutate(method = str_extract(estimator, "\\w+$")) |>
  select(model, n, blocked, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
if (smoke) output_dir <- file.path(Sys.getenv("AEC2_SMOKE"), "output")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

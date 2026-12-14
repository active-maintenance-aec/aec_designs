# Graham and Coppock (2021), Study 3: variations for a future design ----
# Run from the repository root. Holds five models fixed: ex ante mean effects of 0, -0.05, and
# -0.1 on the [-1, 1] scale (which trace out power for the mean reported change), the
# Substitution model (the level question first moves 18 percent of would-be changers to "no
# change", which is the paper's own mechanism and traces out power for the share reporting any
# change), and the copula OLS model at rho = 1, a heterogeneous-effects model that checks the
# standard errors. Both estimators rely only on random assignment, so no ex post model is chosen
# to break an assumption. Varies the number of respondents, the share assigned to change plus
# level, and (for the overall inquiries only) blocking on party. The realized respondents are a
# finite population, so every variation (the original N included) resamples rows from the
# completed schedule with replacement. The as-run assignment, independent coin flips at 0.5, is
# defined for any N, so the baseline variation is the design as run. Each axis is varied from the
# baseline (N = 1,081, share 0.5, unblocked). Standard errors are HC2 here, not clustered on id,
# because resampled rows with a repeated id are copies of one respondent that a new sample would
# not contain. Writes output/variations.csv.

source("studies/graham_coppock_2021_study_3/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/graham_coppock_2021_study_3/schedules.R")
print(check_schedules(schedules, output_dir, "^YC_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = -0.05, slope = 0", "Ex ante, effect = -0.1, slope = 0",
  "Substitution, q = 0.18", "Copula OLS, rho = 1")
schedules <- map(schedules[variation_models], \(s) select(s, pid_3, all_of(covariates), matches("^YC_Z_")))

# The design, with the number of respondents, the share assigned to change plus level, and blocking as parameters ----
model <- variation_models[1]
n <- 1081
share <- 0.5
blocked <- FALSE

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    any_all = mean(as.numeric(YC_Z_change_level != 0) - as.numeric(YC_Z_change != 0), na.rm = TRUE),
    any_democrat = weighted.mean(as.numeric(YC_Z_change_level != 0) - as.numeric(YC_Z_change != 0), pid_3 == "Democrat", na.rm = TRUE),
    any_independent = weighted.mean(as.numeric(YC_Z_change_level != 0) - as.numeric(YC_Z_change != 0), pid_3 == "Independent", na.rm = TRUE),
    any_republican = weighted.mean(as.numeric(YC_Z_change_level != 0) - as.numeric(YC_Z_change != 0), pid_3 == "Republican", na.rm = TRUE),
    mean_all = mean(YC_Z_change_level - YC_Z_change, na.rm = TRUE),
    mean_democrat = weighted.mean(YC_Z_change_level - YC_Z_change, pid_3 == "Democrat", na.rm = TRUE),
    mean_independent = weighted.mean(YC_Z_change_level - YC_Z_change, pid_3 == "Independent", na.rm = TRUE),
    mean_republican = weighted.mean(YC_Z_change_level - YC_Z_change, pid_3 == "Republican", na.rm = TRUE)
  ) +
  declare_assignment(Z = if (blocked) {
    block_ra(blocks = pid_3, prob = share, conditions = c("change", "change_level"))
  } else {
    simple_ra(N, prob = share, conditions = c("change", "change_level"))
  }) +
  declare_measurement(
    YC = reveal_outcomes(YC ~ Z),
    any_change = as.numeric(YC != 0)
  ) +
  declare_estimator(any_change ~ Z, term = "Zchange_level", inquiry = "any_all", label = "any_all DIM") +
  declare_estimator(any_change ~ Z, subset = pid_3 == "Democrat", term = "Zchange_level", inquiry = "any_democrat", label = "any_democrat DIM") +
  declare_estimator(any_change ~ Z, subset = pid_3 == "Independent", term = "Zchange_level", inquiry = "any_independent", label = "any_independent DIM") +
  declare_estimator(any_change ~ Z, subset = pid_3 == "Republican", term = "Zchange_level", inquiry = "any_republican", label = "any_republican DIM") +
  declare_estimator(YC ~ Z, term = "Zchange_level", inquiry = "mean_all", label = "mean_all DIM") +
  declare_estimator(YC ~ Z, subset = pid_3 == "Democrat", term = "Zchange_level", inquiry = "mean_democrat", label = "mean_democrat DIM") +
  declare_estimator(YC ~ Z, subset = pid_3 == "Independent", term = "Zchange_level", inquiry = "mean_independent", label = "mean_independent DIM") +
  declare_estimator(YC ~ Z, subset = pid_3 == "Republican", term = "Zchange_level", inquiry = "mean_republican", label = "mean_republican DIM") +
  declare_estimator(any_change ~ Z, .method = lm_lin, covariates = ~ republican + democrat, term = "Zchange_level", inquiry = "any_all", label = "any_all Lin") +
  declare_estimator(YC ~ Z, .method = lm_lin, covariates = ~ republican + democrat, term = "Zchange_level", inquiry = "mean_all", label = "mean_all Lin")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("GC3_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(1081, 2000, 4000, 8000))
by_share <- redesign(variation, model = variation_models, share = c(0.35, 0.65))
by_blocking <- redesign(variation, model = variation_models, blocked = TRUE)

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_share, by_blocking) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_extract(estimator, "[A-Za-z]+$"),
    n = replace_na(n, 1081),
    share = replace_na(share, 0.5),
    blocked = replace_na(blocked, FALSE)
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, blocked, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

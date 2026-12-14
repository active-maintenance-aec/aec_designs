# Barari, Coppock, Graham, and Padgett (2024), Study 1: variations for a future design ----
# Run from the repository root. Holds five models fixed (format effects of 0, 0.05, and 0.1 on
# the [-1, 1] scale added to the counterfactual-format outcome and rounded onto the change
# format's three values, which trace out power, and the copula OLS model at rho = 0 and 1, under
# which the change-format outcome is an ordered logit's category) and varies the number of respondents, the share assigned to the change format, and
# whether assignment is blocked on primary party and Trump favorability. Estimators are the
# weighted difference in means and Lin's adjustment (design.R). The realized respondents are a
# finite population, so every variation (the original N included) resamples respondents from the
# completed schedule with replacement, weights and all. The as-run assignment, independent
# coin flips at 0.5, is defined for any N, so the baseline variation is the design as run.
# Each axis is varied from the baseline (N = 4,771, share 0.5, unblocked). Writes output/variations.csv.

source("studies/barari_etal_2024_study_1/data.R")

library(future)
plan(multisession, workers = 8)

source("studies/barari_etal_2024_study_1/schedules.R")
print(check_schedules(schedules, output_dir, "_Z_(counterfactual|change)$"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.05, slope = 0", "Ex ante, effect = 0.1, slope = 0",
  "Copula OLS, rho = 0", "Copula OLS, rho = 1")
schedules <- map(schedules[variation_models], \(s) select(s, weight, primary_party, all_of(covariates), matches("_Z_(counterfactual|change)$")))

# The design, with the number of respondents, the share assigned to the change format, and blocking as parameters ----
model <- variation_models[1]
n <- 4771
share <- 0.5
blocked <- FALSE
lin_covariates <- ~ trump_favorable + biden_approval_4 + ideology_5 + vote_trump_2020 + vote_biden_2020 + republican + democrat + age_6 + education_6 + female + black + hispanic

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    docs_republican = weighted.mean(docs_Z_change - docs_Z_counterfactual, weight * (primary_party == "Republican"), na.rm = TRUE),
    docs_democratic = weighted.mean(docs_Z_change - docs_Z_counterfactual, weight * (primary_party == "Democratic"), na.rm = TRUE),
    docs_neither = weighted.mean(docs_Z_change - docs_Z_counterfactual, weight * (primary_party == "Neither"), na.rm = TRUE),
    vote_republican = weighted.mean(vote_Z_change - vote_Z_counterfactual, weight * (primary_party == "Republican"), na.rm = TRUE),
    vote_democratic = weighted.mean(vote_Z_change - vote_Z_counterfactual, weight * (primary_party == "Democratic"), na.rm = TRUE),
    vote_neither = weighted.mean(vote_Z_change - vote_Z_counterfactual, weight * (primary_party == "Neither"), na.rm = TRUE)
  ) +
  declare_assignment(Z = if (blocked) {
    block_ra(blocks = str_c(primary_party, trump_favorable), prob = share, conditions = c("counterfactual", "change"))
  } else {
    simple_ra(N, prob = share, conditions = c("counterfactual", "change"))
  }) +
  declare_measurement(
    docs = reveal_outcomes(docs ~ Z),
    vote = reveal_outcomes(vote ~ Z)
  ) +
  declare_estimator(docs ~ Z, weights = weight, subset = primary_party == "Republican", term = "Zchange", inquiry = "docs_republican", label = "docs_republican DIM") +
  declare_estimator(docs ~ Z, weights = weight, subset = primary_party == "Democratic", term = "Zchange", inquiry = "docs_democratic", label = "docs_democratic DIM") +
  declare_estimator(docs ~ Z, weights = weight, subset = primary_party == "Neither", term = "Zchange", inquiry = "docs_neither", label = "docs_neither DIM") +
  declare_estimator(vote ~ Z, weights = weight, subset = primary_party == "Republican", term = "Zchange", inquiry = "vote_republican", label = "vote_republican DIM") +
  declare_estimator(vote ~ Z, weights = weight, subset = primary_party == "Democratic", term = "Zchange", inquiry = "vote_democratic", label = "vote_democratic DIM") +
  declare_estimator(vote ~ Z, weights = weight, subset = primary_party == "Neither", term = "Zchange", inquiry = "vote_neither", label = "vote_neither DIM") +
  declare_estimator(docs ~ Z, .method = lm_lin, weights = weight, subset = primary_party == "Republican", covariates = lin_covariates, term = "Zchange", inquiry = "docs_republican", label = "docs_republican Lin") +
  declare_estimator(docs ~ Z, .method = lm_lin, weights = weight, subset = primary_party == "Democratic", covariates = lin_covariates, term = "Zchange", inquiry = "docs_democratic", label = "docs_democratic Lin") +
  declare_estimator(docs ~ Z, .method = lm_lin, weights = weight, subset = primary_party == "Neither", covariates = lin_covariates, term = "Zchange", inquiry = "docs_neither", label = "docs_neither Lin") +
  declare_estimator(vote ~ Z, .method = lm_lin, weights = weight, subset = primary_party == "Republican", covariates = lin_covariates, term = "Zchange", inquiry = "vote_republican", label = "vote_republican Lin") +
  declare_estimator(vote ~ Z, .method = lm_lin, weights = weight, subset = primary_party == "Democratic", covariates = lin_covariates, term = "Zchange", inquiry = "vote_democratic", label = "vote_democratic Lin") +
  declare_estimator(vote ~ Z, .method = lm_lin, weights = weight, subset = primary_party == "Neither", covariates = lin_covariates, term = "Zchange", inquiry = "vote_neither", label = "vote_neither Lin")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("BARARI_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(2400, 4771, 9500, 19000))
by_share <- redesign(variation, model = variation_models, share = c(0.65, 0.8))
by_blocking <- redesign(variation, model = variation_models, blocked = TRUE)

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_share, by_blocking) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_extract(estimator, "[A-Za-z]+$"),
    n = replace_na(n, 4771),
    share = replace_na(share, 0.5),
    blocked = replace_na(blocked, FALSE)
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, blocked, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

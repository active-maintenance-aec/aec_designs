# Coppock, Guess, and Ternovski (2016), Study 2, second stage: variations for a future design ----
# Run from the repository root. Holds four models fixed: effects of randomized exposure on signing
# and tweeting of 0, 1, and 2 percentage points (the ex ante models that trace out power; the
# complier effect is that effect over a first stage of about 0.35), and the copula OLS model at
# rho = 0 (an ex post model whose effects vary across subjects, to check standard errors and
# coverage). Varies the number of subjects. The realized 1,975 subjects are a finite population,
# so every variation (the original N included) resamples subjects from the completed schedule with
# replacement, probabilities of exposure and weights and all. The as-run assignment, independent
# exposure at each subject's own probability, is defined for any N, so the baseline variation is the
# design as run. Share exposed is not a design choice (it comes from who follows whom), and
# blocking has no analogue, so neither is varied; both are untested. The estimators compared are the
# unadjusted and the covariate-adjusted version of each of the ITT and the IV estimators.
# Writes network/output/variations.csv.

source("studies/coppock_guess_ternovski_2016_study_2/data.R")
output_dir <- "studies/coppock_guess_ternovski_2016_study_2/network/output"

library(future)
plan(multisession, workers = 2)

source("studies/coppock_guess_ternovski_2016_study_2/network/schedules.R")
print(check_schedules(schedules, output_dir, "_Z_(unexposed|exposed)$"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.01, slope = 0", "Ex ante, effect = 0.02, slope = 0", "Copula OLS, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, prob_1, ipw, all_of(network_covariates), matches("_Z_(unexposed|exposed)$")))

# The design, with the number of subjects as a parameter ----
model <- variation_models[1]
n <- 1975
net_covariates <- ~ prob_1 + arm_fol + arm_org + account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    first_stage = mean(actual_exposure_Z_exposed - actual_exposure_Z_unexposed),
    ITT_signed = mean(signed_Z_exposed - signed_Z_unexposed),
    ITT_tweeted = mean(tweeted_Z_exposed - tweeted_Z_unexposed),
    CACE_signed = mean(signed_Z_exposed - signed_Z_unexposed) / mean(actual_exposure_Z_exposed - actual_exposure_Z_unexposed),
    CACE_tweeted = mean(tweeted_Z_exposed - tweeted_Z_unexposed) / mean(actual_exposure_Z_exposed - actual_exposure_Z_unexposed)
  ) +
  declare_assignment(
    Z = simple_ra(N, prob_unit = prob_1, conditions = c("unexposed", "exposed")),
    ipw = if_else(Z == "exposed", 1 / prob_1, 1 / (1 - prob_1))
  ) +
  declare_measurement(
    actual_exposure = reveal_outcomes(actual_exposure ~ Z),
    signed = reveal_outcomes(signed ~ Z),
    tweeted = reveal_outcomes(tweeted ~ Z)
  ) +
  declare_estimator(signed ~ Z, weights = ipw, term = "Zexposed", inquiry = "ITT_signed", label = "ITT_signed DIM") +
  declare_estimator(tweeted ~ Z, weights = ipw, term = "Zexposed", inquiry = "ITT_tweeted", label = "ITT_tweeted DIM") +
  declare_estimator(signed ~ Z, .method = lm_lin, weights = ipw, covariates = net_covariates, term = "Zexposed", inquiry = "ITT_signed", label = "ITT_signed Lin") +
  declare_estimator(tweeted ~ Z, .method = lm_lin, weights = ipw, covariates = net_covariates, term = "Zexposed", inquiry = "ITT_tweeted", label = "ITT_tweeted Lin") +
  declare_estimator(signed ~ actual_exposure | Z, .method = iv_robust, weights = ipw, term = "actual_exposure", inquiry = "CACE_signed", label = "CACE_signed IV") +
  declare_estimator(tweeted ~ actual_exposure | Z, .method = iv_robust, weights = ipw, term = "actual_exposure", inquiry = "CACE_tweeted", label = "CACE_tweeted IV") +
  declare_estimator(
    signed ~ actual_exposure + prob_1 + arm_fol + arm_org + account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing |
      Z + prob_1 + arm_fol + arm_org + account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing,
    .method = iv_robust, weights = ipw, term = "actual_exposure", inquiry = "CACE_signed", label = "CACE_signed IV adjusted") +
  declare_estimator(
    tweeted ~ actual_exposure + prob_1 + arm_fol + arm_org + account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing |
      Z + prob_1 + arm_fol + arm_org + account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing,
    .method = iv_robust, weights = ipw, term = "actual_exposure", inquiry = "CACE_tweeted", label = "CACE_tweeted IV adjusted")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("LCV_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(1975, 4000, 8000, 16000, 32000))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  as_tibble(diagnose_design(by_n, sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |>
  mutate(
    method = str_remove(estimator, "^[A-Za-z]+_[A-Za-z]+ "),
    n = replace_na(n, 1975)
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

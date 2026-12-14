# Coppock, Guess, and Ternovski (2016), Study 2, first stage: variations for a future design ----
# Run from the repository root. Holds four models fixed: direct message effects of 0, 1, and 2
# percentage points on both outcomes (the ex ante models that trace out power, with the public
# tweet's outcomes at zero), and the copula OLS model at rho = 0 (an ex post model whose effects
# vary across subjects, to check standard errors and coverage; both estimators rely only on random
# assignment, so no held model makes either one fail). Varies the number of subjects and the share
# assigned to the public tweet (the remainder splits evenly between the two direct message arms).
# Each estimator is fit on the two arms its inquiry compares, so the follower and organizer
# contrasts do not borrow from each other; design.R fits all three arms in one regression. The
# realized subjects are a finite population, so every variation (the original N included)
# resamples subjects from the completed schedule with replacement, strata and all. The as-run
# assignment, complete random assignment within stratum at the realized arm sizes, is defined only
# for the realized sizes; the closest assignment defined for any N is block random assignment
# within stratum at the arm shares, so the baseline variation is the design as run up to
# rounding. Each axis is varied from the baseline (N = 8,507, public tweet share 0.411). The
# strata are blocks on followers; they and the covariates barely predict signing (adjusted R
# squared of the strata dummies is about 0), so blocking itself is not varied.
# Writes output/variations.csv.

source("studies/coppock_guess_ternovski_2016_study_2/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_guess_ternovski_2016_study_2/schedules.R")
print(check_schedules(schedules, output_dir, "_Z_(pub|fol|org)$"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.01, slope = 0", "Ex ante, effect = 0.02, slope = 0", "Copula OLS, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, strata, all_of(covariates), matches("_Z_(pub|fol|org)$")))

# The design, with the number of subjects and the public tweet share as parameters ----
model <- variation_models[1]
n <- 8507
control_share <- 3495 / 8507
lin_covariates <- ~ account_male + account_org + account_unknown + centrality_centered + num_followers_centered + days_on_twitter_centered + days_missing

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ATE_fol_signed = mean(signed_Z_fol - signed_Z_pub),
    ATE_org_signed = mean(signed_Z_org - signed_Z_pub),
    ATE_fol_tweeted = mean(tweeted_Z_fol - tweeted_Z_pub),
    ATE_org_tweeted = mean(tweeted_Z_org - tweeted_Z_pub)
  ) +
  declare_assignment(Z = block_ra(blocks = strata, prob_each = c(control_share, (1 - control_share) / 2, (1 - control_share) / 2), conditions = c("pub", "fol", "org"))) +
  declare_measurement(
    signed = reveal_outcomes(signed ~ Z),
    tweeted = reveal_outcomes(tweeted ~ Z)
  ) +
  declare_estimator(signed ~ Z, subset = Z %in% c("pub", "fol"), term = "Zfol", inquiry = "ATE_fol_signed", label = "fol_signed DIM") +
  declare_estimator(signed ~ Z, subset = Z %in% c("pub", "org"), term = "Zorg", inquiry = "ATE_org_signed", label = "org_signed DIM") +
  declare_estimator(tweeted ~ Z, subset = Z %in% c("pub", "fol"), term = "Zfol", inquiry = "ATE_fol_tweeted", label = "fol_tweeted DIM") +
  declare_estimator(tweeted ~ Z, subset = Z %in% c("pub", "org"), term = "Zorg", inquiry = "ATE_org_tweeted", label = "org_tweeted DIM") +
  declare_estimator(signed ~ Z, .method = lm_lin, covariates = lin_covariates, subset = Z %in% c("pub", "fol"), term = "Zfol", inquiry = "ATE_fol_signed", label = "fol_signed Lin") +
  declare_estimator(signed ~ Z, .method = lm_lin, covariates = lin_covariates, subset = Z %in% c("pub", "org"), term = "Zorg", inquiry = "ATE_org_signed", label = "org_signed Lin") +
  declare_estimator(tweeted ~ Z, .method = lm_lin, covariates = lin_covariates, subset = Z %in% c("pub", "fol"), term = "Zfol", inquiry = "ATE_fol_tweeted", label = "fol_tweeted Lin") +
  declare_estimator(tweeted ~ Z, .method = lm_lin, covariates = lin_covariates, subset = Z %in% c("pub", "org"), term = "Zorg", inquiry = "ATE_org_tweeted", label = "org_tweeted Lin")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("LCV_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(1500, 2000, 3000, 4500, 8507, 17000))
by_share <- redesign(variation, model = variation_models, control_share = c(0.2, 1 / 3))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_share) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_extract(estimator, "[A-Za-z]+$"),
    n = replace_na(n, 8507),
    control_share = replace_na(control_share, 3495 / 8507)
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, control_share, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

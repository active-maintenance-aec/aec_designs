# Coppock, Gerber, Green, and Kern (2017), Study 1: variations for a future design ----
# Run from the repository root. Holds four models fixed: two ex ante effects (0 and 0.5 on the
# 0 to 6 scale), the Copula OLS model at rho = 0 (a heterogeneous-effects model under which
# attriters look like responders given party), and the hard-to-reach model, under which the
# follow-up responders are not like the nonrespondents who never answer, a check that the bounds
# hold when the follow-up is unrepresentative. Varies the number of
# nonrespondents invited to the follow-up per arm (25 to 200, and every nonrespondent, about 270 per arm, so 400 would be the same), the
# follow-up response rate (as run 72 percent of those invited; 50, 90, and 100 percent, a
# higher incentive or a harder push, redrawn independently of the outcome, so the
# hard-to-reach model, whose attriters are defined by the as-run response, is left off this
# axis), and the number of respondents (as run 1,980, then 3,960 and 7,920 with 50 invited per
# arm). The
# estimators are design.R's: the paper's worst-case bounds without double sampling, with it, and
# with party poststratification. The realized respondents are a finite population, so every
# variation (the original N included) resamples respondents from the completed schedule with
# replacement. The assignment is simple random assignment with probability one half, as declared
# in design.R (decided 2026-12-08 by assignment_procedure(); variations switched 2026-12-14). The as-run follow-up (50 per arm) is the baseline. Writes
# output/variations.csv.

source("studies/coppock_etal_2017_study_1/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/coppock_etal_2017_study_1/schedules.R")
print(check_schedules(schedules, output_dir, "^Y_Z_(moderate|polarized)$"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.5, slope = 0", "Copula OLS, rho = 0", "Hard-to-reach attriters, Polarized +1.5")
schedules <- map(schedules[variation_models], \(s) select(s, pid, matches("^(Y|R1|R2)_Z_")))

# The estimators are design.R's; its design object is replaced below ----
source("studies/coppock_etal_2017_study_1/design.R")
model <- variation_models[1]
n <- 1980
n_follow <- 50
follow_rate <- NA

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(ATE = mean(Y_Z_polarized - Y_Z_moderate)) +
  declare_assignment(Z = simple_ra(N, prob = 0.5, conditions = c("moderate", "polarized"))) +
  declare_measurement(
    R1 = reveal_outcomes(R1 ~ Z),
    Y = reveal_outcomes(Y ~ Z),
    R2_if_invited = if (is.na(follow_rate)) reveal_outcomes(R2 ~ Z) else rbinom(N, 1, follow_rate)
  ) +
  declare_assignment(
    # The follow-up: among each arm's wave 2 nonrespondents, `n_follow` are drawn at random
    # and invited (all of them if fewer); respondents are never invited.
    Attempt = strata_rs(strata = paste(Z, R1), n_unit = ifelse(R1 == 0, pmin(n_follow, ave(R1 == 0, Z, FUN = sum)), 0))
  ) +
  declare_measurement(
    R2 = as.numeric(Attempt == 1 & R2_if_invited == 1),
    y_obs = ifelse(R1 == 1 | R2 == 1, Y, NA_real_)
  ) +
  declare_estimator(handler = label_estimator(bounds_estimate), method = "ev", inquiry = "ATE", label = "Bounds, no DS") +
  declare_estimator(handler = label_estimator(bounds_estimate), method = "ds", inquiry = "ATE", label = "Bounds + DS") +
  declare_estimator(handler = label_estimator(bounds_estimate), method = "ds_pid", inquiry = "ATE", label = "Bounds + DS + party")

# Diagnosis ----
# The default diagnosands plus the widths of the identification region and of the interval, and
# how often the region contains the estimand. diagnosands_df drops a parameter that a redesign() did
# not vary, so the defaults are filled after binding.
variation_diagnosands <- declare_diagnosands(
  mean_estimand = mean(estimand),
  bias = mean(estimate - estimand, na.rm = TRUE),
  sd_estimate = sd(estimate, na.rm = TRUE),
  rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)),
  power = mean(p.value <= 0.05, na.rm = TRUE),
  coverage = mean(estimand >= conf.low & estimand <= conf.high, na.rm = TRUE),
  ci_width = mean(conf.high - conf.low, na.rm = TRUE),
  region_width = mean(estimate_upper - estimate_lower, na.rm = TRUE),
  region_covers = mean(estimand >= estimate_lower & estimand <= estimate_upper, na.rm = TRUE),
  ci_missing = mean(is.na(conf.low))
)
sims <- as.numeric(Sys.getenv("COPPOCK_ETAL_SIMS", "500"))
by_follow <- redesign(variation, model = variation_models, n_follow = c(25, 100, 200, 1e6))
by_rate <- redesign(variation, model = variation_models[1:3], follow_rate = c(0.5, 0.9, 1))
by_n <- redesign(variation, model = variation_models, n = c(3960, 7920))
baseline <- redesign(variation, model = variation_models)

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(baseline, by_follow, by_rate, by_n) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE, diagnosands = variation_diagnosands)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    n = replace_na(n, 1980),
    n_follow = replace_na(n_follow, 50),
    follow_rate = replace_na(follow_rate, 0.72)
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, n_follow, follow_rate, method = estimator, mean_estimand, bias, sd_estimate, rmse, power, coverage, ci_width, region_width, region_covers, ci_missing)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

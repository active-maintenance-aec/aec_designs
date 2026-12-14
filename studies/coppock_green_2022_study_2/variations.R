# Coppock and Green (2022), Study 2: variations for a future design ----
# Run from the repository root. A follow-up would run the prime on one new Lucid sample and ask how
# large it must be, so the inquiries kept are the exemption wording's effect on the target question
# and on the four church-state items in the replication's design, and the schedules keep only the
# replication sample (2,976 respondents). Holds five models fixed: ex ante effects of 0.05, 0.1, and
# 0.2 control standard deviations on the target question, which trace out power for it (the ex ante
# family moves no other outcome, so power on the four church-state items under it is their size);
# the constant effect at the observed difference on every outcome; and Copula OLS at rho = 0, a
# heterogeneous-effects model that checks the standard errors. Both compared estimators (the
# published lm_robust difference in means and Lin's adjustment for party identification, sex,
# education, and age) rely only on random assignment, so no ex post model is chosen to break an
# assumption. Varies the number of respondents (500 to 24,000) and the probability of the exemption
# wording (0.3 and 0.7), each from the baseline (N = 2,976, share 0.5). The realized respondents are
# a finite population, so every variation (the realized N included) resamples rows from the completed
# schedule with replacement. The as-run assignment, independent draws, is defined for any N, so the
# baseline is the design as run. Untested: a pre-treatment measure of the target question, a
# shorter list of church-state items, blocking (Lin's adjustment, which uses the same covariates,
# is the check on whether they predict the outcomes), and the survey's other crossed experiments.
# Writes output/variations.csv.

source("studies/coppock_green_2022_study_2/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_green_2022_study_2/schedules.R")
print(check_schedules(schedules, output_dir, "_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c(
  "Ex ante, effect = 0.05, slope = 0", "Ex ante, effect = 0.1, slope = 0", "Ex ante, effect = 0.2, slope = 0",
  "Constant, observed DIM", "Copula OLS, rho = 0"
)
schedules <- map(schedules[variation_models], \(s) filter(s, sample == "replication") |> select(all_of(covariates), matches("_Z_"), starts_with("tau_")))

# The design, with the number of respondents and the share assigned the exemption wording as parameters ----
model <- variation_models[2]
n <- 2976
share <- 0.5

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    replication_employers = mean(tau_employers, na.rm = TRUE),
    replication_officials = mean(tau_officials, na.rm = TRUE),
    replication_ssm_amend = mean(tau_ssm_amend, na.rm = TRUE),
    replication_prayer = mean(tau_prayer, na.rm = TRUE),
    replication_prayer_amend = mean(tau_prayer_amend, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob = share, conditions = c("control", "exemption"))) +
  declare_measurement(
    employers = reveal_outcomes(employers ~ Z),
    officials = reveal_outcomes(officials ~ Z),
    ssm_amend = reveal_outcomes(ssm_amend ~ Z),
    prayer = reveal_outcomes(prayer ~ Z),
    prayer_amend = reveal_outcomes(prayer_amend ~ Z)
  ) +
  declare_estimator(employers ~ Z, .method = lm_robust, term = "Zexemption", inquiry = "replication_employers", label = "replication_employers DIM") +
  declare_estimator(officials ~ Z, .method = lm_robust, term = "Zexemption", inquiry = "replication_officials", label = "replication_officials DIM") +
  declare_estimator(ssm_amend ~ Z, .method = lm_robust, term = "Zexemption", inquiry = "replication_ssm_amend", label = "replication_ssm_amend DIM") +
  declare_estimator(prayer ~ Z, .method = lm_robust, term = "Zexemption", inquiry = "replication_prayer", label = "replication_prayer DIM") +
  declare_estimator(prayer_amend ~ Z, .method = lm_robust, term = "Zexemption", inquiry = "replication_prayer_amend", label = "replication_prayer_amend DIM") +
  declare_estimator(employers ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5,
    term = "Zexemption", inquiry = "replication_employers", label = "replication_employers Lin") +
  declare_estimator(officials ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5,
    term = "Zexemption", inquiry = "replication_officials", label = "replication_officials Lin") +
  declare_estimator(ssm_amend ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5,
    term = "Zexemption", inquiry = "replication_ssm_amend", label = "replication_ssm_amend Lin") +
  declare_estimator(prayer ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5,
    term = "Zexemption", inquiry = "replication_prayer", label = "replication_prayer Lin") +
  declare_estimator(prayer_amend ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5,
    term = "Zexemption", inquiry = "replication_prayer_amend", label = "replication_prayer_amend Lin")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CG22_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(500, 1000, 2000, 2976, 6000, 12000, 24000))
by_share <- redesign(variation, model = variation_models, share = c(0.3, 0.7))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_share) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_extract(estimator, "[A-Za-z]+$"),
    n = replace_na(n, 2976),
    share = replace_na(share, 0.5),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

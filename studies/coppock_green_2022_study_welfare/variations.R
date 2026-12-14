# Coppock and Green (2022), the welfare wording experiment: variations for a future design ----
# Run from the repository root. A follow-up would run the wording on one new Lucid sample and ask how
# large it must be, so the inquiries kept are the welfare wording's effect on the target question and on
# the two items asked identically in both arms, in the replication's design, and the schedules keep only
# the replication sample (2,976 respondents). Holds five models fixed: ex ante effects of 0.1, 0.2, and
# 0.3 control standard deviations on the target question (negative, the direction the wording moves it),
# which trace out power for it (the ex ante family moves no other outcome, so power on the other two
# under it is their size); the constant effect at the observed difference on every outcome; and Copula
# OLS at rho = 0, a heterogeneous-effects model that checks the standard errors. Both compared estimators
# (the published lm_robust difference in means and Lin's adjustment for party identification, sex,
# education, and age) rely only on random assignment, so no ex post model is chosen to break an
# assumption. Varies the number of respondents (500 to 12,000) and the probability of the welfare
# wording (0.3 and 0.7), each from the baseline (N = 2,976, share 0.5). The realized respondents are a
# finite population, so every variation (the realized N included) resamples rows from the completed
# schedule with replacement. The as-run assignment, independent draws, is defined for any N, so the
# baseline is the design as run. Untested: a pre-treatment measure of the target question, blocking
# (Lin's adjustment, which uses the same covariates, is the check on whether they predict the outcomes),
# and the survey's other crossed experiments. Writes output/variations.csv.

source("studies/coppock_green_2022_study_welfare/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_green_2022_study_welfare/schedules.R")
print(check_schedules(schedules, output_dir, "^(welfare_good_Z_|gov_reduce_ineq_Z_|medicaid_good_Z_|tau)"))

# Models, trimmed to the columns the design reads ----
variation_models <- c(
  "Ex ante, effect = 0.1, slope = 0", "Ex ante, effect = 0.2, slope = 0", "Ex ante, effect = 0.3, slope = 0",
  "Constant, observed DIM", "Copula OLS, rho = 0"
)
schedules <- map(schedules[variation_models], \(s) filter(s, sample == "replication") |> select(all_of(covariates), matches("_Z_"), starts_with("tau_")))
rm(sample_sets, dat)

# The design, with the number of respondents and the share assigned the welfare wording as parameters ----
model <- variation_models[2]
n <- 2976
share <- 0.5

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    replication_welfare_good = mean(tau_welfare_good, na.rm = TRUE),
    replication_gov_reduce_ineq = mean(tau_gov_reduce_ineq, na.rm = TRUE),
    replication_medicaid_good = mean(tau_medicaid_good, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob = share, conditions = c("control", "welfare"))) +
  declare_measurement(
    welfare_good = reveal_outcomes(welfare_good ~ Z),
    gov_reduce_ineq = reveal_outcomes(gov_reduce_ineq ~ Z),
    medicaid_good = reveal_outcomes(medicaid_good ~ Z)
  ) +
  declare_estimator(welfare_good ~ Z, .method = lm_robust, term = "Zwelfare", inquiry = "replication_welfare_good", label = "replication_welfare_good DIM") +
  declare_estimator(gov_reduce_ineq ~ Z, .method = lm_robust, term = "Zwelfare", inquiry = "replication_gov_reduce_ineq", label = "replication_gov_reduce_ineq DIM") +
  declare_estimator(medicaid_good ~ Z, .method = lm_robust, term = "Zwelfare", inquiry = "replication_medicaid_good", label = "replication_medicaid_good DIM") +
  declare_estimator(welfare_good ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5,
    term = "Zwelfare", inquiry = "replication_welfare_good", label = "replication_welfare_good Lin") +
  declare_estimator(gov_reduce_ineq ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5,
    term = "Zwelfare", inquiry = "replication_gov_reduce_ineq", label = "replication_gov_reduce_ineq Lin") +
  declare_estimator(medicaid_good ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5,
    term = "Zwelfare", inquiry = "replication_medicaid_good", label = "replication_medicaid_good Lin")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CG22_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(500, 1000, 2000, 2976, 6000, 12000))
by_share <- redesign(variation, model = variation_models, share = c(0.3, 0.7))
all_designs <- c(by_n, by_share)
stopifnot(length(all_designs) == 5 * 6 + 5 * 2)

cell_dir <- file.path(output_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cells <- imap(unname(all_designs), \(design, i) {
  path <- file.path(cell_dir, str_c("variations_", sims, "_", str_pad(i, 3, pad = "0"), ".rds"))
  if (file.exists(path)) return(read_rds(path))
  message(Sys.time(), " design ", i, " of ", length(all_designs))
  diagnosands_df <- as_tibble(diagnose_design(design, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)
  write_rds(diagnosands_df, path)
  diagnosands_df
})

# The model's parameters are columns joined from models.csv, so a page never parses a model label ----
models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  cells |>
  list_rbind() |>
  bind_rows(tibble(n = numeric(), share = numeric())) |>
  mutate(
    method = str_extract(estimator, "[A-Za-z]+$"),
    n = replace_na(n, 2976),
    share = replace_na(share, 0.5),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
stopifnot(nrow(variations) == 5 * (6 + 2) * 6)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

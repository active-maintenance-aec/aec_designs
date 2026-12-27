# Offer-Westort, Coppock, and Green (2021), Study 1: diagnosis under a changing best wording ----
# Run from the repository root. Varies the model (the size of the advantage and the share of
# arrivals before the best wording switches; a changepoint of 1 is no switch) and the data
# strategy (Thompson sampling or static uniform assignment, 1,000 or 2,000 respondents in 10
# batches). Writes output/drift_diagnosands.csv and output/drift_check.csv.

source("studies/offer-westort_coppock_green_2021_study_1/data.R")

library(future)
plan(multisession, workers = 4)

source("studies/offer-westort_coppock_green_2021_study_1/drift_design.R")

# Diagnosis ----
# A wording with no respondent in the second half of the batches has no estimate, so every
# diagnosand is taken over the runs that have one and the share without is reported beside it.
sims <- as.numeric(Sys.getenv("OWG1_DRIFT_SIMS", "2000"))
designs <- redesign(drift, effect = c(0.05, 0.1), changepoint = c(0.3, 0.5, 0.7, 1), n = c(1000, 2000), adaptive = c(TRUE, FALSE))
drift_diagnosands <- declare_diagnosands(
  mean_estimand = mean(estimand),
  mean_estimate = mean(estimate, na.rm = TRUE),
  bias = mean(estimate - estimand, na.rm = TRUE),
  sd_estimate = sd(estimate, na.rm = TRUE),
  rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)),
  coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
  share_no_estimate = mean(is.na(estimate)),
  share_undefined_se = mean(is.na(std.error))
)
diagnosis <- diagnose_design(designs, diagnosands = drift_diagnosands, sims = sims, bootstrap_sims = FALSE)

diagnosands <-
  as_tibble(diagnosis$diagnosands_df) |>
  mutate(
    topic = str_extract(estimator, "^[a-z]+"),
    quantity = if_else(is.na(inquiry), term, str_remove(inquiry, "^[a-z]+_"))
  ) |>
  select(effect, changepoint, n, adaptive, topic, quantity, mean_estimand, mean_estimate, bias, sd_estimate, rmse, coverage, share_no_estimate, share_undefined_se, n_sims)
write_csv(diagnosands, file.path(output_dir, "drift_diagnosands.csv"))
print(diagnosands, n = Inf, width = Inf)

# Check: with no switch, the early wording's mean is the best wording's mean of variations.R ----
# A changepoint of 1 is the ex ante model, so the SD of the early wording's weighted mean over all
# batches should agree with variations.csv (500 simulations there) for the same effect, N, and
# allocation rule, up to simulation error.
drift_check <-
  diagnosands |>
  filter(changepoint == 1, quantity == "early_all") |>
  select(effect, n, adaptive, topic, drift_estimand = mean_estimand, drift_sd = sd_estimate) |>
  left_join(
    read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |>
      filter(family == "Ex ante", batches == 10, method == "IPW", str_starts(inquiry, "best_")) |>
      transmute(effect, n, adaptive, topic = str_remove(inquiry, "best_"), variations_estimand = mean_estimand, variations_sd = sd_estimate),
    by = c("effect", "n", "adaptive", "topic")
  )
write_csv(drift_check, file.path(output_dir, "drift_check.csv"))
print(drift_check, n = Inf, width = Inf)

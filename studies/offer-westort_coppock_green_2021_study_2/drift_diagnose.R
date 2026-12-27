# Offer-Westort, Coppock, and Green (2021), Study 2: diagnosis under a changing best encouragement ----
# Run from the repository root. Varies the model (the size of the advantage and the share of a
# party's arrivals before the leading encouragement switches; a changepoint of 1 is no switch)
# and the data strategy (the control-augmented Thompson sampler or static uniform assignment,
# 2,657 or 5,314 respondents in 10 batches per party). Writes output/drift_diagnosands.csv and
# output/drift_check.csv. OWG2_DRIFT_SIMS sets the number of simulations; OWG2_DRIFT_SMOKE=1
# runs 4 simulations and writes nothing to output/.

source("studies/offer-westort_coppock_green_2021_study_2/data.R")

library(future)
plan(multisession, workers = 4)

source("studies/offer-westort_coppock_green_2021_study_2/drift_design.R")

# Diagnosis ----
# An encouragement with no respondent in the second half of a party's batches has no estimate,
# so every diagnosand is taken over the runs that have one and the share without is reported
# beside it.
smoke <- Sys.getenv("OWG2_DRIFT_SMOKE", "") != ""
sims <- if (smoke) 4 else as.numeric(Sys.getenv("OWG2_DRIFT_SIMS", "2000"))
designs <- redesign(drift, effect = c(0.05, 0.1), changepoint = c(0.3, 0.5, 0.7, 1), n = c(2657, 5314), adaptive = c(TRUE, FALSE))
drift_diagnosands <- declare_diagnosands(
  mean_estimand = mean(estimand),
  mean_estimate = mean(estimate, na.rm = TRUE),
  bias = mean(estimate - estimand, na.rm = TRUE),
  sd_estimate = sd(estimate, na.rm = TRUE),
  rmse = sqrt(mean((estimate - estimand)^2, na.rm = TRUE)),
  power = mean(p.value <= 0.05, na.rm = TRUE),
  coverage = mean(estimand <= conf.high & estimand >= conf.low, na.rm = TRUE),
  share_no_estimate = mean(is.na(estimate)),
  share_undefined_se = mean(is.na(std.error))
)
diagnosis <- diagnose_design(designs, diagnosands = drift_diagnosands, sims = sims, bootstrap_sims = FALSE)

diagnosands <-
  as_tibble(diagnosis$diagnosands_df) |>
  mutate(
    party = str_extract(estimator, "^[a-z]+"),
    quantity = if_else(is.na(inquiry), term, str_remove(inquiry, "^[a-z]+_"))
  ) |>
  select(effect, changepoint, n, adaptive, party, quantity, mean_estimand, mean_estimate, bias, sd_estimate, rmse, power, coverage, share_no_estimate, share_undefined_se, n_sims)
if (!smoke) write_csv(diagnosands, file.path(output_dir, "drift_diagnosands.csv"))
print(diagnosands, n = Inf, width = Inf)

# Check: with no switch, the early encouragement's effect is the lottery's effect of variations.R ----
# A changepoint of 1 is the ex ante lottery model with the control level in place of the control
# arm's imputed outcomes, so the estimand should be the stated effect and the SD of the lottery's
# weighted estimate over all batches should agree with variations.csv (500 simulations there)
# for the same effect, N, party, and allocation rule, up to simulation error.
drift_check <-
  diagnosands |>
  filter(changepoint == 1, quantity == "early_all") |>
  select(effect, n, adaptive, party, drift_estimand = mean_estimand, drift_sd = sd_estimate, drift_power = power) |>
  left_join(
    read_csv(file.path(output_dir, "variations.csv"), show_col_types = FALSE) |>
      filter(str_detect(model, "lottery arm"), method == "IPW", str_ends(inquiry, "_lottery")) |>
      transmute(effect, n, adaptive, party = str_remove(str_to_lower(party), "s$"), variations_estimand = mean_estimand, variations_sd = sd_estimate,
        variations_power = power),
    by = c("effect", "n", "adaptive", "party")
  )
if (!smoke) write_csv(drift_check, file.path(output_dir, "drift_check.csv"))
print(drift_check, n = Inf, width = Inf)

# Coppock and Green (2022), Study 4: variations for a future design ----
# Run from the repository root. A follow-up would run the correction experiment on one new Lucid
# sample and ask how large it must be, so the inquiries kept are the correction's effect among
# screened respondents who prefer smaller government and among those who prefer larger government
# (the replication's two groups), and the schedules keep only the replication sample (2,952
# respondents, of whom 20.6 percent are screened in as preferring smaller government and 3.8
# percent as preferring larger; the original sample screened in 27.6 and 2.5 percent). Holds five
# models fixed: ex ante effects of 0.05, 0.1, and 0.2 toward consistency (minus in the small-government
# group, plus in the large-government group), which trace out power; the constant effect at each
# cell's observed difference; and Copula OLS at rho = 0, a heterogeneous-effects model that checks the standard
# errors. Both compared estimators (the published lm_robust difference in means and Lin's adjustment
# for party identification and education) rely only on random assignment, so no ex post model is
# chosen to break an assumption. Varies the number of respondents screened (every respondent who
# answers the two screening questions; the realized sample is 2,952), the probability of the
# correction, and whether respondents are screened before assignment, with only the screened
# assigned, completely and within each government-size group (`screen_first`), against assignment of
# everyone by independent draws as run. The realized respondents are a finite population, so every
# variation (the realized N included) resamples rows from the completed schedule with replacement,
# which also resamples the screening rate: a respondent counts toward the subgroup in proportion
# to the realized shares above. The as-run assignment, independent draws, is defined for any N, so
# the baseline is the design as run. Each axis is varied from the baseline (N = 2,952, share 0.5,
# independent draws). The deposit's other pre-treatment covariates are in the schedule, so measurement variations
# are untested. Writes output/variations.csv.

source("studies/coppock_green_2022_study_4/data.R")

library(future)
plan(multisession, workers = 4)

source("studies/coppock_green_2022_study_4/schedules.R")
print(check_schedules(schedules, output_dir, "^(spend_Z_|tau)"))

# Models, trimmed to the columns the design reads ----
variation_models <- c(
  "Ex ante, effect = 0.05, slope = 0", "Ex ante, effect = 0.1, slope = 0", "Ex ante, effect = 0.2, slope = 0",
  "Constant, observed DIM", "Copula OLS, rho = 0"
)
schedules <- map(schedules[variation_models], \(s) filter(s, sample == "replication") |> select(-unit, -sample, -spend))

# The design, with the number of respondents, the share assigned the correction, and the order of screening and assignment as parameters ----
model <- variation_models[2]
n <- 2952
share <- 0.5
screen_first <- FALSE

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    replication_small = mean(tau[screened == 1 & gov == "small"], na.rm = TRUE),
    replication_large = mean(tau[screened == 1 & gov == "large"], na.rm = TRUE)
  ) +
  declare_assignment(Z = if (screen_first) {
    block_ra(blocks = str_c(screened, gov), prob = share, conditions = c("control", "correction"))
  } else {
    simple_ra(N, prob = share, conditions = c("control", "correction"))
  }) +
  declare_measurement(spend = reveal_outcomes(spend ~ Z)) +
  declare_estimator(spend ~ Z, .method = lm_robust, subset = screened == 1 & gov == "small",
    term = "Zcorrection", inquiry = "replication_small", label = "DIM, replication small") +
  declare_estimator(spend ~ Z, .method = lm_robust, subset = screened == 1 & gov == "large",
    term = "Zcorrection", inquiry = "replication_large", label = "DIM, replication large") +
  declare_estimator(spend ~ Z, .method = lm_lin, covariates = ~ pid_7 + educ_5, subset = screened == 1 & gov == "small",
    term = "Zcorrection", inquiry = "replication_small", label = "Lin, replication small") +
  declare_estimator(spend ~ Z, .method = lm_lin, covariates = ~ pid_7 + educ_5, subset = screened == 1 & gov == "large",
    term = "Zcorrection", inquiry = "replication_large", label = "Lin, replication large")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CG22_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(1000, 2952, 6000, 12000, 24000))
by_share <- redesign(variation, model = variation_models, share = c(0.3, 0.7))
by_screen_first <- redesign(variation, model = variation_models, screen_first = TRUE)

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_share, by_screen_first) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_extract(estimator, "^[A-Za-z]+"),
    n = replace_na(n, 2952),
    share = replace_na(share, 0.5),
    screen_first = replace_na(screen_first, FALSE),
    subgroup_n = n * if_else(inquiry == "replication_small", 609 / 2952, 111 / 2952)
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, screen_first, subgroup_n, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

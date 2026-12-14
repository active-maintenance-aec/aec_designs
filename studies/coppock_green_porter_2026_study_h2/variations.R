# Coppock, Green, and Porter (2026), Hypotheticals Study 2: variations for a future design ----
# Run from the repository root. The question for a follow-up is how many respondents it needs to detect an
# effect of the scenarios on real (post-treatment) party identification of the size the paper rules out or
# not (the published effects are near 0.04 points, SEs near 0.02), and whether the share given the status
# quo, blocking on batch, or fielding only the pro-Democratic scenarios would buy any of it. Five models are held fixed:
# the ex ante effects of 0 (size), -0.05, -0.1, and -0.2 points for the pro-Democratic scenarios (the
# pro-Republican scenarios get the opposite sign), which trace out power, and the copula OLS model at
# rho = 0, a heterogeneous-effects ex post model that checks the standard errors. Both estimators rely
# only on random assignment, so no ex post model is chosen to break an assumption. The varied
# parameters are the number of respondents, the share assigned to the status quo (the two scenario
# types split the rest equally), whether assignment is blocked on the three batches, and whether the
# pro-Republican scenarios are fielded at all. The realized respondents are a finite population, so every
# variation (the original N included) resamples respondents from the completed schedule with replacement,
# nonresponders included. The as-run assignment, independent draws, is defined for any N, so the baseline
# is the design as run. Each axis is varied from the baseline (N = 3,050, status quo share 1/3, unblocked,
# three arms). Writes output/variations.csv.

source("studies/coppock_green_porter_2026_study_h2/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/coppock_green_porter_2026_study_h2/schedules.R")
# Gate: the rebuilt schedules equal the saved ones before models.csv is joined below.
print(check_schedules(schedules, output_dir, "^Y_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = -0.05, slope = 0", "Ex ante, effect = -0.1, slope = 0",
  "Ex ante, effect = -0.2, slope = 0", "Copula OLS, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, all_of(covariates), matches("^Y_Z_")))
rm(cell_sets)

# The design, with the number of respondents and the status quo share as parameters ----
model <- variation_models[1]
n <- 3050
share <- 1 / 3

variation_simple <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ATE_pro_dem = mean(Y_Z_pro_dem - Y_Z_status_quo, na.rm = TRUE),
    ATE_pro_rep = mean(Y_Z_pro_rep - Y_Z_status_quo, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob_each = c(share, (1 - share) / 2, (1 - share) / 2), conditions = c("status_quo", "pro_dem", "pro_rep"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(
    d_dem = as.numeric(Z == "pro_dem"),
    d_rep = as.numeric(Z == "pro_rep"),
    pid_f = factor(pid_7_pre),
    batch = factor(batch_dem - batch_rep)
  ) +
  declare_estimator(Y ~ d_dem + d_rep, .method = lm_robust, se_type = "HC2",
    term = c("d_dem", "d_rep"), inquiry = c("ATE_pro_dem", "ATE_pro_rep"), label = "Unadjusted") +
  declare_estimator(Y ~ d_dem + d_rep + pid_f + batch, .method = lm_robust, se_type = "HC2",
    term = c("d_dem", "d_rep"), inquiry = c("ATE_pro_dem", "ATE_pro_rep"), label = "Published") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ pid_7_pre + batch_dem + batch_rep,
    se_type = "HC2", term = c("Zpro_dem", "Zpro_rep"), inquiry = c("ATE_pro_dem", "ATE_pro_rep"), label = "Lin")

# The blocked version: the same shares within each batch ----
variation_blocked <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ATE_pro_dem = mean(Y_Z_pro_dem - Y_Z_status_quo, na.rm = TRUE),
    ATE_pro_rep = mean(Y_Z_pro_rep - Y_Z_status_quo, na.rm = TRUE)
  ) +
  declare_assignment(Z = block_ra(blocks = batch_dem - batch_rep, prob_each = c(share, (1 - share) / 2, (1 - share) / 2), conditions = c("status_quo", "pro_dem", "pro_rep"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(
    d_dem = as.numeric(Z == "pro_dem"),
    d_rep = as.numeric(Z == "pro_rep"),
    pid_f = factor(pid_7_pre),
    batch = factor(batch_dem - batch_rep)
  ) +
  declare_estimator(Y ~ d_dem + d_rep, .method = lm_robust, se_type = "HC2",
    term = c("d_dem", "d_rep"), inquiry = c("ATE_pro_dem", "ATE_pro_rep"), label = "Unadjusted") +
  declare_estimator(Y ~ d_dem + d_rep + pid_f + batch, .method = lm_robust, se_type = "HC2",
    term = c("d_dem", "d_rep"), inquiry = c("ATE_pro_dem", "ATE_pro_rep"), label = "Published") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ pid_7_pre + batch_dem + batch_rep,
    se_type = "HC2", term = c("Zpro_dem", "Zpro_rep"), inquiry = c("ATE_pro_dem", "ATE_pro_rep"), label = "Lin")

# Only the status quo and the pro-Democratic scenarios are fielded: the inquiry is the pro-Democratic effect ----
variation_ends <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(ATE_pro_dem = mean(Y_Z_pro_dem - Y_Z_status_quo, na.rm = TRUE)) +
  declare_assignment(Z = simple_ra(N, prob_each = c(share, 1 - share), conditions = c("status_quo", "pro_dem"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(
    d_dem = as.numeric(Z == "pro_dem"),
    pid_f = factor(pid_7_pre),
    batch = factor(batch_dem - batch_rep)
  ) +
  declare_estimator(Y ~ d_dem, .method = lm_robust, se_type = "HC2", term = "d_dem", inquiry = "ATE_pro_dem", label = "Unadjusted pro_dem") +
  declare_estimator(Y ~ d_dem + pid_f + batch, .method = lm_robust, se_type = "HC2", term = "d_dem", inquiry = "ATE_pro_dem", label = "Published pro_dem") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ pid_7_pre + batch_dem + batch_rep,
    se_type = "HC2", term = "Zpro_dem", inquiry = "ATE_pro_dem", label = "Lin pro_dem")

# Size recheck: the zero-effect model at the as-run size and 2,000 simulations ----
# CGP_H2_RECHECK=1 runs only this and writes output/variations_size_recheck.csv.
if (Sys.getenv("CGP_H2_RECHECK") == "1") {
  recheck <-
    as_tibble(diagnose_design(redesign(variation_simple, model = variation_models[1]), sims = 2000, bootstrap_sims = FALSE)$diagnosands_df) |>
    transmute(model, estimator, inquiry, sims = n_sims, power, coverage)
  write_csv(recheck, file.path(output_dir, "variations_size_recheck.csv"))
  print(recheck, n = Inf)
  quit(save = "no")
}

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CGP_H2_SIMS", "500"))
sizes <- c(1525, 3050, 6100, 12200)
by_n <- redesign(variation_simple, model = variation_models, n = sizes)
by_share <- redesign(variation_simple, model = variation_models, share = c(0.4, 0.5))
blocked_by_n <- redesign(variation_blocked, model = variation_models, n = sizes)
ends_by_n <- redesign(variation_ends, model = variation_models, n = sizes)
ends_by_share <- redesign(variation_ends, model = variation_models, share = c(0.4, 0.5))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(list(by_n, FALSE, "all"), list(by_share, FALSE, "all"), list(blocked_by_n, TRUE, "all"), list(ends_by_n, FALSE, "ends"), list(ends_by_share, FALSE, "ends")) |>
  map(\(x) as_tibble(diagnose_design(x[[1]], sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |> mutate(blocked = x[[2]], doses = x[[3]])) |>
  list_rbind() |>
  mutate(
    method = str_trim(str_remove(estimator, fixed(str_remove(inquiry, "^ATE_")))),
    n = replace_na(n, 3050),
    share = replace_na(share, 1 / 3),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, blocked, doses, estimator, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
stopifnot(nrow(variations) == 5 * (4 + 2) * 6 + 5 * 4 * 6 + 5 * (4 + 2) * 3)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

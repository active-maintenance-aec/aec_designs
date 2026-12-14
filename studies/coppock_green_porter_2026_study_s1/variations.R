# Coppock, Green, and Porter (2026), Survey Study 1: variations for a future design ----
# Run from the repository root. The question for a follow-up is how many respondents it needs to detect
# an average effect of any one of the videos on party identification of a tenth to three quarters of a
# point (the published estimate is -0.078, SE 0.177), and whether the control share or blocking on
# pre-treatment party identification would buy any of it. Five models are held fixed: the ex ante
# effects of 0 (size), -0.1, -0.25, and -0.5 points, which trace out power, and the copula OLS model at
# rho = 0, a heterogeneous-effects ex post model that checks the standard errors. Every estimator relies
# only on random assignment, so no ex post model is chosen to break an assumption. The varied
# parameters are the number of respondents, the share assigned to control (the other ten arms split the
# rest equally), and whether assignment is blocked on pre-treatment party identification (seven blocks,
# the same shares within each). The realized respondents are a finite population, so every variation
# (the original N included) resamples respondents from the completed schedule with replacement. The
# as-run assignment, independent draws, is defined for any N, so the baseline is the design as run.
# Each axis is varied from the baseline (N = 1,446, control share 1/11, unblocked). Writes
# output/variations.csv.

source("studies/coppock_green_porter_2026_study_s1/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/coppock_green_porter_2026_study_s1/schedules.R")
# Gate: the rebuilt schedules equal the saved ones before models.csv is joined below.
print(check_schedules(schedules, output_dir, "^Y_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = -0.1, slope = 0", "Ex ante, effect = -0.25, slope = 0",
  "Ex ante, effect = -0.5, slope = 0", "Copula OLS, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, all_of(covariates), matches("^Y_Z_")))
rm(cell_sets)

# The design, with the number of respondents and the control share as parameters ----
model <- variation_models[1]
n <- 1446
share <- 1 / 11

variation_simple <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ATE_any_video = mean((Y_Z_issues_a + Y_Z_performance_a + Y_Z_charisma_a + Y_Z_identity_a + Y_Z_generic_dnc +
      Y_Z_performance_b + Y_Z_charisma_b + Y_Z_identity_b + Y_Z_issues_b1 + Y_Z_issues_b2) / 10 - Y_Z_control, na.rm = TRUE)
  ) +
  declare_assignment(
    Z = simple_ra(N, prob_each = c(share, rep((1 - share) / 10, 10)), conditions = c("control", "issues_a", "performance_a", "charisma_a",
      "identity_a", "generic_dnc", "performance_b", "charisma_b", "identity_b", "issues_b1", "issues_b2"))
  ) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(any_treat = as.numeric(Z != "control")) +
  declare_estimator(Y ~ any_treat, .method = lm_robust, se_type = "HC2",
    term = "any_treat", inquiry = "ATE_any_video", label = "Published") +
  declare_estimator(Y ~ any_treat, .method = lm_lin,
    covariates = ~ pid_7_pre + follow_pol_pre + age_pre + female_pre + educ_5_pre + white_pre + PK_score_pre,
    se_type = "HC2", term = "any_treat", inquiry = "ATE_any_video", label = "Lin")

# The blocked version: the same shares within each level of pre-treatment party identification ----
variation_blocked <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ATE_any_video = mean((Y_Z_issues_a + Y_Z_performance_a + Y_Z_charisma_a + Y_Z_identity_a + Y_Z_generic_dnc +
      Y_Z_performance_b + Y_Z_charisma_b + Y_Z_identity_b + Y_Z_issues_b1 + Y_Z_issues_b2) / 10 - Y_Z_control, na.rm = TRUE)
  ) +
  declare_assignment(
    Z = block_ra(blocks = pid_7_pre, prob_each = c(share, rep((1 - share) / 10, 10)), conditions = c("control", "issues_a", "performance_a",
      "charisma_a", "identity_a", "generic_dnc", "performance_b", "charisma_b", "identity_b", "issues_b1", "issues_b2"))
  ) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(any_treat = as.numeric(Z != "control")) +
  declare_estimator(Y ~ any_treat, .method = lm_robust, se_type = "HC2",
    term = "any_treat", inquiry = "ATE_any_video", label = "Published") +
  declare_estimator(Y ~ any_treat, .method = lm_lin,
    covariates = ~ pid_7_pre + follow_pol_pre + age_pre + female_pre + educ_5_pre + white_pre + PK_score_pre,
    se_type = "HC2", term = "any_treat", inquiry = "ATE_any_video", label = "Lin") +
  declare_estimator(Y ~ any_treat, .method = lm_robust, fixed_effects = ~ pid_7_pre, se_type = "HC2",
    term = "any_treat", inquiry = "ATE_any_video", label = "Block FE")

# Size recheck: the zero-effect model at the as-run size and 2,000 simulations ----
# CGP_S1_RECHECK=1 runs only this and writes output/variations_size_recheck.csv.
if (Sys.getenv("CGP_S1_RECHECK") == "1") {
  recheck <-
    as_tibble(diagnose_design(redesign(variation_simple, model = variation_models[1]), sims = 2000, bootstrap_sims = FALSE)$diagnosands_df) |>
    transmute(model, estimator, inquiry, sims = n_sims, power, coverage)
  write_csv(recheck, file.path(output_dir, "variations_size_recheck.csv"))
  print(recheck)
  quit(save = "no")
}

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CGP_S1_SIMS", "500"))
sizes <- c(500, 1446, 2892, 5784, 11568)
by_n <- redesign(variation_simple, model = variation_models, n = sizes)
by_share <- redesign(variation_simple, model = variation_models, share = c(0.25, 0.5))
blocked_by_n <- redesign(variation_blocked, model = variation_models, n = sizes)

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(list(by_n, FALSE), list(by_share, FALSE), list(blocked_by_n, TRUE)) |>
  map(\(x) as_tibble(diagnose_design(x[[1]], sims = sims, bootstrap_sims = FALSE)$diagnosands_df) |> mutate(blocked = x[[2]])) |>
  list_rbind() |>
  mutate(
    method = estimator,
    n = replace_na(n, 1446),
    share = replace_na(share, 1 / 11),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, blocked, estimator, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
stopifnot(nrow(variations) == 5 * (5 + 2) * 2 + 5 * 5 * 3)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

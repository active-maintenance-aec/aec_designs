# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment E-1: variations for a future design ----
# Run from the repository root. Holds five models fixed: ex ante effects of 0, 0.04, and 0.08 on
# every endorser (in probability of intending to vaccinate), which trace out power, and two ex post
# models with heterogeneous effects, Copula OLS and Forest at rho = 0. The ex post models are the
# ones under which an unweighted estimator fails to target the population: effects vary with
# party ID, which the survey weights correct for, so the unweighted estimators are biased for the
# weighted inquiry there and not under the ex ante models (whose effects are constant across
# respondents). A future study would target one or two endorsers, so the inquiries are the
# weighted effects of the Trump and Fauci endorsements against control (the largest published
# effects, with opposite signs), pooled over the framings. Each estimator is fit on the two arms
# its inquiry compares (design.R fits the same two arms). The estimators are the weighted Lin
# and weighted difference in means (the paper's), the same two unweighted, which target the
# unweighted sample's effect, and the weighted Lin with each weight capped at 3 ("Lin trimmed"), a
# bias-variance trade. Varies the number of respondents (7,500, 14,906, and 30,000), the share
# assigned to control (the other arms split the rest), and the number of arms (the as-run eight
# against three: control, Trump, and Fauci). The realized respondents are a finite population, so every
# variation (the original N included) resamples rows from the completed schedule with replacement,
# weights and all. The as-run assignment, independent draws over eight arms with equal
# probabilities, is defined for any N, so the baseline variation is the design as run (N = 14,906,
# control share 1/8, eight arms). Blocking is not varied: the paper's covariates (party ID chief
# among them) narrow the SE of an endorser's effect by 8 to 11 percent on the real data (Lin 0.0258
# against 0.0279 for the difference in means for Trump), near the 10 percent threshold. Framing is crossed with every
# arm in the as-run design and stays crossed. Writes output/variations.csv.

source("studies/baxter-king_etal_2025_study_e1/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/baxter-king_etal_2025_study_e1/schedules.R")
print(check_schedules(schedules, output_dir, "^Y_cell_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.04, slope = 0", "Ex ante, effect = 0.08, slope = 0",
  "Copula OLS, rho = 0", "Forest, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, weights, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot,
  matches("^Y_cell_")))

# The design, with the number of respondents, the control share, and the number of arms as parameters ----
model <- variation_models[1]
n <- 14906
share <- 1 / 8
k <- 8

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ate_trump = weighted.mean((Y_cell_trump_personal + Y_cell_trump_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2, weights),
    ate_fauci = weighted.mean((Y_cell_fauci_personal + Y_cell_fauci_social) / 2 - (Y_cell_control_personal + Y_cell_control_social) / 2, weights)
  ) +
  declare_assignment(
    Z = simple_ra(N, prob_each = c(share, rep((1 - share) / (k - 1), k - 1)),
      conditions = c("control", "trump", "fauci", "trumpfauci", "spiritual", "insurance", "pharmacy", "physician")[seq_len(k)]),
    framing = simple_ra(N, conditions = c("personal", "social"))
  ) +
  declare_measurement(
    cell = str_c(Z, "_", framing),
    Y = reveal_outcomes(Y ~ cell),
    T_trump = as.numeric(Z == "trump"),
    T_fauci = as.numeric(Z == "fauci"),
    weights_trimmed = pmin(weights, 3)
  ) +
  declare_estimator(Y ~ T_trump, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "ate_trump", label = "ate_trump Lin") +
  declare_estimator(Y ~ T_fauci, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "fauci"),
    term = "T_fauci", inquiry = "ate_fauci", label = "ate_fauci Lin") +
  declare_estimator(Y ~ T_trump, .method = lm_robust, weights = weights, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "ate_trump", label = "ate_trump DIM") +
  declare_estimator(Y ~ T_fauci, .method = lm_robust, weights = weights, se_type = "HC1", subset = Z %in% c("control", "fauci"),
    term = "T_fauci", inquiry = "ate_fauci", label = "ate_fauci DIM") +
  declare_estimator(Y ~ T_trump, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "ate_trump", label = "ate_trump Lin unweighted") +
  declare_estimator(Y ~ T_fauci, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "fauci"),
    term = "T_fauci", inquiry = "ate_fauci", label = "ate_fauci Lin unweighted") +
  declare_estimator(Y ~ T_trump, .method = lm_robust, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "ate_trump", label = "ate_trump DIM unweighted") +
  declare_estimator(Y ~ T_fauci, .method = lm_robust, se_type = "HC1", subset = Z %in% c("control", "fauci"),
    term = "T_fauci", inquiry = "ate_fauci", label = "ate_fauci DIM unweighted") +
  declare_estimator(Y ~ T_trump, .method = lm_lin, covariates = lin_covariates, weights = weights_trimmed, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "ate_trump", label = "ate_trump Lin trimmed") +
  declare_estimator(Y ~ T_fauci, .method = lm_lin, covariates = lin_covariates, weights = weights_trimmed, se_type = "HC1", subset = Z %in% c("control", "fauci"),
    term = "T_fauci", inquiry = "ate_fauci", label = "ate_fauci Lin trimmed")

# Diagnosis ----
# Vary one axis at a time from the baseline, each under every held model. diagnosands_df drops
# a parameter that a redesign() did not vary, so the defaults are filled after binding.
sims <- as.numeric(Sys.getenv("BK1_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(7500, 14906, 30000))
by_share <- redesign(variation, model = variation_models, share = 0.25)
by_arms <- redesign(variation, model = variation_models, k = 3, share = 1 / 3)

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_share, by_arms) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_remove(estimator, str_c("^", inquiry, " ")),
    n = replace_na(n, 14906),
    share = replace_na(share, 1 / 8),
    k = replace_na(k, 8)
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, k, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

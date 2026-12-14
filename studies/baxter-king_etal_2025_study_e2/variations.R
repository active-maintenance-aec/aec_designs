# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment E-2: variations for a future design ----
# Run from the repository root. Holds five models fixed: ex ante effects of 0, 0.04, and 0.08 on
# every endorsement (in probability of intending to vaccinate), which trace out power, and two ex post
# models with heterogeneous effects, Copula OLS and Forest at rho = 0. The ex post models are the
# ones under which an unweighted estimator fails to target the population: effects vary with party
# ID, which the survey weights correct for, so the unweighted estimators are biased for the weighted
# inquiry there and not under the ex ante models (whose effects are constant across respondents). A
# future study would target one or two endorsements, so the inquiries are the weighted effects of the
# Obama and Trump endorsements against control (the largest and a middling published effect, both
# negative), the paper's inquiries. Each estimator is fit on the two arms its inquiry compares
# (design.R fits the same two arms). The estimators are the weighted Lin and weighted difference in
# means (the paper's) and the same two unweighted, which target the unweighted sample's effect. Varies
# the number of respondents (3,500 to 60,000, around the realized 7,197), the share assigned to control (the other arms split the
# rest), and the number of arms (the as-run nine against three: control, Trump, and Obama). The
# realized respondents are a finite population, so every variation (the original N included)
# resamples rows from the completed schedule with replacement, weights and all. The as-run
# assignment, independent draws over nine arms with equal probabilities, is defined for any N, so the
# baseline variation is the design as run (control share 1/9, nine arms). Blocking is not varied: the
# paper's covariates narrow the SE of an endorsement's effect by 8 to 11 percent (Trump 8.1, Obama 11.3), around the 10 percent line, on the real data (see the page). Writes
# output/variations.csv, each design's cell as it finishes.

source("studies/baxter-king_etal_2025_study_e2/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/baxter-king_etal_2025_study_e2/schedules.R")
print(check_schedules(schedules, output_dir, "^Y_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.04, slope = 0", "Ex ante, effect = 0.08, slope = 0",
  "Copula OLS, rho = 0", "Forest, rho = 0")
stopifnot(all(variation_models %in% names(schedules)))
schedules <- map(schedules[variation_models], \(s) select(s, weights, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot,
  matches("^Y_Z_")))

# The design, with the number of respondents, the control share, and the number of arms as parameters ----
model <- variation_models[1]
n <- 7197
share <- 1 / 9
k <- 9

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ate_obama = weighted.mean(Y_Z_obama - Y_Z_control, weights),
    ate_trump = weighted.mean(Y_Z_trump - Y_Z_control, weights)
  ) +
  declare_assignment(
    Z = simple_ra(N, prob_each = c(share, rep((1 - share) / (k - 1), k - 1)),
      conditions = c("control", "obama", "trump", "trumpfauci", "fauci", "biden", "bidenfauci", "ramos", "james")[seq_len(k)])
  ) +
  declare_measurement(
    Y = reveal_outcomes(Y ~ Z),
    T_obama = as.numeric(Z == "obama"),
    T_trump = as.numeric(Z == "trump")
  ) +
  declare_estimator(Y ~ T_obama, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "obama"),
    term = "T_obama", inquiry = "ate_obama", label = "ate_obama Lin") +
  declare_estimator(Y ~ T_trump, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "ate_trump", label = "ate_trump Lin") +
  declare_estimator(Y ~ T_obama, .method = lm_robust, weights = weights, se_type = "HC1", subset = Z %in% c("control", "obama"),
    term = "T_obama", inquiry = "ate_obama", label = "ate_obama DIM") +
  declare_estimator(Y ~ T_trump, .method = lm_robust, weights = weights, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "ate_trump", label = "ate_trump DIM") +
  declare_estimator(Y ~ T_obama, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "obama"),
    term = "T_obama", inquiry = "ate_obama", label = "ate_obama Lin unweighted") +
  declare_estimator(Y ~ T_trump, .method = lm_lin, covariates = lin_covariates, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "ate_trump", label = "ate_trump Lin unweighted") +
  declare_estimator(Y ~ T_obama, .method = lm_robust, se_type = "HC1", subset = Z %in% c("control", "obama"),
    term = "T_obama", inquiry = "ate_obama", label = "ate_obama DIM unweighted") +
  declare_estimator(Y ~ T_trump, .method = lm_robust, se_type = "HC1", subset = Z %in% c("control", "trump"),
    term = "T_trump", inquiry = "ate_trump", label = "ate_trump DIM unweighted")

# Diagnosis ----
# Vary one axis at a time from the baseline, each under every held model, and write each
# design's diagnosands to output/cells/ as it finishes. diagnosands_df drops a parameter that a
# redesign() did not vary, so the defaults are filled after binding.
sims <- as.numeric(Sys.getenv("BK_E2_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(3500, 7197, 15000, 30000, 60000))
by_share <- redesign(variation, model = variation_models, share = 0.25)
by_arms <- redesign(variation, model = variation_models, k = 3, share = 1 / 3)
all_designs <- c(by_n, by_share, by_arms)
stopifnot(length(all_designs) == length(variation_models) * 7)
models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
# A smoke run (BK_E2_SMOKE names a scratch folder) diagnoses the first and last designs only.
smoke <- Sys.getenv("BK_E2_SMOKE", "") != ""
if (smoke) {
  all_designs <- all_designs[c(1, length(all_designs))]
  output_dir <- Sys.getenv("BK_E2_SMOKE")
}
cell_dir <- file.path(output_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cells <- imap(all_designs, \(design, i) {
  path <- file.path(cell_dir, str_c("variations_", sims, "_", str_pad(i, 3, pad = "0"), ".rds"))
  if (file.exists(path)) return(read_rds(path))
  message(Sys.time(), " design ", i)
  diagnosands_df <- as_tibble(diagnose_design(design, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)
  write_rds(diagnosands_df, path)
  diagnosands_df
})

variations <-
  cells |>
  list_rbind() |>
  mutate(
    method = str_remove(estimator, str_c("^", inquiry, " ")),
    n = replace_na(n, 7197),
    share = replace_na(share, 1 / 9),
    k = replace_na(k, 9),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, k, inquiry, term, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

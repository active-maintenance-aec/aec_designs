# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment I-1: variations for a future design ----
# Run from the repository root. Holds four models fixed: ex ante effects of 0.02 and 0.05 on the
# probability of saying the conversation makes the respondent more likely to get vaccinated (the
# published effect is a point below zero, so the ex ante effects bracket what a follow-up would
# hope to detect), which trace out power, and two ex post models with heterogeneous effects,
# Copula OLS and Forest at rho = 0, whose standard errors check the estimators. Every estimator
# relies on random assignment and on the weights being fixed attributes of the respondents, so
# no model is built to make one fail. The inquiry is the weighted average effect (`ate`); the
# estimators are the paper's weighted Lin and the weighted difference in means. Varies the number
# of respondents (2,000 to 60,000, past the realized size of 8,659) and the share assigned to
# treatment (0.25 against the as-run 0.5). The realized respondents are a finite population, so
# every variation (the original N included) resamples rows from the completed schedule with
# replacement, weights and all. The as-run assignment, simple random assignment at one half, is
# defined for any N. The source of the conversation is not varied (it does not enter the
# estimators). Blocking is not varied: the paper's covariates narrow the standard error of the
# weighted effect on the real data by less than 10 percent (see the page). Writes
# output/variations.csv.

source("studies/baxter-king_etal_2025_study_i1/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/baxter-king_etal_2025_study_i1/schedules.R")
print(check_schedules(schedules, output_dir, "^Y_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0.02, slope = 0", "Ex ante, effect = 0.05, slope = 0", "Copula OLS, rho = 0", "Forest, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, weights, pid_7, race, age, gender, income, education, worried, risk_month, risk_comparative, risk_lifetime, flu_shot,
  matches("^Y_Z_")))

# The design, with the number of respondents and the treated share as parameters ----
model <- variation_models[1]
n <- 8659
share <- 0.5

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ate = weighted.mean(Y_Z_treatment - Y_Z_control, weights)
  ) +
  declare_assignment(Z = simple_ra(N, prob = share, conditions = c("control", "treatment"))) +
  declare_measurement(
    Y = reveal_outcomes(Y ~ Z),
    treat = as.numeric(Z == "treatment")
  ) +
  declare_estimator(Y ~ treat, .method = lm_lin, covariates = lin_covariates, weights = weights, se_type = "HC1",
    term = "treat", inquiry = "ate", label = "ate Lin") +
  declare_estimator(Y ~ treat, .method = lm_robust, weights = weights, se_type = "HC1",
    term = "treat", inquiry = "ate", label = "ate DIM")

# Diagnosis ----
# Vary one axis at a time from the baseline, each under every held model, and write each
# design's diagnosands to output/cells/ as it finishes. diagnosands_df drops a parameter that a
# redesign() did not vary, so the defaults are filled after binding.
sims <- as.numeric(Sys.getenv("BK_I1_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(2000, 4000, 8659, 15000, 30000, 60000))
by_share <- redesign(variation, model = variation_models, share = 0.25)
all_designs <- c(by_n, by_share)
stopifnot(length(all_designs) == length(variation_models) * 6 + length(variation_models))
models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
# A smoke run (BK_I1_SMOKE names a scratch folder) diagnoses the first and last designs only.
smoke <- Sys.getenv("BK_I1_SMOKE", "") != ""
if (smoke) {
  all_designs <- all_designs[c(1, length(all_designs))]
  output_dir <- Sys.getenv("BK_I1_SMOKE")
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
    n = replace_na(n, 8659),
    share = replace_na(share, 0.5),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, inquiry, term, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

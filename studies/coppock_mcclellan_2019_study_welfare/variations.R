# Coppock and McClellan (2019), the welfare wording experiment: variations for a future design ----
# Run from the repository root. The question for a future convenience-sample replication is how
# many respondents it needs to tell its wording effect from a benchmark's, so the variations keep
# the Lucid effects and the differences from the fixed benchmarks (design.R). Five models are held
# fixed: the ex ante effects of 0.613 (the observed Lucid assistance effect, 0.195 below the 2014
# GSS and 0.080 below the 1984 GSS), 0.693 (the 1984 GSS value, a difference of zero against it and
# 0.115 below the 2014 GSS), and 0.808 (the 2014 GSS value), which trace out power and size; the
# zero-effect model, and the copula OLS model at rho = 0, a heterogeneous-effects ex post model that
# checks the standard errors. Both compared estimators rely only on random assignment, so no ex post
# model is chosen to break an assumption. The deposit has no pre-treatment covariate, so blocking
# is not varied. The varied parameters are the number of respondents and the share assigned to the
# "welfare" wording (the control; the other two split the rest equally). The realized respondents
# are a finite population, so every variation (the original N included) resamples respondents from
# the completed schedule with replacement. The as-run assignment, independent draws, is defined for
# any N, so the baseline is the design as run. Each axis is varied from the baseline (N = 3,504,
# share 1/3). Writes output/variations.csv.

source("studies/coppock_mcclellan_2019_study_welfare/data.R")

library(future)
plan(multisession, workers = 4)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/coppock_mcclellan_2019_study_welfare/schedules.R")
# Gate: the rebuilt schedules equal the saved ones before models.csv is joined below.
print(check_schedules(schedules, output_dir, "^Y_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.613, slope = 0", "Ex ante, effect = 0.693, slope = 0",
  "Ex ante, effect = 0.808, slope = 0", "Copula OLS, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, position, matches("^Y_Z_")))
rm(cell_sets)

# The design, with the number of respondents and the control share as parameters ----
model <- variation_models[1]
n <- 3504
share <- 1 / 3
gss84_assistance <- 0.6931429702400257
gss14_assistance <- 0.8082629645532152
mturk_assistance <- 0.6682340647857892
mturk_caring <- 0.7805013156072567

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    lucid_assistance = mean(Y_Z_assistance - Y_Z_welfare, na.rm = TRUE),
    lucid_caring = mean(Y_Z_caring - Y_Z_welfare, na.rm = TRUE),
    diff_assistance_gss84 = mean(Y_Z_assistance - Y_Z_welfare, na.rm = TRUE) - gss84_assistance,
    diff_assistance_gss14 = mean(Y_Z_assistance - Y_Z_welfare, na.rm = TRUE) - gss14_assistance,
    diff_assistance_mturk = mean(Y_Z_assistance - Y_Z_welfare, na.rm = TRUE) - mturk_assistance,
    diff_caring_mturk = mean(Y_Z_caring - Y_Z_welfare, na.rm = TRUE) - mturk_caring
  ) +
  declare_assignment(Z = simple_ra(N, prob_each = c(share, (1 - share) / 2, (1 - share) / 2), conditions = c("welfare", "assistance", "caring"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_measurement(
    Y_gss84 = Y - gss84_assistance * (Z == "assistance"),
    Y_gss14 = Y - gss14_assistance * (Z == "assistance"),
    Y_mturk_assistance = Y - mturk_assistance * (Z == "assistance"),
    Y_mturk_caring = Y - mturk_caring * (Z == "caring")
  ) +
  declare_estimator(Y ~ Z, .method = lm_robust, se_type = "HC2",
    term = c("Zassistance", "Zcaring"), inquiry = c("lucid_assistance", "lucid_caring"), label = "Lucid, DIM") +
  declare_estimator(Y_gss84 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zassistance", inquiry = "diff_assistance_gss84", label = "GSS 1984, DIM") +
  declare_estimator(Y_gss14 ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zassistance", inquiry = "diff_assistance_gss14", label = "GSS 2014, DIM") +
  declare_estimator(Y_mturk_assistance ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zassistance", inquiry = "diff_assistance_mturk", label = "MTurk assistance, DIM") +
  declare_estimator(Y_mturk_caring ~ Z, .method = lm_robust, se_type = "HC2",
    term = "Zcaring", inquiry = "diff_caring_mturk", label = "MTurk caring, DIM") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ position, se_type = "HC2",
    term = c("Zassistance", "Zcaring"), inquiry = c("lucid_assistance", "lucid_caring"), label = "Lucid, Lin") +
  declare_estimator(Y_gss84 ~ Z, .method = lm_lin, covariates = ~ position, se_type = "HC2",
    term = "Zassistance", inquiry = "diff_assistance_gss84", label = "GSS 1984, Lin") +
  declare_estimator(Y_gss14 ~ Z, .method = lm_lin, covariates = ~ position, se_type = "HC2",
    term = "Zassistance", inquiry = "diff_assistance_gss14", label = "GSS 2014, Lin") +
  declare_estimator(Y_mturk_assistance ~ Z, .method = lm_lin, covariates = ~ position, se_type = "HC2",
    term = "Zassistance", inquiry = "diff_assistance_mturk", label = "MTurk assistance, Lin") +
  declare_estimator(Y_mturk_caring ~ Z, .method = lm_lin, covariates = ~ position, se_type = "HC2",
    term = "Zcaring", inquiry = "diff_caring_mturk", label = "MTurk caring, Lin")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CM19_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(500, 1000, 2000, 3504, 7000, 14000))
by_share <- redesign(variation, model = variation_models, share = c(0.2, 0.5))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_share) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_extract(estimator, "[A-Za-z]+$"),
    n = replace_na(n, 3504),
    share = replace_na(share, 1 / 3)
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, estimator, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage)
stopifnot(nrow(variations) == 5 * (6 + 2) * 12)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

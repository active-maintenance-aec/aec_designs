# Coppock and McClellan (2019), the Asian disease experiment: variations for a future design ----
# Run from the repository root. The question for a future replication is how many respondents it
# needs to detect a framing effect smaller than the 0.239 this one found. Four models are held
# fixed: the ex ante effects of 0.05 and 0.1, which trace out power, the zero-effect ex ante model,
# which traces out size, and the copula OLS model at rho = 0, a heterogeneous-effects ex post model
# that checks the standard errors. Both compared estimators (the published regression and Lin's
# adjustment for five demographics) rely only on random assignment, so no ex post model is chosen
# to break an assumption. The varied parameters are the number of respondents and the share given
# the mortality frame. Blocking is not varied: the demographics predict the answer weakly
# (diagnose.R shows Lin's adjustment gaining little), so blocking on them would gain no more. The
# realized respondents are a finite population, so every variation (the original N included)
# resamples respondents from the completed schedule with replacement. The as-run assignment,
# independent draws, is defined for any N, so the baseline is the design as run. Each axis is
# varied from the baseline (N = 1,813, share 0.5). Writes output/variations.csv. With
# CM19_RECHECK=1 it reruns the zero-effect model over the sample sizes at 2,000 simulations and
# writes output/variations_size_recheck.csv: a cell whose coverage falls below nominal in 500
# simulations is rerun with 2,000 before it is reported as a failure.

source("studies/coppock_mcclellan_2019_study_asian_disease/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/coppock_mcclellan_2019_study_asian_disease/schedules.R")
# Gate: the rebuilt schedules equal the saved ones before models.csv is joined below.
print(check_schedules(schedules, output_dir, "^Y_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.05, slope = 0", "Ex ante, effect = 0.1, slope = 0", "Copula OLS, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, all_of(covariates), matches("^Y_Z_")))
rm(cell_sets)

# The design, with the number of respondents and the mortality-frame share as parameters ----
model <- variation_models[1]
n <- 1813
share <- 0.5

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(ATE = mean(Y_Z_mortality - Y_Z_control)) +
  declare_assignment(Z = simple_ra(N, prob_each = c(1 - share, share), conditions = c("control", "mortality"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_estimator(Y ~ Z, .method = lm_robust, se_type = "HC2", term = "Zmortality", inquiry = "ATE", label = "ATE DIM") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ female_imp + age01_imp + education01_7_imp + income01_imp + ideology01_imp,
    se_type = "HC2", term = "Zmortality", inquiry = "ATE", label = "ATE Lin")

# Diagnosis ----
recheck <- Sys.getenv("CM19_RECHECK") == "1"
sims <- if (recheck) 2000 else as.numeric(Sys.getenv("CM19_SIMS", "500"))
by_n <- redesign(variation, model = if (recheck) variation_models[1] else variation_models, n = c(500, 1000, 1813, 3000, 5000, 8000))
by_share <- redesign(variation, model = if (recheck) variation_models[1] else variation_models, share = c(0.3, 0.7))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_share) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_extract(estimator, "[A-Za-z]+$"),
    n = replace_na(n, 1813),
    share = replace_na(share, 0.5),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share, estimator, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
stopifnot(nrow(variations) == (if (recheck) 1 else 4) * (6 + 2) * 2)
write_csv(variations, file.path(output_dir, if (recheck) "variations_size_recheck.csv" else "variations.csv"))
print(variations, n = Inf, width = Inf)

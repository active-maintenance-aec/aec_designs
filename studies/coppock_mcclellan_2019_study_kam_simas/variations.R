# Coppock and McClellan (2019), the Kam and Simas experiment: variations for a future design ----
# Run from the repository root. Two questions for a future replication: how many respondents it
# needs to detect an average framing effect smaller than the 0.346 this one found, and how many
# it needs to detect that the effect depends on risk acceptance, the paper's other interest. The
# models held fixed are the ex ante effects of 0.05 and 0.1 with no interaction, which trace out
# power for the average effect, the zero-effect ex ante model, which traces out size for both
# inquiries, three study-specific ex ante models with an average effect of 0.35 and an effect that
# changes by -0.1, -0.2, and -0.4 across the range of risk acceptance (they trace out power for the
# interaction), and the copula OLS model at rho = 0, a heterogeneous-effects ex post model that
# checks the standard errors. Every compared estimator relies only on random assignment, so no ex
# post model is chosen to break an assumption. The varied parameters are the number of respondents
# and the share given the mortality frame. The realized respondents are a finite population, so
# every variation (the original N included) resamples respondents from the completed schedule with
# replacement; risk acceptance is resampled with them, so its distribution is the observed one.
# The as-run assignment, independent draws, is defined for any N, so the baseline is the design as
# run. Each axis is varied from the baseline (N = 1,629, share 0.5). Blocking on risk acceptance
# is not varied (it is the moderator, and the published estimators already adjust for it).
# Writes output/variations.csv. With CM19_RECHECK=1 it reruns the zero-effect model over the sample
# sizes at 2,000 simulations and writes output/variations_size_recheck.csv: a cell whose coverage
# falls below nominal in 500 simulations is rerun with 2,000 before it is reported as a failure.

source("studies/coppock_mcclellan_2019_study_kam_simas/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/coppock_mcclellan_2019_study_kam_simas/schedules.R")
# Gate: the rebuilt schedules equal the saved ones before models.csv is joined below.
print(check_schedules(schedules, output_dir, "^Y_Z_"))

# Models, trimmed to the columns the design reads ----
variation_models <- c("Ex ante, effect = 0, slope = 0", "Ex ante, effect = 0.05, slope = 0", "Ex ante, effect = 0.1, slope = 0",
  "Ex ante, effect = 0.35, interaction = -0.1", "Ex ante, effect = 0.35, interaction = -0.2", "Ex ante, effect = 0.35, interaction = -0.4",
  "Copula OLS, rho = 0")
schedules <- map(schedules[variation_models], \(s) select(s, all_of(covariates), matches("^Y_Z_")))
rm(cell_sets)

# The design, with the number of respondents and the mortality-frame share as parameters ----
model <- variation_models[1]
n <- 1629
share <- 0.5

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    ATE = mean(Y_Z_mortality - Y_Z_control),
    interaction = cov(Y_Z_mortality - Y_Z_control, ramean) / var(ramean)
  ) +
  declare_assignment(Z = simple_ra(N, prob_each = c(1 - share, share), conditions = c("control", "mortality"))) +
  declare_measurement(Y = reveal_outcomes(Y ~ Z)) +
  declare_estimator(Y ~ Z, .method = lm_robust, se_type = "HC2", term = "Zmortality", inquiry = "ATE", label = "ATE DIM") +
  declare_estimator(Y ~ Z + ramean, .method = lm_robust, se_type = "HC2", term = "Zmortality", inquiry = "ATE", label = "ATE Base") +
  declare_estimator(Y ~ Z, .method = lm_lin, covariates = ~ ramean + female_imp + age01_imp + education01_7_imp + income01_imp + ideology01_imp,
    se_type = "HC2", term = "Zmortality", inquiry = "ATE", label = "ATE Lin") +
  declare_estimator(Y ~ Z * ramean, .method = lm_robust, se_type = "HC2", term = "Zmortality:ramean", inquiry = "interaction", label = "interaction Published") +
  declare_estimator(Y ~ Z * ramean + female_imp + age01_imp + education01_7_imp + income01_imp + ideology01_imp,
    .method = lm_robust, se_type = "HC2", term = "Zmortality:ramean", inquiry = "interaction", label = "interaction Adjusted")

# Diagnosis ----
recheck <- Sys.getenv("CM19_RECHECK") == "1"
sims <- if (recheck) 2000 else as.numeric(Sys.getenv("CM19_SIMS", "500"))
held <- if (recheck) variation_models[1] else variation_models
by_n <- redesign(variation, model = held, n = c(500, 1000, 1629, 3000, 6000, 12000, 25000))
by_share <- redesign(variation, model = held, share = c(0.3, 0.7))

models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  list(by_n, by_share) |>
  map(\(designs) as_tibble(diagnose_design(designs, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)) |>
  list_rbind() |>
  mutate(
    method = str_extract(estimator, "[A-Za-z]+$"),
    n = replace_na(n, 1629),
    share = replace_na(share, 0.5),
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope, interaction), by = "model") |>
  select(model, family, rho, effect, slope, interaction, n, share, estimator, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
stopifnot(nrow(variations) == (if (recheck) 1 else length(variation_models)) * (7 + 2) * 5)
write_csv(variations, file.path(output_dir, if (recheck) "variations_size_recheck.csv" else "variations.csv"))
print(variations, n = Inf, width = Inf)

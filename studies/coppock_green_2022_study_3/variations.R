# Coppock and Green (2022), Study 3: variations for a future design ----
# Run from the repository root. A follow-up would run the inequality information on one new Lucid
# sample and ask how large it must be and whether the pure control earns its place, so the inquiries
# kept are the information's effect on the manipulation check and on economic system justification in
# the replication's design, and the schedules keep only the replication sample (1,187 respondents).
# The pure control's own effect is answered only by a design that has the arm, so it is not varied.
# Holds five models fixed: ex ante effects of 0.1, 0.2, and 0.3 control standard deviations on both
# outcomes (positive on the manipulation check, negative on justification), which trace out power; the
# constant effect at the observed difference on both; and Copula OLS at rho = 0, a heterogeneous-effects
# model that checks the standard errors. Both compared estimators (the published lm_robust difference
# in means and Lin's adjustment for party identification, sex, education, and age) rely only on random
# assignment, so no ex post model is chosen to break an assumption. Each is fit on the control and
# information arms (design.R fits every arm of the sample). Varies the number of respondents (500 to
# 10,000) and the allocation (the control share and the pure control share), each from the baseline (1,187
# respondents; control 343/1,187, pure control 406/1,187, information 438/1,187). The realized
# respondents are a finite population, so every variation (the realized N included) resamples rows from
# the completed schedule with replacement, and rows without an outcome come along (146 of 1,187 have no
# manipulation check). The as-run assignment, independent draws, is defined for any N, so the baseline is
# the design as run. Untested: a pre-treatment measure of either outcome, blocking (Lin's adjustment,
# which uses the same covariates, is the check on whether they predict the outcomes), and the original
# sample's two-arm complete assignment. Writes output/variations.csv.

source("studies/coppock_green_2022_study_3/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_green_2022_study_3/schedules.R")
print(check_schedules(schedules, output_dir, "^(manip_Z_|esj_Z_|tau)"))

# Models, trimmed to the columns the design reads ----
variation_models <- c(
  "Ex ante, effect = 0.1, slope = 0", "Ex ante, effect = 0.2, slope = 0", "Ex ante, effect = 0.3, slope = 0",
  "Constant, observed DIM", "Copula OLS, rho = 0"
)
schedules <- map(schedules[variation_models], \(s) {
  filter(s, sample == "replication") |>
    select(all_of(covariates), starts_with("manip_Z_"), starts_with("esj_Z_"), tau_manip, tau_esj)
})
rm(sample_sets, dat)

# The design, with the number of respondents and the control and pure control shares as parameters ----
model <- variation_models[2]
n <- 1187
share_control <- 343 / 1187
share_pure <- 406 / 1187

variation <-
  declare_model(data = schedules[[model]], N = n, handler = resample_data) +
  declare_inquiry(
    replication_manip = mean(tau_manip, na.rm = TRUE),
    replication_esj = mean(tau_esj, na.rm = TRUE)
  ) +
  declare_assignment(Z = simple_ra(N, prob_each = c(share_control, 1 - share_control - share_pure, share_pure),
    conditions = c("control", "treatment", "pure_control"))) +
  declare_measurement(
    manip = reveal_outcomes(manip ~ Z),
    esj = reveal_outcomes(esj ~ Z)
  ) +
  declare_estimator(manip ~ Z, .method = lm_robust, subset = Z != "pure_control", term = "Ztreatment",
    inquiry = "replication_manip", label = "replication_manip DIM") +
  declare_estimator(esj ~ Z, .method = lm_robust, subset = Z != "pure_control", term = "Ztreatment",
    inquiry = "replication_esj", label = "replication_esj DIM") +
  declare_estimator(manip ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = Z != "pure_control",
    term = "Ztreatment", inquiry = "replication_manip", label = "replication_manip Lin") +
  declare_estimator(esj ~ Z, .method = lm_lin, covariates = ~ pid_7 + female + educ_5 + age_5, subset = Z != "pure_control",
    term = "Ztreatment", inquiry = "replication_esj", label = "replication_esj Lin")

# Diagnosis ----
# Each allocation is its own redesign(), so the control and pure control shares do not cross.
sims <- as.numeric(Sys.getenv("CG22_SIMS", "500"))
by_n <- redesign(variation, model = variation_models, n = c(500, 1000, 1187, 2400, 5000, 10000))
by_allocation <- list(
  redesign(variation, model = variation_models, share_control = 0.5, share_pure = 0),
  redesign(variation, model = variation_models, share_control = 0.4, share_pure = 0),
  redesign(variation, model = variation_models, share_control = 0.4, share_pure = 0.2),
  redesign(variation, model = variation_models, share_control = 0.3, share_pure = 0.4)
) |> list_flatten()
all_designs <- c(by_n, by_allocation)
stopifnot(length(all_designs) == 5 * 6 + 5 * 4)

cell_dir <- file.path(output_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cells <- imap(unname(all_designs), \(design, i) {
  path <- file.path(cell_dir, str_c("variations_", sims, "_", str_pad(i, 3, pad = "0"), ".rds"))
  if (file.exists(path)) return(read_rds(path))
  message(Sys.time(), " design ", i, " of ", length(all_designs))
  diagnosands_df <- as_tibble(diagnose_design(design, sims = sims, bootstrap_sims = FALSE)$diagnosands_df)
  write_rds(diagnosands_df, path)
  diagnosands_df
})

# The model's parameters are columns joined from models.csv, so a page never parses a model label ----
models <- read_csv(file.path(output_dir, "models.csv"), show_col_types = FALSE)
variations <-
  cells |>
  list_rbind() |>
  bind_rows(tibble(n = numeric(), share_control = numeric(), share_pure = numeric())) |>
  mutate(
    method = str_extract(estimator, "[A-Za-z]+$"),
    n = replace_na(n, 1187),
    share_control = replace_na(share_control, 343 / 1187),
    share_pure = replace_na(share_pure, 406 / 1187),
    share_treatment = 1 - share_control - share_pure,
    sims = sims
  ) |>
  left_join(select(models, model = design, family, rho, effect, slope), by = "model") |>
  select(model, family, rho, effect, slope, n, share_control, share_pure, share_treatment, inquiry, method, mean_estimand, bias, sd_estimate, rmse, power, coverage, sims)
stopifnot(nrow(variations) == 5 * (6 + 4) * 4)
write_csv(variations, file.path(output_dir, "variations.csv"))
print(variations, n = Inf, width = Inf)

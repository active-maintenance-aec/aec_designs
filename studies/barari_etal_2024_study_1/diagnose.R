# Barari, Coppock, Graham, and Padgett (2024), Study 1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv and output/support_check.csv.

source("studies/barari_etal_2024_study_1/data.R")

library(future)
plan(multisession, workers = 8)

source("studies/barari_etal_2024_study_1/schedules.R")

# Diagnosis ----
source("studies/barari_etal_2024_study_1/design.R")
sims <- as.numeric(Sys.getenv("BARARI_SIMS", "500"))
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "_Z_(counterfactual|change)$")
print(diagnosands, n = Inf, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# Table 2 reports each arm's weighted mean reported effect (counterfactual format: the
# difference of its two answers; change format: more likely minus less likely) with an HC2
# standard error from lm_robust(value ~ 1). The declared estimator is the weighted difference
# in means, so its estimate is the change-format mean minus the counterfactual-format mean,
# and its standard error is the two arms' standard errors added in quadrature.
table_2 <-
  read_csv("~/git_projects/active_maintenance/barari_etal_2024/maintained/output/table_2_avg_effect_by_primary.csv", show_col_types = FALSE) |>
  mutate(
    outcome = if_else(str_detect(Topic, "mishandled"), "docs", "vote"),
    group = str_to_lower(Party),
    inquiry = str_c(outcome, "_", group),
    published_change = round(change_diff, 1),
    published_counterfactual = round(cf_diff, 1),
    published_contrast = round(change_diff - cf_diff, 1),
    published_contrast_se = round(sqrt(change_se^2 + cf_se^2), 1)
  ) |>
  select(inquiry, published_change, published_counterfactual, published_contrast, published_contrast_se)

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat))
declared <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(method = str_extract(estimator, "[A-Za-z]+$")) |>
  select(inquiry, method, estimate, std.error) |>
  pivot_wider(names_from = method, values_from = c(estimate, std.error), names_glue = "{method}_{.value}")

real_data_check <-
  table_2 |>
  left_join(declared, by = "inquiry") |>
  mutate(
    declared_contrast = round(100 * DIM_estimate, 1),
    declared_contrast_se = round(100 * DIM_std.error, 1),
    reproduces = declared_contrast == published_contrast & declared_contrast_se == published_contrast_se,
    lin_contrast = round(100 * Lin_estimate, 1),
    lin_contrast_se = round(100 * Lin_std.error, 1)
  ) |>
  select(inquiry, published_change, published_counterfactual, published_contrast, declared_contrast, published_contrast_se, declared_contrast_se, reproduces, lin_contrast, lin_contrast_se)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, width = Inf)

# Within each arm, the declared sample reproduces Table 2's arm means and standard errors ----
arm_check <-
  dat |>
  pivot_longer(c(docs, vote), names_to = "outcome", values_to = "value") |>
  filter(!is.na(value)) |>
  summarize(
    fit = list(lm_robust(value ~ 1, weights = weight)),
    .by = c(outcome, primary_party, Z)
  ) |>
  mutate(estimate = map_dbl(fit, \(f) 100 * coef(f)), std_error = map_dbl(fit, \(f) 100 * f$std.error), n = map_dbl(fit, "nobs")) |>
  select(-fit)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check, n = Inf)

# Support: how many potential outcomes fall outside [-1, 1], and how many change-format outcomes are not -1, 0, or 1 ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, c("docs", "vote"), "Z", support, weights = "weight")
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

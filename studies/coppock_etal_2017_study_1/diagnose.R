# Coppock, Gerber, Green, and Kern (2017), Study 1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, arm_check.csv, support_check.csv, fidelity_check.csv, and bounds_summary.csv.

source("studies/coppock_etal_2017_study_1/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/coppock_etal_2017_study_1/schedules.R")

# Diagnosis ----
source("studies/coppock_etal_2017_study_1/design.R")
sims <- as.numeric(Sys.getenv("COPPOCK_ETAL_SIMS", "500"))
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^Y_Z_(moderate|polarized)$")
print(diagnosands, n = Inf, width = Inf)

# Real data: the declared estimators on the observed data ----
# The deposit's own estimators (attrition::estimator_ev and estimator_ds, run by
# maintained/table_3_bounds_main.R) give Table 3. The declared steps
# from the estimators on are applied to the real data.
published <-
  read_csv("~/git_projects/active_maintenance/coppock_etal_2017/maintained/output/table_3_bounds_main.csv", show_col_types = FALSE) |>
  pivot_longer(-quantity, names_to = "column", values_to = "published") |>
  mutate(estimator = c(no_ds = "Bounds, no DS", ds = "Bounds + DS", ds_pid = "Bounds + DS + party")[str_replace(column, "ds_ps", "ds_pid")])

real <- reduce(unclass(design)[7:length(design)], `+`, .init = declare_model(data = dat))
declared <-
  draw_estimates(real) |>
  as_tibble() |>
  select(estimator, conf.low, conf.high, estimate_lower, estimate_upper, std.error_lower, std.error_upper, estimate, std.error)

bounds_check <-
  declared |>
  filter(str_detect(estimator, "^Bounds")) |>
  transmute(
    estimator,
    `95% CI Lower Bound` = conf.low, `95% CI Upper Bound` = conf.high,
    `Worst-Case Bound: Low Estimate` = estimate_lower, `Worst-Case Bound: High Estimate` = estimate_upper,
    `Variance of Low Estimate` = std.error_lower^2, `Variance of High Estimate` = std.error_upper^2
  ) |>
  pivot_longer(-estimator, names_to = "quantity", values_to = "declared") |>
  left_join(select(published, estimator, quantity, published), by = c("estimator", "quantity"))
real_data_check <-
  bounds_check |>
  mutate(reproduces = round(declared, 4) == round(published, 4))
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf)

# Table 1's counts: the declared sample by arm ----
arm_check <-
  dat |>
  summarize(n = n(), responded = sum(R1), did_not_respond = sum(1 - R1), invited = sum(Attempt), responded_to_invitation = sum(R2), .by = Z) |>
  left_join(read_csv("~/git_projects/active_maintenance/coppock_etal_2017/maintained/output/table_1_attrition.csv", show_col_types = FALSE) |>
    mutate(Z = str_to_lower(condition)) |>
    select(Z, published_n = n_initial, published_responded = responded, published_invited = invited, published_responded_to_invitation = responded_to_invitation),
    by = "Z")
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check)

# Support: how many potential outcomes fall outside [0, 6] ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# The bounds under every model: the identification region and the confidence interval ----
# Per model and estimator, the mean estimand and the mean width of the identification region and
# of the 95 percent interval, how often the region contains the estimand, and how often the
# interval is missing (the poststratified variance needs two double sampled responders per
# arm and stratum). Means are over the simulations where the estimator returned a value.
bounds_summary <-
  as_tibble(readRDS(file.path(output_dir, "diagnosis.rds"))$simulations_df) |>
  mutate(design = model) |>
  summarize(
    estimand = mean(estimand),
    region_low = mean(estimate_lower, na.rm = TRUE), region_high = mean(estimate_upper, na.rm = TRUE),
    ci_low = mean(conf.low, na.rm = TRUE), ci_high = mean(conf.high, na.rm = TRUE),
    region_width = mean(estimate_upper - estimate_lower, na.rm = TRUE), ci_width = mean(conf.high - conf.low, na.rm = TRUE),
    region_covers = mean(estimand >= estimate_lower & estimand <= estimate_upper, na.rm = TRUE),
    ci_missing = mean(is.na(conf.low)),
    .by = c(design, estimator)
  ) |>
  filter(str_detect(estimator, "^Bounds"))
write_csv(bounds_summary, file.path(output_dir, "bounds_summary.csv"))
print(bounds_summary, n = Inf, width = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, mutate(dat, Y = y_obs), "Y", "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

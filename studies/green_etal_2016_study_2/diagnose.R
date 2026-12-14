# Green et al. (2016), Experiment 2: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, assignment_check.csv, arm_check.csv, support_check.csv, and fidelity_check.csv.

source("studies/green_etal_2016_study_2/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/green_etal_2016_study_2/schedules.R")

# Real data: the declared estimators on the observed data ----
# Table 4's two columns (maintained/table_4_exp2_share.R): the weighted regression of Sheehan's
# 2013 primary vote share on the conditions, without (Model 1) and with (Model 2) the registered Democrats and the
# 2009 and 2005 Jennings shares, HC2 standard errors, on the 69 analysed districts. The declared
# estimator steps run on `dat`, whose arms and weights are the deposit's.
source("studies/green_etal_2016_study_2/design.R")
published <-
  read_csv("~/git_projects/active_maintenance/green_etal_2016/maintained/output/table_4_exp2_share.csv", show_col_types = FALSE) |>
  filter(term != "(Intercept)") |>
  transmute(
    estimator = c(M1 = "IPW", M2 = "IPW covariates")[model],
    term = str_replace(term, "^condition_factor", "arm"),
    published_estimate = estimate, published_se = std.error, published_df = df
  )
estimator_steps <- keep(unclass(design), \(step) identical(attr(step, "step_type"), "estimator"))
real <- reduce(estimator_steps, `+`, .init = declare_model(data = dat))
real_data_check <-
  draw_estimates(real) |>
  as_tibble() |>
  select(estimator, term, inquiry, declared_estimate = estimate, declared_se = std.error, declared_df = df) |>
  left_join(published, by = c("estimator", "term")) |>
  mutate(
    estimate_difference = declared_estimate - published_estimate,
    se_difference = declared_se - published_se,
    reproduces = abs(estimate_difference) < 1e-8 & abs(se_difference) < 1e-8 & declared_df == published_df
  )
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)
stopifnot(all(filter(real_data_check, !is.na(published_estimate))$reproduces), sum(!is.na(real_data_check$published_estimate)) == 4)

write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Fit: the regressions' R-squared and the scale of the ex ante effects ----
# The R-squared values are Table 4's (r2_m1 and r2_m2 of the maintained output); the scale is the SD of the
# observed control districts' vote share, the unit of every ex ante effect.
published_fit <- read_csv("~/git_projects/active_maintenance/green_etal_2016/maintained/output/table_4_exp2_share.csv", show_col_types = FALSE)
analysed_rows <- filter(dat, in_study == 1)
fit_check <- tibble(
  r2_without_covariates = lm_robust(share ~ arm, weights = weights, data = analysed_rows, se_type = "HC2")$r.squared,
  r2_with_covariates = lm_robust(share ~ arm + registereddems + jenningsvoteshare09 + jenningsvoteshare05, weights = weights, data = analysed_rows, se_type = "HC2")$r.squared,
  published_r2_without_covariates = published_fit$r2_m1[1], published_r2_with_covariates = published_fit$r2_m2[1],
  control_sd = control_sd[["share"]], control_districts = sum(analysed_rows$arm == "Control")
)
write_csv(fit_check, file.path(output_dir, "fit_check.csv"))
print(fit_check, width = Inf)

# Diagnosis ----
sims <- as.numeric(Sys.getenv("GREEN2_SIMS", "500"))
diagnosands <- diagnose_model_set(NULL, schedules, models, output_dir, sims = sims, po_pattern = "^share_arm_(Control|Treated|Adjacent)$",
  design_file = "studies/green_etal_2016_study_2/design.R")
print(diagnosands, n = Inf, width = Inf)

# Arms: the declared sample against Table 2 ----
arm_check <-
  dat |>
  filter(in_study == 1) |>
  count(arm) |>
  pivot_wider(names_from = arm, values_from = n) |>
  mutate(total = Control + Treated + Adjacent) |>
  bind_cols(read_csv("~/git_projects/active_maintenance/green_etal_2016/maintained/output/table_2_ns.csv", show_col_types = FALSE) |>
    filter(study == "Experiment 2") |>
    select(published_control = Control, published_treated = Treated, published_adjacent = Adjacent, published_total = Total))
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check)

# Support: potential outcomes off their support ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each condition's imputed potential outcomes against its observed outcomes ----
# The conditions' probabilities differ by district, so the conditions are not random samples of one
# population and the comparison is rough; it is on the 69 analysed districts.
fidelity_check <-
  check_fidelity(map(schedules, \(s) filter(s, in_study == 1)), analysed, outcomes, "arm", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

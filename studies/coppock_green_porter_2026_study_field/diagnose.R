# Coppock, Green, and Porter (2026), field experiment: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/arm_check.csv, output/support_check.csv, and output/fidelity_check.csv.

source("studies/coppock_green_porter_2026_study_field/data.R")

library(future)
plan(multisession, workers = 4)

source("studies/coppock_green_porter_2026_study_field/schedules.R")
print(attr(household_base, "changed"))

# Diagnosis ----
# 18 schedules of 30,225 rows exported with every design exceed future.globals.maxSize, so each
# model is diagnosed alone, with only its own schedule in scope (diagnose_each() in R/model_set.R).
sims <- as.numeric(Sys.getenv("CGP26_SIMS", "500"))
diagnosands <- diagnose_model_set(NULL, schedules, models, output_dir, sims = sims, po_pattern = "_Z_(control|treatment)$",
  design_file = "studies/coppock_green_porter_2026_study_field/design.R")
print(diagnosands, n = Inf, width = Inf)

source("studies/coppock_green_porter_2026_study_field/design.R")

# Real data: the declared estimators on the observed outcomes ----
# The pooled, all-party rows of Figure 1 (party and organization as covariates) and of Figure B.6
# (block fixed effects), both household-clustered with Stata standard errors.
maintained <- "~/git_projects/active_maintenance/coppock_green_porter_2026/maintained/output"
outcome_names <- c(pid_7_rev_post = "party_id", partisan_evaluation_index_post = "evaluation", partisan_identification_index_post = "identification")
published <-
  bind_rows(
    read_csv(file.path(maintained, "estimates_field_experiment.csv"), show_col_types = FALSE) |> mutate(method = "Published"),
    read_csv(file.path(maintained, "estimates_field_experiment_block_fe.csv"), show_col_types = FALSE) |> mutate(method = "Block FE")
  ) |>
  filter(org == "Pooled", party == "Overall") |>
  transmute(estimator = str_c(method, " ", outcome_names[outcome]), published_estimate = estimate, published_se = std.error, published_df = df)

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat))
real_data_check <-
  draw_estimates(real) |>
  as_tibble() |>
  select(estimator, declared_estimate = estimate, declared_se = std.error, declared_df = df) |>
  left_join(published, by = "estimator") |>
  mutate(reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# Arms: the declared sample against the deposit ----
arm_check <-
  dat |>
  summarize(people = n(), households = n_distinct(hhid_anon), blocks = n_distinct(blocks), answered = sum(!is.na(party_id)), .by = c(org, Z)) |>
  arrange(org, Z)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check)

# Support: potential outcomes off their support ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, outcomes, "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

# Coppock and Green (2022), Study 2: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/real_data_extra.csv, output/arm_check.csv,
# output/assignment_check.csv, output/support_check.csv, and output/fidelity_check.csv.

source("studies/coppock_green_2022_study_2/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_green_2022_study_2/schedules.R")

# Diagnosis ----
source("studies/coppock_green_2022_study_2/design.R")
sims <- as.numeric(Sys.getenv("CG22_SIMS", "500"))
diagnosands <- diagnose_model_set(redesign(design, model = names(schedules)), schedules, models, output_dir, sims = sims,
  po_pattern = "_Z_")
diagnosands <- mutate(diagnosands, sims = sims)
write_csv(diagnosands, file.path(output_dir, "diagnosands.csv"))
print(diagnosands, n = 40, width = Inf)
print(count(diagnosands, design, name = "estimators"), n = Inf)

# Real data: the declared estimators on the observed outcomes ----
# Table 2 (maintained table_2_employment_discrimination.csv): lm_robust (HC2) of each outcome on the
# religious exemption wording within a sample; the control mean is the same fit's constant.
table_2 <-
  read_csv("~/git_projects/active_maintenance/coppock_green_2022/maintained/output/table_2_employment_discrimination.csv", show_col_types = FALSE) |>
  mutate(
    outcome = c("Employers" = "employers", "Local Officials" = "officials", "SSM Amend" = "ssm_amend", "Prayer" = "prayer", "Prayer Amend" = "prayer_amend")[outcome],
    inquiry = str_c(str_to_lower(sample), "_", outcome)
  )
published <-
  table_2 |>
  filter(term == "Religious exemption") |>
  transmute(inquiry, published_estimate = estimate, published_se = std.error, published_n = n)
published_control <- table_2 |> filter(term == "Constant (control mean)") |> transmute(inquiry, published_control_mean = estimate)
real <- reduce(unclass(design)[5:29], `+`, .init = declare_model(data = dat))
real_estimates <- draw_estimates(real) |> as_tibble()
cells_real <-
  map(outcomes, \(o) {
    dat |>
      filter(!is.na(.data[[o]])) |>
      summarize(declared_n = n(), control_mean = mean(.data[[o]][Z == "control"]), .by = sample) |>
      mutate(inquiry = str_c(sample, "_", o))
  }) |>
  list_rbind()
real_data_check <-
  real_estimates |>
  filter(str_detect(estimator, " DIM$"), !str_starts(inquiry, "diff_")) |>
  left_join(published, by = "inquiry") |>
  left_join(published_control, by = "inquiry") |>
  left_join(select(cells_real, inquiry, declared_n, control_mean), by = "inquiry") |>
  mutate(reproduces = abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8 &
    abs(control_mean - published_control_mean) < 1e-8 & declared_n == published_n) |>
  select(inquiry, published_estimate, declared_estimate = estimate, published_se, declared_se = std.error, published_n, declared_n, reproduces)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# Not in the paper: the Lin estimates and the cross-sample differences on the real data ----
real_data_extra <-
  real_estimates |>
  filter(!(str_detect(estimator, " DIM$") & !str_starts(inquiry, "diff_"))) |>
  select(estimator, inquiry, estimate, std.error)
write_csv(real_data_extra, file.path(output_dir, "real_data_extra.csv"))
print(real_data_extra, n = Inf)

# Arms and the declared samples against the paper's counts ----
arm_check <-
  dat |>
  summarize(rows = n(), across(all_of(outcomes), \(x) sum(!is.na(x)), .names = "answered_{.col}"), .by = c(sample, Z)) |>
  arrange(sample, Z)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check, n = Inf)

# The assignment procedure, decided from the realized arm sizes ----
source("R/assignment.R")
assignment_counts <- dat |> count(sample, Z, name = "n") |> mutate(prob = 0.5, block = as.character(sample))
assignment_check <- bind_rows(
  assignment_procedure(assignment_counts) |> mutate(sample = "both, one block per sample"),
  assignment_procedure(filter(assignment_counts, sample == "original")) |> mutate(sample = "original"),
  assignment_procedure(filter(assignment_counts, sample == "replication")) |> mutate(sample = "replication")
)
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Support: potential outcomes off their support ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes, within sample ----
fidelity_check <- check_fidelity(schedules, dat, outcomes, "Z", support, strata = "sample")
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = 40, width = Inf)

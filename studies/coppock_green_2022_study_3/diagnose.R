# Coppock and Green (2022), Study 3: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/real_data_extra.csv, output/arm_check.csv,
# output/assignment_check.csv, output/support_check.csv, and output/fidelity_check.csv. The real-data
# check runs first, so a masked column or a wrong term fails before the long run.

source("studies/coppock_green_2022_study_3/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_green_2022_study_3/schedules.R")
source("studies/coppock_green_2022_study_3/design.R")

# Real data: the declared estimators on the observed outcomes ----
# Table 3 (maintained table_3_inequality.csv): lm_robust (HC2) of each outcome on the arm within a
# sample, control as the reference; the control mean is the same fit's constant, and N is the
# regression sample size.
table_3 <-
  read_csv("~/git_projects/active_maintenance/coppock_green_2022/maintained/output/table_3_inequality.csv", show_col_types = FALSE) |>
  mutate(
    outcome = c("Belief in Inequality (Binary)" = "manip", "Econ. System Justification (Standard Units)" = "esj")[outcome],
    inquiry = case_when(
      term == "Pure control" ~ str_c("pure_", outcome),
      .default = str_c(str_to_lower(sample), "_", outcome)
    )
  )
published <-
  table_3 |>
  filter(term != "Constant (control mean)") |>
  transmute(inquiry, published_estimate = estimate, published_se = std.error, published_n = n)
published_control <-
  table_3 |>
  filter(term == "Constant (control mean)") |>
  transmute(sample = str_to_lower(sample), outcome, published_control_mean = estimate)
step_types <- map_chr(unclass(design), \(step) attr(step, "step_type"))
real <- reduce(unclass(design)[step_types == "estimator"], `+`, .init = declare_model(data = dat))
real_estimates <- draw_estimates(real) |> as_tibble()
cells_real <-
  map(outcomes, \(o) {
    dat |>
      filter(!is.na(.data[[o]])) |>
      summarize(declared_n = n(), control_mean = mean(.data[[o]][Z == "control"]), .by = sample) |>
      mutate(outcome = o)
  }) |>
  list_rbind() |>
  mutate(sample = as.character(sample))
real_data_check <-
  real_estimates |>
  filter(str_detect(estimator, " DIM$"), !str_starts(inquiry, "diff_")) |>
  left_join(published, by = "inquiry") |>
  mutate(
    sample = if_else(str_starts(inquiry, "original"), "original", "replication"),
    outcome = str_extract(inquiry, "[a-z]+$")
  ) |>
  left_join(cells_real, by = c("sample", "outcome")) |>
  left_join(published_control, by = c("sample", "outcome")) |>
  mutate(reproduces = abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8 &
    abs(control_mean - published_control_mean) < 1e-8 & declared_n == published_n) |>
  select(inquiry, published_estimate, declared_estimate = estimate, published_se, declared_se = std.error, published_n, declared_n, reproduces)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)
stopifnot(nrow(real_data_check) == 6, all(real_data_check$reproduces))

# Not in the paper: the Lin estimates and the cross-sample differences on the real data ----
real_data_extra <-
  real_estimates |>
  filter(!(str_detect(estimator, " DIM$") & !str_starts(inquiry, "diff_"))) |>
  select(estimator, inquiry, estimate, std.error)
write_csv(real_data_extra, file.path(output_dir, "real_data_extra.csv"))
print(real_data_extra, n = Inf)

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CG22_SIMS", "500"))
diagnosands <- diagnose_model_set(redesign(design, model = names(schedules)), schedules, models, output_dir, sims = sims,
  po_pattern = "^(manip_Z_|esj_Z_|tau)")
diagnosands <- mutate(diagnosands, sims = sims)
write_csv(diagnosands, file.path(output_dir, "diagnosands.csv"))
print(diagnosands, n = 40, width = Inf)
print(count(diagnosands, design, name = "estimators"), n = Inf)

# Arms and the declared samples against the paper's counts ----
arm_check <-
  dat |>
  summarize(rows = n(), across(all_of(outcomes), \(x) sum(!is.na(x)), .names = "answered_{.col}"), .by = c(sample, Z)) |>
  arrange(sample, Z)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check, n = Inf)

# The assignment procedures, decided from the realized arm sizes ----
# The original's arms are tested at one half; the replication's at equal thirds (the shares the
# arms' names suggest) and then declared at the realized shares; the original's question version
# (the second randomization) is tested at one third each within each arm.
source("R/assignment.R")
arm_counts <- dat |> count(sample, Z, name = "n") |> mutate(block = as.character(sample))
version_counts <-
  dat |>
  filter(sample == "original", version != "none recorded") |>
  count(Z, version, name = "n") |>
  mutate(block = as.character(Z), prob = 1 / 3)
assignment_check <- bind_rows(
  assignment_procedure(filter(arm_counts, sample == "original") |> mutate(prob = 1 / 2)) |> mutate(what = "original arms, halves"),
  assignment_procedure(filter(arm_counts, sample == "replication") |> mutate(prob = 1 / 3)) |> mutate(what = "replication arms, equal thirds"),
  assignment_procedure(version_counts) |> mutate(what = "original question version, thirds within arm")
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

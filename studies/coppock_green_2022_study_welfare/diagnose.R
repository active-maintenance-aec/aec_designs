# Coppock and Green (2022), the welfare wording experiment: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/real_data_extra.csv, output/arm_check.csv,
# output/assignment_check.csv, output/crossing_check.csv, output/support_check.csv, and
# output/fidelity_check.csv. The real-data check runs first, so a masked column or a wrong term fails
# before the long run.

source("studies/coppock_green_2022_study_welfare/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_green_2022_study_welfare/schedules.R")
source("studies/coppock_green_2022_study_welfare/design.R")

# Real data: the declared estimators on the observed outcomes ----
# Appendix Table C4 (maintained table_c4_welfare_experiment.csv): lm_robust (HC2) of each outcome on the
# welfare wording within a sample; the control mean is the same fit's constant, and N is the regression
# sample size.
table_c4 <-
  read_csv("~/git_projects/active_maintenance/coppock_green_2022/maintained/output/table_c4_welfare_experiment.csv", show_col_types = FALSE) |>
  mutate(
    outcome = c("Too Little on Welfare" = "welfare_good", "Gov Should Reduce Ineq" = "gov_reduce_ineq", "Medicaid a Good Thing" = "medicaid_good")[outcome],
    inquiry = str_c(str_to_lower(sample), "_", outcome)
  )
published <-
  table_c4 |>
  filter(term == "Welfare wording") |>
  transmute(inquiry, published_estimate = estimate, published_se = std.error, published_n = n)
published_control <- table_c4 |> filter(term == "Constant (control mean)") |> transmute(inquiry, published_control_mean = estimate)
step_types <- map_chr(unclass(design), \(step) attr(step, "step_type"))
real <- reduce(unclass(design)[step_types == "estimator"], `+`, .init = declare_model(data = dat))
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
  po_pattern = "^(welfare_good_Z_|gov_reduce_ineq_Z_|medicaid_good_Z_|tau)")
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

# The crossing with the exemption wording (Study 2): not declared, checked for independence ----
crossing_check <-
  dat |>
  count(sample, Z, exemption, name = "n") |>
  mutate(share_exemption = n[exemption == 1] / sum(n), .by = c(sample, Z))
crossing_tests <-
  dat |>
  summarize(
    chi2 = unname(suppressWarnings(chisq.test(table(Z, exemption), correct = FALSE)$statistic)),
    p_value = suppressWarnings(chisq.test(table(Z, exemption), correct = FALSE)$p.value),
    .by = sample
  )
crossing_check <- left_join(crossing_check, crossing_tests, by = "sample")
write_csv(crossing_check, file.path(output_dir, "crossing_check.csv"))
print(crossing_check, n = Inf)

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

# The arms' standard deviations on each outcome, which decide where the ex ante column starts ----
outcome_sd_check <-
  dat |>
  summarize(across(all_of(outcomes), \(x) sd(x, na.rm = TRUE)), .by = c(sample, Z)) |>
  pivot_longer(all_of(outcomes), names_to = "outcome", values_to = "sd") |>
  arrange(outcome, sample, Z)
write_csv(outcome_sd_check, file.path(output_dir, "outcome_sd_check.csv"))
print(outcome_sd_check, n = Inf)

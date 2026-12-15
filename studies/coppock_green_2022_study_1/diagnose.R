# Coppock and Green (2022), Study 1, Lucid op-ed replication: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/real_data_extra.csv, output/arm_check.csv,
# output/assignment_check.csv, output/support_check.csv, and output/fidelity_check.csv.

source("studies/coppock_green_2022_study_1/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_green_2022_study_1/schedules.R")

# Diagnosis ----
source("studies/coppock_green_2022_study_1/design.R")
sims <- as.numeric(Sys.getenv("CG22_SIMS", "500"))
diagnosands <- diagnose_model_set(NULL, schedules, models, output_dir, sims = sims, po_pattern = "_Z_",
  design_file = "studies/coppock_green_2022_study_1/design.R")
diagnosands <- mutate(diagnosands, sims = sims)
write_csv(diagnosands, file.path(output_dir, "diagnosands.csv"))
print(diagnosands, n = 40, width = Inf)
print(count(diagnosands, design, name = "estimators"), n = Inf)

# Real data: the declared estimators on the observed outcomes ----
# Figure 4 (maintained figure_4_dynamic_constraint_estimates.csv, Lucid rows): lm_robust (HC2) of each
# of the 16 outcomes on the arm among the control article and four op-eds, the climate arm dropped.
figure_4 <-
  read_csv("~/git_projects/active_maintenance/coppock_green_2022/maintained/output/figure_4_dynamic_constraint_estimates.csv", show_col_types = FALSE) |>
  filter(Study == "Lucid Sample") |>
  mutate(
    issue = str_remove(str_remove(outcome, "^dv_"), "_s_w1$"),
    oped = c(Zpaul = "flat", Zwallstreet = "wall", Zveterans = "vets", Zamtrak = "amtrak")[term],
    inquiry = str_c(oped, "_on_", issue)
  )
published <- figure_4 |> transmute(inquiry, published_estimate = estimate, published_se = std.error, published_df = df)
real <- reduce(unclass(design)[6:length(design)], `+`, .init = declare_model(data = dat) + unclass(design)[[4]])
real_estimates <- draw_estimates(real) |> as_tibble()
real_data_check <-
  real_estimates |>
  filter(str_detect(estimator, " DIM$")) |>
  left_join(published, by = "inquiry") |>
  mutate(reproduces = abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8 & df == published_df) |>
  select(inquiry, published_estimate, declared_estimate = estimate, published_se, declared_se = std.error, published_df, declared_df = df, reproduces)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)
print(count(real_data_check, reproduces))

# Not in the paper: Lin's estimates on the real data ----
real_data_extra <-
  real_estimates |>
  filter(str_detect(estimator, " Lin$")) |>
  select(estimator, inquiry, estimate, std.error)
write_csv(real_data_extra, file.path(output_dir, "real_data_extra.csv"))
print(real_data_extra, n = Inf)

# Arms and the declared samples against the paper's counts ----
arm_check <-
  dat |>
  summarize(rows = n(), across(all_of(outcomes), \(x) sum(!is.na(x)), .names = "answered_{.col}"), .by = Z) |>
  arrange(Z)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check, n = Inf, width = Inf)

# The assignment procedure, decided from the realized arm sizes ----
# Equal sixths are what a reader would assume; they are rejected (the control article got more),
# so the declaration assigns by independent draws at the realized shares.
source("R/assignment.R")
assignment_check <- dat |> count(Z, name = "n") |> mutate(prob = 1 / 6) |> assignment_procedure()
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)
chisq_upper <- pchisq(assignment_check$chi2, assignment_check$df, lower.tail = FALSE)
print(chisq_upper)

# Support: potential outcomes off their support ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, outcomes, "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = 40, width = Inf)

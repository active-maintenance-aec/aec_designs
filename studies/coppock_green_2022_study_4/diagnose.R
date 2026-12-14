# Coppock and Green (2022), Study 4: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/real_data_extra.csv, output/arm_check.csv,
# output/support_check.csv, and output/fidelity_check.csv.

source("studies/coppock_green_2022_study_4/data.R")

library(future)
plan(multisession, workers = 4)

source("studies/coppock_green_2022_study_4/schedules.R")

# Diagnosis ----
source("studies/coppock_green_2022_study_4/design.R")
sims <- as.numeric(Sys.getenv("CG22_SIMS", "500"))
diagnosands <- diagnose_model_set(redesign(design, model = names(schedules)), schedules, models, output_dir, sims = sims,
  po_pattern = "^(spend_Z_|tau)")
# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |> mutate(estimator = str_c(inquiry, " ", str_extract(estimator, "^[A-Za-z]+"))) |> write_csv(path)
}
diagnosands <- read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE)
print(diagnosands, n = 40, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# Table 4 (maintained table_4_correction_experiment.csv): lm_robust (HC2) of average spending
# preferences on the correction, among screened respondents, by government-size preference and sample.
published <-
  read_csv("~/git_projects/active_maintenance/coppock_green_2022/maintained/output/table_4_correction_experiment.csv", show_col_types = FALSE) |>
  filter(term == "Correction treatment") |>
  transmute(inquiry = str_c(str_to_lower(sample), "_", if_else(str_detect(gov_pref, "small"), "small", "large")),
    published_estimate = estimate, published_se = std.error, published_n = n)
real <- reduce(unclass(design)[5:14], `+`, .init = declare_model(data = dat))
real_estimates <- draw_estimates(real) |> as_tibble()
real_data_check <-
  real_estimates |>
  filter(str_detect(estimator, "^DIM, (original|replication) (small|large)$")) |>
  left_join(published, by = "inquiry") |>
  mutate(reproduces = abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8) |>
  select(inquiry, published_estimate, declared_estimate = estimate, published_se, declared_se = std.error, reproduces)
# The control means (the table's constants) and the cell sizes come from the same fits.
cells_real <-
  dat |>
  filter(screened == 1, !is.na(spend)) |>
  summarize(declared_n = n(), control_mean = mean(spend[Z == "control"]), .by = c(sample, gov)) |>
  mutate(inquiry = str_c(sample, "_", gov))
real_data_check <- left_join(real_data_check, select(cells_real, inquiry, declared_n, control_mean), by = "inquiry") |>
  left_join(read_csv("~/git_projects/active_maintenance/coppock_green_2022/maintained/output/table_4_correction_experiment.csv", show_col_types = FALSE) |>
    filter(term == "Constant (control mean)") |>
    transmute(inquiry = str_c(str_to_lower(sample), "_", if_else(str_detect(gov_pref, "small"), "small", "large")), published_control_mean = estimate, published_n = n),
    by = "inquiry") |>
  mutate(reproduces = reproduces & abs(control_mean - published_control_mean) < 1e-8 & declared_n == published_n)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# Not in the paper: the Lin estimates and the cross-sample differences on the real data ----
real_data_extra <-
  real_estimates |>
  filter(!str_detect(estimator, "^DIM, (original|replication) (small|large)$")) |>
  select(estimator, inquiry, estimate, std.error)
write_csv(real_data_extra, file.path(output_dir, "real_data_extra.csv"))
print(real_data_extra, n = Inf)

# Arms and the declared samples against the paper's counts ----
arm_check <-
  dat |>
  summarize(rows = n(), answered = sum(!is.na(spend)), correction_share = mean(Z == "correction"), .by = c(sample, screened, gov, Z)) |>
  arrange(sample, screened, gov, Z)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check, n = Inf)

# Support: potential outcomes off their support ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: the screened respondents' imputed potential outcomes against their observed outcomes, by sample and group ----
screened_rows <- dat$screened == 1
screened_dat <- mutate(dat[screened_rows, ], cell = str_c(sample, "_", gov))
fidelity_check <- check_fidelity(map(schedules, \(x) x[screened_rows, ]), screened_dat, "spend", "Z", support, strata = "cell")
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = 30, width = Inf)

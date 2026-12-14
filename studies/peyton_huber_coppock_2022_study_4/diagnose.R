# Peyton, Huber, and Coppock (2022), Study 4: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv and output/support_check.csv.

source("studies/peyton_huber_coppock_2022_study_4/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/peyton_huber_coppock_2022_study_4/schedules.R")

# Diagnosis ----
source("studies/peyton_huber_coppock_2022_study_4/design.R")
sims <- as.numeric(Sys.getenv("PHC4_SIMS", "500"))
trimmed <- map(schedules, \(s) select(s, week, all_of(covariates), matches("^Y_Z_")))
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, trimmed, models, output_dir, sims = sims, po_pattern = "^Y_Z_")
print(diagnosands, n = Inf, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# The weekly rows are each week's difference in means (HC2) on the measured Glass's delta scale.
# The published estimates are the maintained reproduction's weekly Glass's delta estimates (HC2
# standard errors, Smith (1987) rows of appendix_study_estimates.csv, experimental weeks) and the
# inverse-variance fixed-effect summary of those ten weeks (phc_summary_clean.csv, "YCLS summary").
maintained <- "~/git_projects/active_maintenance/peyton_huber_coppock_2022/maintained/output"
published_weeks <-
  read_csv(file.path(maintained, "appendix_study_estimates.csv"), show_col_types = FALSE) |>
  filter(study_group == "Smith (1987)", study == "Replication", type == "Experimental") |>
  mutate(week = as.integer(str_extract(survey, "[0-9]+$"))) |>
  select(week, published_estimate = estimate, published_se = std.error)
published_pooled <-
  read_csv(file.path(maintained, "phc_summary_clean.csv"), show_col_types = FALSE) |>
  filter(study_group_detail == "Welfare v. Aid to Poor", study == "YCLS summary") |>
  transmute(week = NA_integer_, published_estimate = estimate, published_se = std.error)

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat))
declared <- draw_estimates(real) |> as_tibble() |> select(estimator, estimate, std.error)
declared_pooled <- declared |> filter(str_detect(estimator, "DIM")) |> transmute(week = NA_integer_, declared_estimate = estimate, declared_se = std.error)
declared_lin <- declared |> filter(str_detect(estimator, "Lin")) |> transmute(week = NA_integer_, lin_estimate = estimate, lin_se = std.error)
measured <- draw_data(real)
declared_weeks <-
  measured |>
  filter(!is.na(Y_glass)) |>
  nest(.by = week) |>
  mutate(fit = map(data, \(w) tidy(lm_robust(Y_glass ~ Z, data = w)) |> filter(term == "Zpoor")), n = map_int(data, nrow)) |>
  unnest(fit) |>
  select(week, declared_estimate = estimate, declared_se = std.error, n)

real_data_check <-
  bind_rows(published_weeks, published_pooled) |>
  left_join(bind_rows(declared_weeks, declared_pooled), by = "week") |>
  left_join(declared_lin, by = "week") |>
  mutate(
    summary = if_else(is.na(week), "Pooled, ten weeks", str_c("Week ", week)),
    reproduces = round(declared_estimate, 3) == round(published_estimate, 3) & round(declared_se, 3) == round(published_se, 3)
  ) |>
  select(summary, n, published_estimate, declared_estimate, published_se, declared_se, reproduces, lin_estimate, lin_se)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# Arm sizes and item nonresponse by week and wording ----
arm_check <-
  dat |>
  summarize(assigned = n(), answered = sum(!is.na(Y)), mean_raw = mean(Y, na.rm = TRUE), .by = c(week, Z)) |>
  arrange(week, Z)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check, n = Inf)

# Support: potential outcomes that are not -1, 0, or 1 ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, "Y", "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

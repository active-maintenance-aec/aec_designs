# Graham and Coppock (2021), Study 3: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/support_check.csv, and output/fidelity_check.csv.

source("studies/graham_coppock_2021_study_3/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/graham_coppock_2021_study_3/schedules.R")

# Diagnosis ----
source("studies/graham_coppock_2021_study_3/design.R")
sims <- as.numeric(Sys.getenv("GC3_SIMS", "500"))
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^YC_Z_")
print(diagnosands, n = Inf, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# Figure 3a: the effect of asking the level question first on the share reporting any change
# (lm_robust, clustered on id, the deposit's CR2 default). Figure 3b's companion estimate: the
# difference in mean reported change by party (lm_robust, HC2). The Mueller rows are Study 3's;
# the "Pooled" rows add Study 1 and are not Study 3's. The paper reports no all-respondent
# difference in means.
maintained <- "~/git_projects/active_maintenance/graham_coppock_2021/maintained/output"
published_any <-
  read_csv(file.path(maintained, "figure_3a_reporting_any_change.csv"), show_col_types = FALSE) |>
  filter(str_detect(topic, "Mueller")) |>
  transmute(inquiry = str_c("any_", str_to_lower(Party)), published_estimate = estimate, published_se = std.error) |>
  mutate(inquiry = if_else(inquiry == "any_all", "any_all", inquiry))
published_mean <-
  read_csv(file.path(maintained, "figure_3b_level_question_effects.csv"), show_col_types = FALSE) |>
  filter(str_detect(topic, "Mueller")) |>
  transmute(inquiry = str_c("mean_", str_to_lower(Party)), published_estimate = estimate, published_se = std.error)

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = mutate(dat, YC_Z_change = NA_real_)))
real_data_check <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(method = str_extract(estimator, "[A-Za-z]+$")) |>
  select(inquiry, method, estimate, std.error) |>
  pivot_wider(names_from = method, values_from = c(estimate, std.error), names_glue = "{method}_{.value}") |>
  left_join(bind_rows(published_any, published_mean), by = "inquiry") |>
  mutate(
    declared_estimate = DIM_estimate,
    declared_se = DIM_std.error,
    reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8
  ) |>
  select(inquiry, published_estimate, declared_estimate, published_se, declared_se, reproduces, lin_estimate = Lin_estimate, lin_se = Lin_std.error)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, width = Inf)

# Arms: the declared sample against the paper's counts ----
arm_check <- dat |> summarize(rows = n(), answered = sum(!is.na(YC)), distinct_ids = n_distinct(id), .by = Z)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check)

# Support: potential outcomes that are not -1, 0, or 1 ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, "YC", "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

# Peyton, Huber, and Coppock (2022), Study 3: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/assignment_check.csv, and output/support_check.csv.

source("studies/peyton_huber_coppock_2022_study_3/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/peyton_huber_coppock_2022_study_3/schedules.R")

# Diagnosis ----
source("studies/peyton_huber_coppock_2022_study_3/design.R")
sims <- as.numeric(Sys.getenv("PHC3_SIMS", "500"))
trimmed <- map(schedules, \(s) select(s, week, all_of(covariates), matches("^Y_Z_")))
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, trimmed, models, output_dir, sims = sims, po_pattern = "^Y_Z_")
print(diagnosands, n = Inf, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# Published estimates are the maintained reproduction's weekly estimates (HC2 standard errors, the
# gain/loss rows of appendix_study_estimates.csv, replication weeks, raw and Glass's delta) and the
# inverse-variance fixed-effect summaries of the five weeks (phc_summary_clean.csv, "YCLS summary",
# in Glass's delta units; text_pooled_benchmarks.csv, "Asian disease, COVID era", raw).
maintained <- "~/git_projects/active_maintenance/peyton_huber_coppock_2022/maintained/output"
published_weeks <-
  read_csv(file.path(maintained, "appendix_study_estimates.csv"), show_col_types = FALSE) |>
  filter(str_detect(study_group, "Gain/Loss"), study == "Replication") |>
  mutate(week = as.integer(str_extract(survey, "(?<=Week )[0-9]+")), scale = if_else(estimate_type == "Standardized", "Glass's delta", "Raw")) |>
  select(scale, week, published_estimate = estimate, published_se = std.error)
published_pooled <- bind_rows(
  read_csv(file.path(maintained, "phc_summary_clean.csv"), show_col_types = FALSE) |>
    filter(study_group_detail == "Gain v. Loss Framing", study == "YCLS summary") |>
    transmute(scale = "Glass's delta", week = NA_integer_, published_estimate = estimate, published_se = std.error),
  read_csv(file.path(maintained, "text_pooled_benchmarks.csv"), show_col_types = FALSE) |>
    filter(benchmark == "Asian disease, COVID era") |>
    transmute(scale = "Raw", week = NA_integer_, published_estimate = fe_est, published_se = fe_se)
)

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat))
declared <- draw_estimates(real) |> as_tibble() |> select(estimator, estimate, std.error)
declared_pooled <-
  declared |>
  filter(str_detect(estimator, "Pooled")) |>
  transmute(scale = "Glass's delta", week = NA_integer_, declared_estimate = estimate, declared_se = std.error)
declared_dim <-
  declared |>
  filter(str_detect(estimator, "DIM")) |>
  transmute(scale = "Glass's delta", week = NA_integer_, dim_estimate = estimate, dim_se = std.error)
declared_lin <-
  declared |>
  filter(str_detect(estimator, "Lin")) |>
  transmute(scale = "Glass's delta", week = NA_integer_, lin_estimate = estimate, lin_se = std.error)
measured <- draw_data(real)
weekly <- function(outcome, scale) {
  measured |>
    filter(!is.na(.data[[outcome]])) |>
    nest(.by = week) |>
    mutate(fit = map(data, \(w) tidy(lm_robust(as.formula(str_c(outcome, " ~ Z")), data = w)) |> filter(term == "Zloss")), n = map_int(data, nrow)) |>
    unnest(fit) |>
    transmute(scale = scale, week, declared_estimate = estimate, declared_se = std.error, n)
}
declared_weeks <- bind_rows(weekly("Y_glass", "Glass's delta"), weekly("Y", "Raw"))
# The raw pooled summary: the same inverse-variance pooling of the weekly raw estimates.
raw_pooled <-
  declared_weeks |>
  filter(scale == "Raw") |>
  summarize(declared_estimate = weighted.mean(declared_estimate, 1 / declared_se^2), declared_se = sqrt(1 / sum(1 / declared_se^2)), n = sum(n)) |>
  mutate(scale = "Raw", week = NA_integer_)
glass_pooled_n <- declared_weeks |> filter(scale == "Glass's delta") |> summarize(n = sum(n)) |> pull(n)

real_data_check <-
  bind_rows(published_weeks, published_pooled) |>
  left_join(
    bind_rows(declared_weeks, bind_rows(declared_pooled, raw_pooled) |> mutate(n = coalesce(n, glass_pooled_n))),
    by = c("scale", "week")
  ) |>
  left_join(bind_rows(declared_dim, declared_lin) |> pivot_longer(c(dim_estimate, dim_se, lin_estimate, lin_se), values_drop_na = TRUE) |> pivot_wider(), by = c("scale", "week")) |>
  mutate(
    summary = if_else(is.na(week), "Pooled, five weeks", str_c("Week ", week)),
    reproduces = round(declared_estimate, 3) == round(published_estimate, 3) & round(declared_se, 3) == round(published_se, 3)
  ) |>
  arrange(desc(scale), week) |>
  select(scale, summary, n, published_estimate, declared_estimate, published_se, declared_se, reproduces, dim_estimate, dim_se, lin_estimate, lin_se)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# Assignment: the frame as run, before the cut to the no-cue cell ----
# Weeks 1 and 3 randomized the frame alone; weeks 7, 8, and 13 randomized it jointly with the party
# cue into six cells. assignment_procedure() reads the realized sizes against equal shares, by
# week (R/assignment.R). The second row is the declared sample alone, the no-cue cell.
source("R/assignment.R")
as_run <-
  bind_rows(
    frame |> filter(is.na(AD_Z_party_sure_thing)) |> count(block = week, arm = as.character(AD_Z_loss)) |> mutate(prob = 1 / 2),
    frame |> filter(!is.na(AD_Z_party_sure_thing)) |> count(block = week, arm = str_c(AD_Z_party_sure_thing, AD_Z_loss)) |> mutate(prob = 1 / 6)
  )
no_cue <- frame |> filter(is.na(AD_Z_party_sure_thing) | AD_Z_party_sure_thing == "None") |> count(block = week, arm = as.character(AD_Z_loss)) |> mutate(prob = 1 / 2)
assignment_check <-
  bind_rows(
    assignment_procedure(as_run) |> mutate(sample = "Frame as run (weeks 1 and 3, then six cells in weeks 7, 8, 13)"),
    assignment_procedure(no_cue) |> mutate(sample = "No-cue cell, the declared sample")
  ) |>
  select(sample, everything())
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, n = Inf, width = Inf)

# Arm sizes and item nonresponse by week and frame ----
arm_check <-
  dat |>
  summarize(assigned = n(), answered = sum(!is.na(Y)), mean_raw = mean(Y, na.rm = TRUE), .by = c(week, Z)) |>
  arrange(week, Z)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check, n = Inf)

# Support: potential outcomes that are not 0 or 1 ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, "Y", "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

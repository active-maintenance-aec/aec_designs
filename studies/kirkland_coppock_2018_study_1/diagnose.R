# Kirkland and Coppock (2018), Study 1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv and output/support_check.csv.

source("studies/kirkland_coppock_2018_study_1/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/kirkland_coppock_2018_study_1/schedules.R")

# Diagnosis ----
source("studies/kirkland_coppock_2018_study_1/design.R")
sims <- as.numeric(Sys.getenv("KIRKLAND_SIMS", "500"))
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^(b_|amce_)")
# The estimators are one regression per election type, labeled "Published, nonpartisan" and so on;
# the site reads one estimator per method, so the outputs carry the method alone. An inquiry belongs
# to exactly one regression per method, so no row is merged.
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |> mutate(estimator = method_of(estimator)) |> write_csv(path)
}
diagnosands <- read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE)
print(diagnosands, n = 20, width = Inf)

# Real data: the declared estimators on the deposited elections ----
# Figure 3 plots the Equation 1, Equation 2, and difference coefficients with the archive's
# standard errors, which are Stata's CR1 clustered on the worker id.
published <-
  read_csv(path.expand(published_path), show_col_types = FALSE) |>
  filter(!is.na(estimate)) |>
  mutate(inquiry = str_c(panel, ": ", label)) |>
  select(inquiry, published = estimate, published_se = std.error)

declared <-
  get_estimates(design, data = prepare(profiles)) |>
  as_tibble() |>
  mutate(method = method_of(estimator)) |>
  select(inquiry, method, estimate, std.error) |>
  pivot_wider(names_from = method, values_from = c(estimate, std.error), names_glue = "{method}_{.value}")

real_data_check <-
  published |>
  left_join(declared, by = "inquiry") |>
  mutate(
    reproduces = round(Published_estimate, 6) == round(published, 6) & round(Published_std.error, 6) == round(published_se, 6)
  ) |>
  rename(declared = Published_estimate, declared_se = Published_std.error, lin = Lin_estimate, lin_se = Lin_std.error) |>
  select(inquiry, published, declared, published_se, declared_se, reproduces, lin, lin_se)
stopifnot(nrow(real_data_check) == 47)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# Structure of the schedules, counted ----
# Every AMCE is a difference of two probabilities, so it lies in [-1, 1]; noise SDs are positive;
# the sharp null's AMCEs are exactly zero; each ex ante model's nonpartisan Male AMCE equals its
# effect; and every model differs from every other (no schedule looked up by the wrong key).
schedule_amces <- map(schedules, \(s) select(s, starts_with("amce_")))
support_check <-
  imap(schedules, \(s, m) {
    amces <- unlist(select(s, starts_with("amce_")))
    tibble(
      design = m,
      workers = nrow(s),
      amce_outside_bounds = sum(abs(amces) > 1, na.rm = TRUE),
      amce_missing = sum(is.na(amces)),
      noise_sd_not_positive = sum(s$sd_e <= 0),
      max_abs_amce = max(abs(amces)),
      mean_nonpartisan_male = mean(s$amce_np_Male),
      identical_to_another_model = any(map_lgl(setdiff(names(schedules), m), \(o) isTRUE(all.equal(schedule_amces[[m]], schedule_amces[[o]]))))
    )
  }) |>
  list_rbind()
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf, width = Inf)

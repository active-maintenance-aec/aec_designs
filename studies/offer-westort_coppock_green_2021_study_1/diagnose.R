# Offer-Westort, Coppock, and Green (2021), Study 1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/arm_check.csv, output/support_check.csv, and
# output/fidelity_check.csv.

source("studies/offer-westort_coppock_green_2021_study_1/data.R")

library(future)
plan(multisession, workers = 4)

source("studies/offer-westort_coppock_green_2021_study_1/schedules.R")

# Diagnosis ----
source("studies/offer-westort_coppock_green_2021_study_1/design.R")
sims <- as.numeric(Sys.getenv("OWG1_SIMS", "500"))
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^Y_(mw|rtw)_Z_")
print(diagnosands, n = Inf, width = Inf)

# Draws whose standard error is undefined ----
# estimatr returns an NA standard error for a wording whose every respondent is fitted exactly
# (all successes, or one respondent), and DeclareDesign's coverage drops those draws, so the
# share is reported beside coverage.
undefined_se <-
  as_tibble(read_rds(file.path(output_dir, "diagnosis.rds"))$simulations_df) |>
  summarize(share_undefined = mean(is.na(std.error)), .by = c(model, inquiry, estimator)) |>
  rename(design = model)
write_csv(undefined_se, file.path(output_dir, "undefined_se.csv"))

# Real data: the declared estimators on the observed outcomes ----
# Figure 4: the inverse-probability-weighted mean support for each wording (lm_robust with the
# deposit's weights, HC2). The real data already carry the realized assignment and outcomes, so
# the chain keeps only the weights step and the two arm-mean estimators (design steps 6, 8, 9).
published <-
  read_csv("~/git_projects/active_maintenance/offer-westort_coppock_green_2021/maintained/output/figure_4_study1_mean_outcomes.csv", show_col_types = FALSE) |>
  mutate(
    topic = if_else(topic == "Minimum wage", "mw", "rtw"),
    arm = arm |> str_remove("Proposal ") |> str_replace(" \\(", "_") |> str_remove("\\)") |> (\(s) str_c("p", s))(),
    term = str_c("Z_", topic, arm)
  ) |>
  select(term, published_estimate = estimate, published_se = std.error)

real <- reduce(unclass(design)[c(6, 8, 9)], `+`, .init = declare_model(data = dat))
real_data_check <-
  draw_estimates(real) |>
  as_tibble() |>
  filter(term != "(Intercept)") |>
  select(inquiry, term, declared_estimate = estimate, declared_se = std.error) |>
  left_join(published, by = "term") |>
  mutate(reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8) |>
  select(inquiry, published_estimate, declared_estimate, published_se, declared_se, reproduces)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# Arms: the declared sample against the paper's counts ----
arm_check <-
  bind_rows(
    dat |> summarize(wording = "mw", n = n(), .by = Z_mw) |> rename(arm = Z_mw),
    dat |> summarize(wording = "rtw", n = n(), .by = Z_rtw) |> rename(arm = Z_rtw)
  ) |>
  mutate(arm = as.character(arm))
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check, n = Inf)

# Support: potential outcomes that are not 0 or 1 ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <-
  bind_rows(
    check_fidelity(schedules, dat, "Y_mw", "Z_mw", support),
    check_fidelity(schedules, dat, "Y_rtw", "Z_rtw", support)
  )
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

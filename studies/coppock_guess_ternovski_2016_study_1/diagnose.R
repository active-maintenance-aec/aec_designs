# Coppock, Guess, and Ternovski (2016), Study 1, first stage: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/support_check.csv, and output/fidelity_check.csv.

source("studies/coppock_guess_ternovski_2016_study_1/data.R")

library(future)
plan(multisession, workers = 3)

source("studies/coppock_guess_ternovski_2016_study_1/schedules.R")

# Diagnosis ----
source("studies/coppock_guess_ternovski_2016_study_1/design.R")
sims <- as.numeric(Sys.getenv("LCV_SIMS", "500"))
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "_Z_(pub|fol|org)$")
print(diagnosands, n = Inf, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# Table 4 of the paper: signing and tweeting on the arm indicators, unadjusted (models 1 and 3)
# and adjusted for the covariates (models 2 and 4), HC2 standard errors. The "pub" arm is the
# reference, so the coefficients on `treatfol` and `treatorg` are the declared ATEs.
published <-
  read_csv("~/git_projects/active_maintenance/coppock_guess_ternovski_2016/maintained/output/table_4_study1_dm_effects.csv", show_col_types = FALSE) |>
  filter(term %in% c("treatfol", "treatorg"), str_detect(model, "^M[1-4]")) |>
  transmute(
    inquiry = str_c(str_remove(term, "treat"), "_", if_else(str_detect(model, "signed"), "signed", "tweeted")),
    method = if_else(str_detect(model, "adjusted"), "OLS", "DIM"),
    published_estimate = estimate, published_se = std.error
  )

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat))
real_data_check <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(inquiry = str_remove(str_extract(estimator, "^[a-z]+_[a-z]+"), "^ATE_"), method = str_extract(estimator, "[A-Za-z]+$")) |>
  select(inquiry, method, declared_estimate = estimate, declared_se = std.error) |>
  left_join(published, by = c("inquiry", "method")) |>
  mutate(reproduces = round(declared_estimate, 3) == round(published_estimate, 3) & round(declared_se, 3) == round(published_se, 3))
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# Support: how many potential outcomes are not 0 or 1 ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, outcomes, "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

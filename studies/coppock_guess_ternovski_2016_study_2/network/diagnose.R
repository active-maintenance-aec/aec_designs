# Coppock, Guess, and Ternovski (2016), Study 2, second stage: diagnosis ----
# Run from the repository root. Writes network/output/diagnosis.rds and the CSVs the site reads
# (R/model_set.R), plus real_data_check.csv, support_check.csv, and fidelity_check.csv.

source("studies/coppock_guess_ternovski_2016_study_2/data.R")
output_dir <- "studies/coppock_guess_ternovski_2016_study_2/network/output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

library(future)
plan(multisession, workers = 2)

source("studies/coppock_guess_ternovski_2016_study_2/network/schedules.R")

# Diagnosis ----
source("studies/coppock_guess_ternovski_2016_study_2/network/design.R")
sims <- as.numeric(Sys.getenv("LCV_SIMS", "500"))
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "_Z_(unexposed|exposed)$")
print(diagnosands, n = Inf, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# Table 9 of the paper: the first stage (model 1), the intent-to-treat effects (models 2 and 4),
# and the instrumental variables estimates (models 3 and 5), all weighted by the inverse
# probability of exposure with HC2 standard errors.
published <-
  read_csv("~/git_projects/active_maintenance/coppock_guess_ternovski_2016/maintained/output/table_9_study2_network.csv", show_col_types = FALSE) |>
  filter(term %in% c("exposure", "actual_exposure")) |>
  transmute(
    estimator = c("first_stage OLS", "ITT_signed DIM", "CACE_signed IV", "ITT_tweeted DIM", "CACE_tweeted IV"),
    published_estimate = estimate, published_se = std.error
  )

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat_network))
real_data_check <-
  draw_estimates(real) |>
  as_tibble() |>
  select(estimator, declared_estimate = estimate, declared_se = std.error) |>
  left_join(published, by = "estimator") |>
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
fidelity_check <- check_fidelity(schedules, dat_network, c("actual_exposure", outcomes), "Z", support, weights = "ipw")
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

# Guess and Coppock (2020), Study 1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/arm_check.csv, output/support_check.csv, and output/fidelity_check.csv.

source("studies/guess_coppock_2020_study_1/data.R")

library(future)
plan(multisession, workers = 4)

source("studies/guess_coppock_2020_study_1/schedules.R")

# Diagnosis ----
source("studies/guess_coppock_2020_study_1/design.R")
sims <- as.numeric(Sys.getenv("GC1_SIMS", "500"))
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^W2_(scale|Q1)_Z_")
# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
# Each step serves two inquiries (one per arm), so the outputs are relabeled from the step's
# label ("DIM, scale, opponents") and the row's inquiry; no row is merged.
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |> mutate(estimator = str_c(inquiry, " ", str_remove(estimator, ",.*"))) |> write_csv(path)
}
diagnosands <- read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE)
print(diagnosands, n = Inf, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# Tables 2 and 3: weighted lm_robust (HC2) of each outcome on the arm within proponents and
# opponents, without covariates ("No Covariates") and with them ("Covariates"). The W1 estimators
# are not in the paper; their estimates are reported beside the published ones.
maintained <- "~/git_projects/active_maintenance/guess_coppock_2020/maintained/output"
published <-
  bind_rows(
    read_csv(file.path(maintained, "table_2_study1_composite_scale.csv"), show_col_types = FALSE),
    read_csv(file.path(maintained, "table_3_study1_gun_support.csv"), show_col_types = FALSE)
  ) |>
  filter(term_label %in% c("Positive Information", "Negative Information")) |>
  transmute(
    inquiry = str_c(if_else(outcome == "W2_scale", "scale", "support"), "_", if_else(term_label == "Positive Information", "pos", "neg"), "_",
      if_else(str_detect(group, "Opponents"), "opponent", "proponent")),
    method = if_else(str_detect(group, "No Covariates"), "DIM", "Covariates"),
    published_estimate = estimate, published_se = std.error
  )

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat))
real_estimates <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(method = str_remove(estimator, ",.*")) |>
  select(inquiry, method, estimate, std.error)
real_data_check <-
  real_estimates |>
  filter(method %in% c("DIM", "Covariates")) |>
  left_join(published, by = c("inquiry", "method")) |>
  mutate(reproduces = abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8) |>
  select(inquiry, method, published_estimate, declared_estimate = estimate, published_se, declared_se = std.error, reproduces) |>
  arrange(inquiry, method)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# The four declared estimators side by side on the real data: what the pre-treatment scale buys ----
real_data_w1 <- arrange(real_estimates, inquiry, method)
write_csv(real_data_w1, file.path(output_dir, "real_data_w1.csv"))
print(real_data_w1, n = Inf)

# Arms and attrition: the declared sample against the paper's counts ----
arm_check <-
  bind_rows(
    dat |> summarize(sample = "wave 2 respondents", rows = n(), answered_scale = sum(!is.na(W2_scale)), answered_support = sum(!is.na(W2_Q1)), .by = Z) |> mutate(Z = as.character(Z)),
    tibble(Z = "all arms", sample = "wave 1 rows in the deposit (no arm and no weight for the 556 who did not complete wave 2)", rows = nrow(study_1))
  )
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check)

# Support: potential outcomes off their support ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, outcomes, "Z", support, weights = "weight2")
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

# Coppock, Gross, Porter, Thorson, and Wood (2023), Study 1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/real_data_pooled.csv, output/arm_check.csv,
# output/support_check.csv, and output/fidelity_check.csv. Each model is diagnosed on its own
# (diagnose_each() in R/model_set.R): 13 schedules of 52,887 rows would otherwise be copied into
# every design.

source("studies/coppock_etal_2023_study_1/data.R")
source("studies/coppock_etal_2023_study_1/design.R")

# Real data: the declared estimators on the observed outcomes ----
# The paper's Tables A2 to A4 (maintained fits/ates_w1_all_{noadj,adj}.csv): the regression of belief
# certainty on the arm (misinformation is the reference level) in each of the 24 experiments, with
# HC2 standard errors, unadjusted and adjusted for the thirteen covariates. The paper flips the sign
# of the control coefficient to print the misinformation effect; the declared estimate is the
# regression's own, so its published counterpart is the negative of the printed misinformation
# effect. The pooled rows are metafor::rma.uni (REML) over the published per-experiment fits, which
# is how the paper (text_main_claims.R in the maintained reproduction) computes them.
maintained <- "~/git_projects/active_maintenance/coppock_etal_2023/maintained/output/fits"
per_experiment <- \(name, method) {
  read_csv(file.path(maintained, str_c("ates_w1_all_", name, ".csv")), show_col_types = FALSE) |>
    transmute(
      experiment = str_c("p", str_extract(panel, "(?<=panel_)\\d"), if_else(str_detect(panel, "lucid"), "L", "M"), "_", fc),
      contrast = if_else(term == "treatmentcontrol", "control", "factcheck"),
      sign = if_else(term == "treatmentcontrol", -1, 1),
      method = method, published_estimate = sign * estimate, published_se = std.error
    )
}
published_fits <- bind_rows(per_experiment("noadj", "DIM"), per_experiment("adj", "Covariates"))
published_pooled <-
  published_fits |>
  group_by(contrast, method) |>
  reframe(
    pooled = list(metafor::rma.uni(yi = published_estimate, sei = published_se, method = "REML", data = pick(everything()))),
    published_estimate = as.numeric(pooled[[1]]$beta), published_se = pooled[[1]]$se
  ) |>
  transmute(experiment = "pooled", contrast, method = str_c("REML, ", if_else(method == "DIM", "no covariates", "covariates")), published_estimate, published_se)

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat) + declare_measurement(Zm = relevel(Z, ref = "misinformation")))
real_estimates <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(
    contrast = str_extract(inquiry, "^[a-z]+"), experiment = str_extract(inquiry, "(?<=_).*$"),
    method = if_else(str_detect(estimator, ", p\\d[LM]_\\d$"), str_remove(estimator, ", p\\d[LM]_\\d$"), estimator)
  ) |>
  select(experiment, contrast, method, estimate, std.error)
real_data_check <-
  bind_rows(published_fits, published_pooled) |>
  left_join(real_estimates, by = c("experiment", "contrast", "method")) |>
  mutate(reproduces = abs(estimate - published_estimate) < 1e-6 & abs(std.error - published_se) < 1e-6) |>
  select(experiment, contrast, method, published_estimate, declared_estimate = estimate, published_se, declared_se = std.error, reproduces) |>
  arrange(method, experiment, contrast)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check |> summarize(n = n(), reproduces = sum(reproduces, na.rm = TRUE), max_est_diff = max(abs(declared_estimate - published_estimate), na.rm = TRUE), max_se_diff = max(abs(declared_se - published_se), na.rm = TRUE), .by = method))

# The two pooled alternatives are not in the paper: their real-data estimates are reported beside ----
real_data_pooled <- filter(real_estimates, experiment == "pooled")
write_csv(real_data_pooled, file.path(output_dir, "real_data_pooled.csv"))
print(real_data_pooled)

# Arms and non-response: the declared sample against the paper's counts ----
arm_check <-
  dat |>
  summarize(rows = n(), respondents = n_distinct(respondent), answered = sum(!is.na(Y)), .by = c(panel, Z)) |>
  arrange(panel, Z)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
experiment_check <-
  dat |>
  summarize(rows = n(), control = sum(Z == "control"), misinformation = sum(Z == "misinformation"), factcheck = sum(Z == "factcheck"), answered = sum(!is.na(Y)), .by = experiment) |>
  mutate(chisq_p_equal_thirds = map_dbl(experiment, \(e) chisq.test(table(dat$Z[dat$experiment == e]))$p.value))
write_csv(experiment_check, file.path(output_dir, "experiment_check.csv"))

if (Sys.getenv("CE_REAL_ONLY") == "1") quit(save = "no")

library(future)
plan(multisession, workers = 3)

source("studies/coppock_etal_2023_study_1/schedules.R")

# Diagnosis ----
sims <- as.numeric(Sys.getenv("CE_SIMS", "500"))
only <- Sys.getenv("CE_MODELS", "")
if (only != "") schedules <- schedules[str_split_1(only, ";")]
options(future.globals.maxSize = 2 * 1024^3)
diagnosands <- diagnose_model_set(NULL, schedules, models, output_dir, sims = sims, po_pattern = "^Y_Z_", design_file = "studies/coppock_etal_2023_study_1/design.R")
# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
# Each per-experiment step serves two inquiries (one per contrast), so the outputs are relabeled from the
# step's label ("Covariates, p1L_1") and the row's inquiry; no row is merged.
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |>
    mutate(estimator = str_c(inquiry, " ", str_remove(estimator, ", p\\d[LM]_\\d$"))) |>
    write_csv(path)
}
print(read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE) |> filter(str_detect(inquiry, "pooled")), n = Inf, width = Inf)

# Support: potential outcomes off their support ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, "Y", "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

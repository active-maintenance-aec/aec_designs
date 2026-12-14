# Coppock and McClellan (2019), the Kam and Simas experiment: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/real_data_extra.csv, output/assignment_check.csv,
# output/support_check.csv, and output/fidelity_check.csv.

source("studies/coppock_mcclellan_2019_study_kam_simas/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_mcclellan_2019_study_kam_simas/schedules.R")

# Diagnosis ----
source("studies/coppock_mcclellan_2019_study_kam_simas/design.R")
sims <- as.numeric(Sys.getenv("CM19_SIMS", "500"))
if (Sys.getenv("CM19_SMOKE") == "1") schedules <- schedules[c("Sharp null", "Copula OLS, rho = 0", "Ex ante, effect = 0.35, interaction = -0.4", "Ex ante, effect = 0.05, slope = 0")]
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^Y_Z_")
if (Sys.getenv("CM19_SMOKE") == "1") {
  print(count(diagnosands, estimator))
  print(diagnosands |> select(design, inquiry, estimator, mean_estimand, bias, sd_estimate, power, coverage), n = Inf)
  quit(save = "no")
}
diagnosands <- mutate(diagnosands, sims = sims)
write_csv(diagnosands, file.path(output_dir, "diagnosands.csv"))
print(diagnosands, n = Inf, width = Inf)
print(count(diagnosands, estimator))

# Real data: the declared estimators on the observed outcomes ----
# The published estimates are the maintained rewrite's table_6_kamsimas.csv (the archive's
# script 06: lm() with HC2 standard errors from starprep()). Its covariate-adjusted Lucid model
# also carries a missing_covs indicator, constant at 0 among the 1,629, which lm drops (NA).
published <-
  read_csv(path.expand(file.path(archive, "maintained/output/table_6_kamsimas.csv")), show_col_types = FALSE) |>
  filter((model == "lucid_base" & term == "mortalityfirst") | (model == "lucid_ctrl" & term == "mortalityfirst") | (model == "lucid_int" & term == "mortalityfirst:ramean")) |>
  transmute(estimator = c(lucid_base = "ATE Base", lucid_ctrl = "ATE Controls", lucid_int = "interaction Published")[model],
    published_estimate = estimate, published_se = std.error, published_n = nobs)

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat))
real_estimates <- draw_estimates(real) |> as_tibble()
real_data_check <-
  real_estimates |>
  inner_join(published, by = "estimator") |>
  mutate(
    declared_n = nobs(lm_robust(Y ~ Z, data = dat)),
    reproduces = abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8 & declared_n == published_n
  ) |>
  select(estimator, inquiry, published_estimate, declared_estimate = estimate, published_se, declared_se = std.error, published_n, declared_n, reproduces)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, width = Inf)
write_csv(select(real_estimates, estimator, inquiry, estimate, std.error), file.path(output_dir, "real_data_extra.csv"))

# Assignment: simple or complete, from the realized arm sizes ----
source("R/assignment.R")
assignment_check <-
  bind_rows(
    assignment_procedure(count(dat, Z, name = "n") |> mutate(prob = 0.5)) |> mutate(sample = "declared, 1,629"),
    assignment_procedure(tibble(n = c(853, 836), prob = 0.5)) |> mutate(sample = "all who answered the outcome, 1,689")
  )
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Support: potential outcomes off 0 and 1 ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each frame's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, "Y", "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

# Coppock and McClellan (2019), the Berinsky rumor experiment: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/assignment_check.csv, output/support_check.csv, and
# output/fidelity_check.csv.

source("studies/coppock_mcclellan_2019_study_berinsky/data.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_mcclellan_2019_study_berinsky/schedules.R")
source("R/assignment.R")

# Diagnosis ----
source("studies/coppock_mcclellan_2019_study_berinsky/design.R")
sims <- as.numeric(Sys.getenv("CM19_SIMS", "500"))
if (Sys.getenv("CM19_SMOKE") == "1") schedules <- schedules[c("Sharp null", "Copula OLS, rho = 0", "Ex ante, effect = -0.1, slope = 0")]
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^Y_Z_")
print(diagnosands, n = Inf, width = Inf)
print(count(diagnosands, design, name = "rows"))
print(count(diagnosands, estimator))
if (Sys.getenv("CM19_SMOKE") == "1") quit(save = "no")

# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |> mutate(estimator = str_c(inquiry, " ", str_extract(estimator, "[A-Za-z]+$"))) |> write_csv(path)
}

# The assignment procedure, from the realized arm sizes ----
arms <- count(dat, Z, name = "n") |> mutate(prob = 1 / n())
assignment_check <- assignment_procedure(arms) |> mutate(across(starts_with("arm"), identity))
write_csv(bind_cols(assignment_check, as_tibble(set_names(as.list(arms$n), str_c("n_", arms$Z)))), file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# The published estimates are the maintained rewrite's table_8_health_rumors.csv (the archive's
# script 08: lm() with HC2 standard errors from starprep()).
published <-
  read_csv(path.expand(file.path(archive, "maintained/output/table_8_health_rumors.csv")), show_col_types = FALSE) |>
  filter(survey == "lucid", term != "(Intercept)") |>
  transmute(inquiry = str_remove(term, "^Z_health_rumor"), inquiry = if_else(inquiry == "rumor", "rumor", inquiry),
    published_estimate = estimate, published_se = std.error, published_n = nobs)

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat))
real_estimates <- draw_estimates(real) |> as_tibble()
real_data_check <-
  real_estimates |>
  filter(estimator == "DIM") |>
  left_join(published, by = "inquiry") |>
  mutate(
    declared_n = nobs(lm_robust(Y ~ Z, data = dat)),
    reproduces = abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8 & declared_n == published_n
  ) |>
  select(inquiry, published_estimate, declared_estimate = estimate, published_se, declared_se = std.error, published_n, declared_n, reproduces)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, width = Inf)
stopifnot(nrow(real_data_check) == 4, !anyNA(real_data_check$published_estimate))

real_data_extra <- real_estimates |> filter(estimator == "Lin") |> select(estimator, inquiry, estimate, std.error)
write_csv(real_data_extra, file.path(output_dir, "real_data_extra.csv"))
print(real_data_extra)

# The original sample's published estimates, for comparison (not declared) ----
original_sample <-
  read_csv(path.expand(file.path(archive, "maintained/output/table_8_health_rumors.csv")), show_col_types = FALSE) |>
  filter(survey == "ssi", term != "(Intercept)") |>
  transmute(inquiry = str_remove(term, "^Z_health_rumor"), estimate, std.error, nobs)
write_csv(original_sample, file.path(output_dir, "original_sample.csv"))
print(original_sample)

# Support: potential outcomes off -1, 0, 1 ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each condition's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, "Y", "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

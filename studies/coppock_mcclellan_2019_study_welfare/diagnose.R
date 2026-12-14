# Coppock and McClellan (2019), the welfare wording experiment: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/real_data_extra.csv, output/support_check.csv,
# and output/fidelity_check.csv.

source("studies/coppock_mcclellan_2019_study_welfare/data.R")

library(future)
plan(multisession, workers = 4)

source("studies/coppock_mcclellan_2019_study_welfare/schedules.R")

# Diagnosis ----
source("studies/coppock_mcclellan_2019_study_welfare/design.R")
sims <- as.numeric(Sys.getenv("CM19_SIMS", "500"))
if (Sys.getenv("CM19_SMOKE") == "1") schedules <- schedules[c("Sharp null", "Copula OLS, rho = 0", "Ex ante, effect = 0.693, slope = 0")]
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^Y_Z_")
print(diagnosands, n = Inf, width = Inf)
print(count(diagnosands, design, name = "rows"))
print(count(diagnosands, estimator))

# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
# A step serves several inquiries (one per coefficient), so the outputs are relabeled from the
# step's label ("Lucid, DIM") and the row's inquiry; no row is merged.
for (file in c("diagnosands.csv", "estimate_quantiles.csv")) {
  path <- file.path(output_dir, file)
  read_csv(path, show_col_types = FALSE) |> mutate(estimator = str_c(inquiry, " ", str_extract(estimator, "[A-Za-z]+$"))) |> write_csv(path)
}

# Real data: the declared estimators on the observed outcomes ----
# The published estimates are the maintained rewrite's table_4_welfare.csv (the archive's
# script 04: lm() with HC2 standard errors from starprep()).
published <-
  read_csv(path.expand(file.path(archive, "maintained/output/table_4_welfare.csv")), show_col_types = FALSE) |>
  filter(survey == "lucid", term != "(Intercept)") |>
  transmute(inquiry = if_else(str_detect(term, "assistance"), "lucid_assistance", "lucid_caring"), published_estimate = estimate, published_se = std.error, published_n = nobs)

real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat))
real_estimates <- draw_estimates(real) |> as_tibble()
real_data_check <-
  real_estimates |>
  filter(estimator == "Lucid, DIM") |>
  left_join(published, by = "inquiry") |>
  mutate(
    declared_n = nobs(lm_robust(Y ~ Z, data = dat)),
    reproduces = abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8 & declared_n == published_n
  ) |>
  select(inquiry, published_estimate, declared_estimate = estimate, published_se, declared_se = std.error, published_n, declared_n, reproduces)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, width = Inf)

# The fixed benchmarks, recomputed from the deposit, and the differences on the real data ----
benchmark_fits <-
  comparison |>
  filter(!is.na(Y), !is.na(Z)) |>
  summarize(fit = list(lm_robust(Y ~ Z)), .by = survey) |>
  mutate(tidy = map(fit, \(f) as_tibble(tidy(f)))) |>
  select(survey, tidy) |>
  unnest(tidy) |>
  filter(term != "(Intercept)") |>
  transmute(survey, term, benchmark = estimate, benchmark_se = std.error)
write_csv(benchmark_fits, file.path(output_dir, "benchmarks.csv"))
print(benchmark_fits)

real_data_extra <-
  real_estimates |>
  filter(estimator != "Lucid, DIM", str_detect(estimator, "DIM|Lin")) |>
  select(estimator, inquiry, estimate, std.error)
write_csv(real_data_extra, file.path(output_dir, "real_data_extra.csv"))
print(real_data_extra, n = Inf)

# Support: potential outcomes off 1, 2, 3 ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each wording's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, "Y", "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

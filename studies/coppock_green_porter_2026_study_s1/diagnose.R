# Coppock, Green, and Porter (2026), Survey Study 1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/support_check.csv, output/fidelity_check.csv, and
# output/assignment_check.csv.

source("studies/coppock_green_porter_2026_study_s1/data.R")
source("R/assignment.R")

library(future)
plan(multisession, workers = 2)

source("studies/coppock_green_porter_2026_study_s1/schedules.R")

# Assignment procedure: the realized arm sizes against independent draws at 1/11 each ----
counts <- count(dat, Z, name = "n") |> mutate(prob = 1 / n())
assignment_check <- assignment_procedure(counts)
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Diagnosis ----
source("studies/coppock_green_porter_2026_study_s1/design.R")
sims <- as.numeric(Sys.getenv("CGP_S1_SIMS", "500"))
if (Sys.getenv("CGP_S1_SMOKE") == "1") schedules <- schedules[c("Sharp null", "Copula OLS, rho = 0", "Ex ante, effect = -0.5, slope = 0")]
designs <- redesign(design, model = names(schedules))
diagnosands <- diagnose_model_set(designs, schedules, models, output_dir, sims = sims, po_pattern = "^Y_Z_")
print(diagnosands, n = Inf, width = Inf)
print(count(diagnosands, design, name = "rows"))
print(count(diagnosands, estimator))

# Real data: the declared estimators on the observed outcomes ----
# The published estimate is the maintained rewrite's page_values.csv (`ad_1`, from
# lm_robust(pid_7_post ~ any_treat) on the study's rows, the default HC2 standard errors).
page_values <- read_csv(path.expand(file.path(archive, "maintained/output/page_values.csv")), show_col_types = FALSE, col_names = c("key", "value"), skip = 1)
published <- tibble(inquiry = "ATE_any_video", published_estimate = page_values$value[page_values$key == "ad_1"], published_se = page_values$value[page_values$key == "ad_1_se"])
real <- reduce(unclass(design)[5:length(design)], `+`, .init = declare_model(data = dat))
real_estimates <- draw_estimates(real) |> as_tibble()
real_data_check <-
  real_estimates |>
  mutate(declared_n = nobs(lm_robust(Y ~ any_treat, data = dat))) |>
  left_join(published, by = "inquiry") |>
  mutate(
    published_n = 1434,
    reproduces = if_else(estimator == "Published",
      abs(estimate - published_estimate) < 1e-8 & abs(std.error - published_se) < 1e-8 & declared_n == published_n, NA)
  ) |>
  select(estimator, inquiry, declared_estimate = estimate, published_estimate, declared_se = std.error, published_se, published_n, declared_n, reproduces)
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, width = Inf)

# Support: potential outcomes off 1 to 7 ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each video's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, "Y", "Z", support)
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

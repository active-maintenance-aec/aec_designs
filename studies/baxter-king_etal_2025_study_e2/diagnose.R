# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment E-2: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/assignment_check.csv, output/weights_check.csv,
# output/arm_check.csv, output/support_check.csv, and output/fidelity_check.csv. Each model's
# diagnosis is saved to output/cells/ as it finishes, and a rerun reads the cells it finds there
# (see diagnose_each()).

source("studies/baxter-king_etal_2025_study_e2/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/baxter-king_etal_2025_study_e2/schedules.R")

# The design ----
source("studies/baxter-king_etal_2025_study_e2/design.R")

# Assignment and real data, above the diagnosis so a smoke run checks them too ----
# Assignment: what the realized arm sizes say about the procedure (nine arms at one ninth each).
assignment_check <- assignment_procedure(tibble(n = as.numeric(table(dat$Z)), prob = 1 / 9))
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# The maintained reproduction prints Table S2 (the weighted Lin fit of each endorsement against control,
# with its treatment and treatment-by-party terms) and the appendix figure panels S8 to S15 (the weighted
# difference in means and the Lin estimate, full sample, in percentage points).
maintained <- "~/git_projects/active_maintenance/baxter-king_etal_2025/maintained/output"
endorser_key <- c("Trump" = "trump", "Trump and Fauci" = "trumpfauci", "Fauci" = "fauci", "Obama" = "obama", "Biden" = "biden",
  "Biden and Fauci" = "bidenfauci", "Jorge Ramos" = "ramos", "Lebron James" = "james")
table_s2 <- read_csv(file.path(maintained, "table_a2_endorsement_2.csv"), show_col_types = FALSE) |> filter(term %in% c("treat", "treat:pid_7_c"))
panel_key <- c("E-2: Trump" = "trump", "E-2: Trump and Fauci" = "trumpfauci", "E-2: Fauci" = "fauci", "E-2: Obama" = "obama", "E-2: Biden" = "biden",
  "E-2: Biden and Fauci" = "bidenfauci", "E-2: Ramos" = "ramos", "E-2: James" = "james")
panel <- read_csv(file.path(maintained, "figure_a1_a22_experiment_panels.csv"), show_col_types = FALSE) |>
  filter(contrast %in% names(panel_key), subgroup == "Full sample", estimator == "DIM")
published <-
  bind_rows(
    table_s2 |>
      filter(term == "treat") |>
      transmute(endorser = endorser_key[endorser], quantity = "Table S2, treatment", method = "Lin", published_estimate = estimate, published_se = std.error, published_p = p.value),
    table_s2 |>
      filter(term == "treat:pid_7_c") |>
      transmute(endorser = endorser_key[endorser], quantity = "Table S2, treatment by party ID", method = "Lin interaction", published_estimate = estimate, published_se = std.error, published_p = p.value),
    panel |>
      transmute(endorser = panel_key[contrast], quantity = "Figures S8 to S15, difference in means", method = "DIM", published_estimate = estimate / 100, published_se = std.error / 100, published_p = p.value)
  ) |>
  mutate(inquiry = str_c("ate_", endorser))
stopifnot(nrow(published) == 24)

# The estimator steps are picked by their step type, not by position.
indicators <- map(endorsers, \(e) as.numeric(dat$Z == e)) |> set_names(str_c("T_", endorsers)) |> as_tibble()
real_dat <- bind_cols(dat, indicators)
estimator_steps <- unclass(design)[map_lgl(unclass(design), \(step) identical(attr(step, "step_type"), "estimator"))]
stopifnot(length(estimator_steps) == 32)
real <- reduce(estimator_steps, `+`, .init = declare_model(data = real_dat))
declared <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(method = str_remove(estimator, ",.*")) |>
  select(inquiry, method, declared_estimate = estimate, declared_se = std.error, declared_p = p.value)
# Table S2 also prints the treatment-by-party term of the same fit.
interaction <-
  map(endorsers, \(e) {
    two_arm <- filter(real_dat, Z %in% c("control", e)) |> mutate(treat = as.numeric(Z == e))
    estimatr::lm_lin(Y ~ treat, covariates = lin_covariates, data = two_arm, weights = weights, se_type = "HC1") |>
      estimatr::tidy() |>
      filter(term == "treat:pid_7_c") |>
      transmute(inquiry = str_c("ate_", e), method = "Lin interaction", declared_estimate = estimate, declared_se = std.error, declared_p = p.value)
  }) |>
  list_rbind()

real_data_check <-
  published |>
  left_join(bind_rows(declared, interaction), by = c("inquiry", "method")) |>
  mutate(
    reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8 & abs(declared_p - published_p) < 1e-8
  ) |>
  select(endorser, quantity, inquiry, method, published_estimate, published_se, published_p, declared_estimate, declared_se, declared_p, reproduces)
stopifnot(nrow(real_data_check) == nrow(published), !anyNA(real_data_check$reproduces))
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# Diagnosis ----
# Thirteen schedules of 7,197 rows, each diagnosed with only its own schedule in scope
# (diagnose_each() in R/model_set.R).
sims <- as.numeric(Sys.getenv("BK_E2_SIMS", "500"))
smoke <- Sys.getenv("BK_E2_SMOKE", "") != ""
run_schedules <- if (smoke) schedules[c("Sharp null", "Copula OLS, rho = 1", "Ex ante, effect = 0.04, slope = 0.04")] else schedules
if (smoke) output_dir <- file.path(Sys.getenv("BK_E2_SMOKE"), "output")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
diagnosands <- diagnose_model_set(NULL, run_schedules, models, output_dir, sims = sims, po_pattern = "^Y_Z_",
  design_file = "studies/baxter-king_etal_2025_study_e2/design.R")

# The site reads one estimator per inquiry and method, labeled "<inquiry> <method>" ----
diagnosands <-
  read_csv(file.path(output_dir, "diagnosands.csv"), show_col_types = FALSE) |>
  mutate(estimator = str_c(inquiry, " ", str_remove(estimator, ",.*")), sims = sims)
write_csv(diagnosands, file.path(output_dir, "diagnosands.csv"))
print(diagnosands, n = Inf, width = Inf)
estimate_quantiles <-
  read_rds(file.path(output_dir, "diagnosis.rds"))$simulations_df |>
  as_tibble() |>
  mutate(design = model, estimator = str_c(inquiry, " ", str_remove(estimator, ",.*"))) |>
  summarize(
    estimand = mean(estimand), mean_estimate = mean(estimate),
    q025 = quantile(estimate, 0.025, na.rm = TRUE), q975 = quantile(estimate, 0.975, na.rm = TRUE),
    sims = n(), .by = c(design, inquiry, estimator, term)
  )
write_csv(estimate_quantiles, file.path(output_dir, "estimate_quantiles.csv"))
if (smoke) quit(save = "no")

# The unweighted estimators, on the real data ----
real_data_alternatives <- declared |> filter(method %in% c("Lin unweighted", "DIM unweighted")) |> mutate(endorser = str_remove(inquiry, "^s?ate_")) |> select(endorser, inquiry, method, declared_estimate, declared_se)
write_csv(real_data_alternatives, file.path(output_dir, "real_data_alternatives.csv"))
print(real_data_alternatives, n = Inf)

# The weights: what they cost ----
# Kish's design effect, 1 + CV^2 of the weights, is the factor by which weighting inflates the
# variance of a mean; the effective sample size is n over it.
weights_check <-
  tibble(
    n = nrow(dat), sum_weights = sum(dat$weights), min_weight = min(dat$weights), median_weight = median(dat$weights),
    max_weight = max(dat$weights), share_below_0.1 = mean(dat$weights < 0.1), share_above_2 = mean(dat$weights > 2),
    kish_deff = n * sum(dat$weights^2) / sum(dat$weights)^2, n_effective = sum(dat$weights)^2 / sum(dat$weights^2)
  )
write_csv(weights_check, file.path(output_dir, "weights_check.csv"))
print(weights_check, width = Inf)

# Within each arm, the declared sample's size and means ----
arm_check <-
  dat |>
  summarize(n = n(), sum_weights = sum(weights), mean_unweighted = mean(Y), mean_weighted = weighted.mean(Y, weights), .by = Z)
write_csv(arm_check, file.path(output_dir, "arm_check.csv"))
print(arm_check, n = Inf)

# Support: how many potential outcomes fall outside {0, 1} ----
support_check <-
  check_support(schedules, support) |>
  summarize(off_support = sum(off_support), .by = design)
write_csv(support_check, file.path(output_dir, "support_check.csv"))
print(support_check, n = Inf)

# Fidelity: each arm's imputed potential outcomes against its observed outcomes ----
fidelity_check <- check_fidelity(schedules, dat, "Y", "Z", support, weights = "weights")
write_csv(fidelity_check, file.path(output_dir, "fidelity_check.csv"))
print(fidelity_check, n = Inf, width = Inf)

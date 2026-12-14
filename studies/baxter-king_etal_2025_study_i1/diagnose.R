# Baxter-King, Coppock, Straus, and Vavreck (2025), Experiment I-1: diagnosis ----
# Run from the repository root. Writes output/diagnosis.rds and the CSVs the site reads (R/model_set.R),
# plus output/real_data_check.csv, output/assignment_check.csv, output/weights_check.csv,
# output/arm_check.csv, output/support_check.csv, and output/fidelity_check.csv. Each model's
# diagnosis is saved to output/cells/ as it finishes, and a rerun reads the cells it finds there
# (see diagnose_each()).

source("studies/baxter-king_etal_2025_study_i1/data.R")

library(future)
plan(multisession, workers = 2)
options(future.globals.maxSize = 2 * 1024^3)

source("studies/baxter-king_etal_2025_study_i1/schedules.R")

# Diagnosis ----
# Eleven schedules of 8,659 rows, each diagnosed with only its own schedule in scope
# (diagnose_each() in R/model_set.R).
source("studies/baxter-king_etal_2025_study_i1/design.R")
sims <- as.numeric(Sys.getenv("BK_I1_SIMS", "500"))
smoke <- Sys.getenv("BK_I1_SMOKE", "") != ""
run_schedules <- if (smoke) schedules[c("Sharp null", "Copula OLS, rho = 1", "Ex ante, effect = 0.02, slope = 0.02")] else schedules
if (smoke) output_dir <- file.path(Sys.getenv("BK_I1_SMOKE"), "output")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
diagnosands <- diagnose_model_set(NULL, run_schedules, models, output_dir, sims = sims, po_pattern = "^Y_Z_",
  design_file = "studies/baxter-king_etal_2025_study_i1/design.R")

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

# Assignment: what the realized cell sizes say about the procedure ----
# Six cells (two information levels by three sources), each at one sixth.
assignment_check <- assignment_procedure(tibble(n = as.numeric(table(dat$Z, dat$source)), prob = 1 / 6))
write_csv(assignment_check, file.path(output_dir, "assignment_check.csv"))
print(assignment_check, width = Inf)

# Real data: the declared estimators on the observed outcomes ----
# The maintained reproduction prints Table 3 (the weighted Lin fit with its treatment and
# treatment-by-party terms) and the appendix figure's full-sample panel (Figure S18: the weighted
# difference in means and the Lin estimate, in percentage points).
maintained <- "~/git_projects/active_maintenance/baxter-king_etal_2025/maintained/output"
table_3 <- read_csv(file.path(maintained, "table_3_information_experiments.csv"), show_col_types = FALSE) |> filter(str_detect(experiment, "I-1"))
panel <- read_csv(file.path(maintained, "figure_a1_a22_experiment_panels.csv"), show_col_types = FALSE) |> filter(str_detect(contrast, "I-1"), subgroup == "Full sample")
published <-
  tribble(
    ~quantity, ~inquiry, ~method, ~term, ~published_estimate, ~published_se, ~published_p,
    "Table 3, treatment", "ate", "Lin", "treat", table_3$estimate[table_3$term == "treat"], table_3$std.error[table_3$term == "treat"], table_3$p.value[table_3$term == "treat"],
    "Table 3, treatment by party ID", "ate", "Lin", "treat:pid_7_c", table_3$estimate[table_3$term == "treat:pid_7_c"], table_3$std.error[table_3$term == "treat:pid_7_c"], table_3$p.value[table_3$term == "treat:pid_7_c"],
    "Figure S18, difference in means", "ate", "DIM", "treat", panel$estimate[panel$estimator == "DIM"] / 100, panel$std.error[panel$estimator == "DIM"] / 100, panel$p.value[panel$estimator == "DIM"]
  )

real_dat <- mutate(dat, treat = as.numeric(Z == "treatment"))
real <- reduce(unclass(design)[6:length(design)], `+`, .init = declare_model(data = real_dat))
declared <-
  draw_estimates(real) |>
  as_tibble() |>
  mutate(method = str_remove(estimator, ",.*")) |>
  select(inquiry, method, term, declared_estimate = estimate, declared_se = std.error, declared_p = p.value)
# Table 3 also prints the treatment-by-party term of the same fit.
interaction <-
  estimatr::lm_lin(Y ~ treat, covariates = lin_covariates, data = real_dat, weights = weights, se_type = "HC1") |>
  estimatr::tidy() |>
  filter(term == "treat:pid_7_c") |>
  transmute(inquiry = "ate", method = "Lin", term, declared_estimate = estimate, declared_se = std.error, declared_p = p.value)

# The paper's appendix figure computes the difference in means on every row of the deposit, including
# the 2 respondents with a missing race and ethnicity that the regressions drop (a documented sample
# difference), so that row is checked against the declared estimator on the deposit's rows.
file_declared <-
  file_dat |>
  mutate(treat = as.numeric(Z != "Control")) |>
  estimatr::lm_robust(Y ~ treat, data = _, weights = weights, se_type = "HC1") |>
  estimatr::tidy() |>
  filter(term == "treat") |>
  transmute(inquiry = "ate", method = "DIM", file_estimate = estimate, file_se = std.error, file_p = p.value)

real_data_check <-
  published |>
  left_join(bind_rows(declared, interaction), by = c("inquiry", "method", "term")) |>
  left_join(file_declared, by = c("inquiry", "method")) |>
  mutate(
    sample = if_else(!is.na(file_estimate), "deposit rows (%s)", "estimation sample (%s)"),
    sample = sprintf(sample, format(if_else(!is.na(file_estimate), nrow(file_dat), nrow(dat)), big.mark = ",")),
    declared_estimate_estimation = declared_estimate, declared_se_estimation = declared_se, declared_p_estimation = declared_p,
    declared_estimate = coalesce(file_estimate, declared_estimate), declared_se = coalesce(file_se, declared_se), declared_p = coalesce(file_p, declared_p),
    reproduces = abs(declared_estimate - published_estimate) < 1e-8 & abs(declared_se - published_se) < 1e-8 &
      abs(declared_p - published_p) < 1e-8
  ) |>
  select(quantity, inquiry, method, sample, published_estimate, published_se, published_p, declared_estimate, declared_se, declared_p, reproduces,
    estimation_estimate = declared_estimate_estimation, estimation_se = declared_se_estimation, estimation_p = declared_p_estimation)
stopifnot(nrow(real_data_check) == nrow(published))
write_csv(real_data_check, file.path(output_dir, "real_data_check.csv"))
print(real_data_check, n = Inf, width = Inf)

# The unweighted estimators, on the real data ----
real_data_alternatives <- declared |> filter(method %in% c("Lin unweighted", "DIM unweighted")) |> select(-term)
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
